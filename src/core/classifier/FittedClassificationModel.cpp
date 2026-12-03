#include "core/classifier/FittedClassificationModel.hpp"
#include "ClassificationModelResource.hpp"

#include <boost/hash2/sha2.hpp>
#include <boost/json.hpp>

#include <algorithm>
#include <bit>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <tuple>

#ifdef _WIN32
#include <windows.h>
#else
#include <dlfcn.h>
#endif

namespace rhbm_gem::core::classifier {
namespace {

namespace fs = std::filesystem;
namespace json = boost::json;

constexpr std::size_t kReferenceCount = 12426;
constexpr std::array<std::size_t, 4> kClassCounts{7094, 1987, 3297, 48};
constexpr std::array<std::string_view, 8> kAccessions{
    "6Z6U", "6Z9E", "6Z9F", "7A6A", "7A6B", "7KOD", "7VD8", "8RQB"};
constexpr std::array<int, 5> kLayout{0, 1, 4, 5, 6};
constexpr char kModelFile[] = "atom_classification_v1.json";
constexpr auto kArtifactSize = std::streamoff{2448954};

void Require(bool condition, const char * detail)
{
    if (!condition) throw std::invalid_argument(std::string("Invalid fitted classification model: ") + detail);
}

double ReadBinary64(const json::value & value)
{
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == sizeof(std::uint64_t));
    const auto encoded = value.as_string();
    std::uint64_t bits{};
    const auto [end, error] = std::from_chars(encoded.data(), encoded.data() + encoded.size(), bits, 16);
    Require(encoded.size() == 16 && error == std::errc{} && end == encoded.data() + encoded.size(),
        "invalid binary64 encoding");
    const auto decoded = std::bit_cast<double>(bits);
    Require(std::isfinite(decoded), "nonfinite binary64 value");
    return decoded;
}

FittedClassificationState ReadState(const json::object & state, std::size_t dimensions)
{
    const auto & columns = state.at("columns").as_array();
    const auto & layout = state.at("active_layout_indices").as_array();
    const auto & metric = state.at("metric_scales").as_array();
    const auto & priors = state.at("priors").as_array();
    const auto & rows = state.at("references").as_array();
    Require(columns.size() == dimensions && layout.size() == dimensions && metric.size() == dimensions &&
        priors.size() == kClassificationClasses.size() && rows.size() == kReferenceCount,
        "incorrect fitted state dimensions");
    FittedClassificationState result;
    result.dimensions = dimensions;
    for (std::size_t i = 0; i < dimensions; ++i)
    {
        Require(layout[i].as_int64() == kLayout[i], "incompatible active layout");
        const auto & source = columns[i].as_object();
        auto & mad = result.mad[i];
        mad.active = true;
        mad.exponent = source.at("exponent").to_number<int>();
        mad.lower = ReadBinary64(source.at("lower"));
        mad.upper = ReadBinary64(source.at("upper"));
        mad.half_gap = ReadBinary64(source.at("half_gap"));
        mad.denominator = ReadBinary64(source.at("mad_denominator"));
        mad.multiplier = ReadBinary64(source.at("multiplier"));
        mad.zero_mad_fallback = source.at("zero_mad_fallback").as_bool();
        Require(mad.exponent >= -1023 && mad.exponent <= 1023 && mad.denominator > 0. &&
            mad.lower <= mad.upper && mad.half_gap == .5 * (static_cast<double>(mad.upper) - static_cast<double>(mad.lower)) &&
            mad.multiplier == std::scalbn(1., -mad.exponent), "invalid frozen MAD state");
        const auto & function = source.at("function").as_string();
        const auto & anchor = source.at("anchor");
        if (kLayout[i] == 4)
        {
            Require(function == "asinh", "invalid magnitude transformation");
            const auto scale = ReadBinary64(anchor);
            Require(scale > 0., "invalid asinh anchor");
            result.nonlinear[i] = {NonlinearFunction::Asinh, scale};
        }
        else Require(function == "identity" && anchor.is_null(), "invalid identity transformation");
        result.metric_scales[i] = ReadBinary64(metric[i]);
        Require(result.metric_scales[i] == (i < 2 ? 1. : std::sqrt(kClassificationSignalWeight)),
            "invalid packed metric scale");
    }
    for (std::size_t i = 0; i < priors.size(); ++i)
    {
        result.priors[i] = ReadBinary64(priors[i]);
        Require(result.priors[i] == static_cast<double>(kClassCounts[i]) / static_cast<double>(kReferenceCount),
            "invalid empirical class prior");
    }
    result.references.reserve(rows.size());
    for (const auto & value : rows)
    {
        const auto & row = value.as_array();
        Require(row.size() == dimensions, "incorrect reference coordinate dimensions");
        FeatureVector point{};
        for (std::size_t i = 0; i < dimensions; ++i) point[i] = ReadBinary64(row[i]);
        result.references.push_back(point);
    }
    return result;
}

std::vector<ClassificationReferenceIdentity> ReadIdentities(const json::array & rows)
{
    Require(rows.size() == kReferenceCount, "incorrect reference inventory size");
    std::array<std::size_t, kClassCounts.size()> counts{};
    std::array<bool, kAccessions.size()> sources{};
    std::vector<ClassificationReferenceIdentity> identities;
    identities.reserve(rows.size());
    for (const auto & value : rows)
    {
        const auto & row = value.as_array();
        Require(row.size() == 3, "invalid reference identity shape");
        ClassificationReferenceIdentity id{
            std::string(row[0].as_string()), row[1].to_number<int>(), row[2].to_number<std::size_t>()};
        const auto source = std::ranges::find(kAccessions, id.accession);
        Require(source != kAccessions.end() && id.serial > 0 && id.label < counts.size(),
            "invalid reference accession, serial or element");
        Require(identities.empty() || std::tie(identities.back().accession, identities.back().serial) <
            std::tie(id.accession, id.serial), "duplicate or out-of-order reference identities");
        sources[static_cast<std::size_t>(source - kAccessions.begin())] = true;
        ++counts[id.label];
        identities.push_back(std::move(id));
    }
    Require(counts == kClassCounts && std::ranges::all_of(sources, [](bool seen) { return seen; }),
        "incorrect reference source or class support");
    return identities;
}

fs::path ResourceOrigin()
{
#ifdef _WIN32
    HMODULE module{};
    std::wstring path(32768, L'\0');
    if (GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
        reinterpret_cast<LPCWSTR>(kModelFile), &module))
    {
        const auto size = GetModuleFileNameW(module, path.data(), static_cast<DWORD>(path.size()));
        if (size && size < path.size()) return fs::canonical(path.substr(0, size)).parent_path();
    }
#else
    Dl_info module{};
    if (dladdr(kModelFile, &module) && module.dli_fname)
        return fs::canonical(module.dli_fname).parent_path();
#endif
    throw std::runtime_error("Cannot resolve the executable or library location for the classification model.");
}

} // namespace

FeatureVector FittedClassificationState::Transform(const std::array<double, 2> & geometry,
    std::span<const double> signal) const
{
    if (geometry.size() + signal.size() != dimensions)
        throw std::invalid_argument("Incorrect number of classification features.");
    json::array encoded;
    encoded.reserve(dimensions);
    for (std::size_t i = 0; i < dimensions; ++i)
    {
        const auto raw = i < geometry.size() ? geometry[i] : signal[i - geometry.size()];
        if (!std::isfinite(raw)) throw std::runtime_error("Nonfinite classification feature.");
        encoded.emplace_back(raw);
    }
    // The frozen fit consumed a decimal cache through Boost.JSON's imprecise
    // number decoder. Reproduce that boundary for fresh binary64 features.
    json::parse_options options;
    options.numbers = json::number_precision::imprecise;
    const auto decoded = json::parse(json::serialize(encoded), {}, options);
    FeatureVector packed{};
    for (std::size_t i = 0; i < dimensions; ++i)
        packed[i] = TransformFrozenMadValue(
            TransformNonlinearValue(decoded.as_array()[i].as_double(), nonlinear[i]).value(), mad[i]);
    return packed;
}

FittedClassificationModel FittedClassificationModel::Load(const fs::path & path)
{
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) throw std::runtime_error("Cannot open fitted classification model: " + path.string());
    Require(in.tellg() == kArtifactSize, "artifact size mismatch");
    std::string bytes(static_cast<std::size_t>(kArtifactSize), '\0');
    in.seekg(0);
    Require(static_cast<bool>(in.read(bytes.data(), kArtifactSize)), "cannot read complete artifact");
    boost::hash2::sha2_256 hash;
    hash.update(bytes.data(), bytes.size());
    Require(boost::hash2::to_string(hash.result()) == kClassificationArtifactSha256, "artifact SHA-256 mismatch");

    const auto document = json::parse(bytes);
    const auto & artifact = document.as_object();
    Require(artifact.at("format_version").as_int64() == 1 &&
        artifact.at("model_version").as_string() == kClassificationModelVersion &&
        artifact.at("feature_contract").as_string() == "F1-Y5-v1" &&
        artifact.at("numeric_encoding").as_string() == "ieee754-binary64-hex-bits" &&
        artifact.at("query_feature_encoding").as_string() == "boost-json-imprecise-v1" &&
        artifact.at("coordinate_contract").as_string() == "standardized-unweighted",
        "unknown artifact version, feature or coordinate contract");
    const auto & classes = artifact.at("class_order").as_array();
    Require(classes.size() == kClassificationClasses.size(), "invalid class count");
    for (std::size_t i = 0; i < classes.size(); ++i)
        Require(classes[i].as_string() == kClassificationClasses[i], "invalid class order");
    const auto & config = artifact.at("configuration").as_object();
    Require(config.at("neighbors").as_int64() == kClassificationNeighbors &&
        config.at("geometry_candidates").as_int64() == kClassificationCandidates &&
        ReadBinary64(config.at("prior_alpha")) == kClassificationPriorAlpha &&
        ReadBinary64(config.at("geometry_weight")) == 1. && ReadBinary64(config.at("peeling_weight")) == 0. &&
        ReadBinary64(config.at("signal_weight")) == kClassificationSignalWeight &&
        config.at("candidate_pool").as_string() == "signal-qualified-geometry" &&
        config.at("search").as_string() == "exact-squared-distance" &&
        config.at("ties").as_string() == "accession-serial-and-class-order" &&
        config.at("fallback").as_string() == "full-geometry-same-k-and-alpha", "invalid inference configuration");

    FittedClassificationModel model;
    model.m_identities = ReadIdentities(artifact.at("identities").as_array());
    const auto & states = artifact.at("states").as_object();
    model.m_full_geometry = ReadState(states.at("full_geometry_fallback").as_object(), 2);
    model.m_qualified_geometry = ReadState(states.at("qualified_geometry").as_object(), 2);
    model.m_integrated = ReadState(states.at("integrated").as_object(), 5);
    return model;
}

FittedClassificationModel FittedClassificationModel::LoadBundled()
{
    auto directory = ResourceOrigin();
    for (;;)
    {
        for (const fs::path location : {RHBM_GEM_CLASSIFICATION_MODEL_DIR, "share/rhbm-gem/models"})
        {
            const auto candidate = directory / location / kModelFile;
            if (fs::is_regular_file(candidate)) return Load(candidate);
        }
        const auto parent = directory.parent_path();
        if (parent == directory) break;
        directory = parent;
    }
    throw std::runtime_error("Cannot locate bundled classification model " + std::string(kModelFile) + ".");
}

} // namespace rhbm_gem::core::classifier

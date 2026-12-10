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

constexpr std::size_t kReferenceCount = 41798;
constexpr ClassificationClassCounts kClassCounts{24770, 6928, 10100};
constexpr std::array<std::string_view, 28> kAccessions{
    "22FX", "39JJ", "6S61", "6Z6U", "7A4M", "7KOD", "7R5O", "7VD8", "8CPM", "8CPT",
    "8CPU", "8CPV", "8CPW", "8CPX", "8EMQ", "8EN7", "8F49", "8J5A", "8RQB", "8T4Q",
    "9IUY", "9JQC", "9JQD", "9SJR", "9SJS", "9SJU", "9SJV", "9WAL"};
constexpr std::array<int, 5> kLayout{0, 1, 4, 5, 6};
constexpr char kModelFile[] = "element_prediction_v6.json";

void Require(bool condition, std::string_view detail)
{
    if (!condition) throw std::invalid_argument(std::string("Invalid fitted classification model: ").append(detail));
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

std::string WriteBinary64(double value)
{
    char buffer[16];
    const auto end = std::to_chars(buffer, buffer + sizeof(buffer), std::bit_cast<std::uint64_t>(value), 16).ptr;
    return std::string(sizeof(buffer) - static_cast<std::size_t>(end - buffer), '0').append(buffer, end);
}

std::string Digest(std::string_view bytes)
{
    boost::hash2::sha2_256 hash;
    hash.update(bytes.data(), bytes.size());
    return boost::hash2::to_string(hash.result());
}

json::object WriteCalibration(const RejectionCalibration & calibration, std::size_t neighbors, double alpha)
{
    json::array cutoffs;
    for (const auto cutoff : calibration.cutoffs) cutoffs.emplace_back(WriteBinary64(cutoff));
    return {{"neighbors", neighbors}, {"alpha", WriteBinary64(alpha)},
        {"cutoffs", std::move(cutoffs)}, {"support", json::value_from(calibration.support)}};
}

RejectionCalibration ReadCalibration(const json::object & view, std::size_t neighbors, double alpha)
{
    Require(view.at("neighbors").to_number<std::size_t>() == neighbors && ReadBinary64(view.at("alpha")) == alpha,
        "incompatible rejection parameters");
    const auto & cutoffs = view.at("cutoffs").as_array();
    const auto & support = view.at("support").as_array();
    RejectionCalibration result;
    Require(cutoffs.size() == result.cutoffs.size() && support.size() == result.support.size(),
        "invalid calibration class support");
    for (std::size_t i = 0; i < cutoffs.size(); ++i)
    {
        result.cutoffs[i] = ReadBinary64(cutoffs[i]);
        result.support[i] = support[i].to_number<std::size_t>();
        Require(result.cutoffs[i] >= 0. && result.support[i] > 0, "invalid calibration cutoff or class support");
    }
    return result;
}

json::array QuantileRanks(double alpha, const ClassSupport & support)
{
    json::array result;
    for (const auto n : support) result.emplace_back(EmpiricalQuantileRank(alpha, n));
    return result;
}

void ValidateWeightedCalibration(const json::array & sources, ClassSupport remaining)
{
    std::vector<std::string> families;
    std::string_view previous_id;
    for (const auto & item : sources)
    {
        const auto & source = item.as_object();
        const auto & id = source.at("source_id").as_string();
        Require(id > previous_id, "invalid calibration source order or duplicate source ID");
        previous_id = id;
        families.emplace_back(source.at("family").as_string());
        auto qualified = source.at("qualified_count").to_number<std::size_t>();
        const auto & support = source.at("class_support").as_array();
        Require(support.size() == remaining.size(), "invalid source class support");
        for (std::size_t label = 0; label < remaining.size(); ++label)
        {
            const auto n = support[label].to_number<std::size_t>();
            Require(n && n <= qualified && n <= remaining[label], "invalid source class support");
            qualified -= n;
            remaining[label] -= n;
        }
        Require(qualified == 0, "source class support differs from qualified count");
    }
    Require(remaining == ClassSupport{}, "Integrated calibration support differs from provenance");
    const auto denominators = FamilyWeightDenominators(families);
    for (std::size_t i = 0; i < sources.size(); ++i)
        Require(sources[i].as_object().at("weight_denominator").to_number<std::size_t>() == denominators[i],
            "invalid calibration source weight");
}

json::object WriteState(const FittedClassificationState & state)
{
    json::array layout, columns, metric, priors, references;
    for (std::size_t i = 0; i < state.dimensions; ++i)
    {
        const auto & mad = state.mad[i];
        layout.emplace_back(kLayout[i]);
        metric.emplace_back(WriteBinary64(state.metric_scales[i]));
        columns.emplace_back(json::object{
            {"active", mad.active}, {"exponent", mad.exponent}, {"lower", WriteBinary64(static_cast<double>(mad.lower))},
            {"upper", WriteBinary64(static_cast<double>(mad.upper))}, {"half_gap", WriteBinary64(static_cast<double>(mad.half_gap))},
            {"mad_denominator", WriteBinary64(static_cast<double>(mad.denominator))},
            {"multiplier", WriteBinary64(static_cast<double>(mad.multiplier))}, {"zero_mad_fallback", mad.zero_mad_fallback}});
    }
    for (const auto prior : state.priors) priors.emplace_back(WriteBinary64(prior));
    references.reserve(state.references.size());
    for (const auto & point : state.references)
    {
        json::array row;
        row.reserve(state.dimensions);
        for (std::size_t i = 0; i < state.dimensions; ++i) row.emplace_back(WriteBinary64(point[i]));
        references.emplace_back(std::move(row));
    }
    return {{"active_layout_indices", std::move(layout)}, {"columns", std::move(columns)},
        {"metric_scales", std::move(metric)}, {"priors", std::move(priors)}, {"references", std::move(references)}};
}

FittedClassificationState ReadState(const json::object & state, std::size_t dimensions,
    const ClassificationClassCounts & counts, std::size_t reference_count)
{
    const auto & columns = state.at("columns").as_array();
    const auto & layout = state.at("active_layout_indices").as_array();
    const auto & metric = state.at("metric_scales").as_array();
    const auto & priors = state.at("priors").as_array();
    const auto & rows = state.at("references").as_array();
    Require(columns.size() == dimensions && layout.size() == dimensions && metric.size() == dimensions &&
        priors.size() == counts.size() && rows.size() == reference_count,
        "incorrect fitted state dimensions");
    FittedClassificationState result;
    result.dimensions = dimensions;
    for (std::size_t i = 0; i < dimensions; ++i)
    {
        Require(layout[i].as_int64() == kLayout[i], "incompatible active layout");
        const auto & source = columns[i].as_object();
        Require(source.size() == 8, "incorrect frozen MAD fields");
        auto & mad = result.mad[i];
        mad.active = source.at("active").as_bool();
        const auto exponent = source.at("exponent").as_int64();
        Require(exponent >= -1023 && exponent <= 1023, "invalid frozen MAD exponent");
        mad.exponent = static_cast<int>(exponent);
        mad.lower = ReadBinary64(source.at("lower"));
        mad.upper = ReadBinary64(source.at("upper"));
        mad.half_gap = ReadBinary64(source.at("half_gap"));
        mad.denominator = ReadBinary64(source.at("mad_denominator"));
        mad.multiplier = ReadBinary64(source.at("multiplier"));
        mad.zero_mad_fallback = source.at("zero_mad_fallback").as_bool();
        Require(mad.denominator > 0. &&
            mad.lower <= mad.upper && mad.half_gap == .5 * (static_cast<double>(mad.upper) - static_cast<double>(mad.lower)) &&
            mad.multiplier == std::scalbn(1., -mad.exponent), "invalid frozen MAD state");
        Require(mad.active || (mad.exponent == 0 && mad.lower == mad.upper && mad.denominator == 1. &&
            !mad.zero_mad_fallback), "invalid inactive MAD state");
        result.metric_scales[i] = ReadBinary64(metric[i]);
        Require(result.metric_scales[i] == 1., "invalid packed metric scale");
    }
    for (std::size_t i = 0; i < priors.size(); ++i)
    {
        result.priors[i] = ReadBinary64(priors[i]);
        Require(result.priors[i] == static_cast<double>(counts[i]) / static_cast<double>(reference_count),
            "invalid empirical class prior");
    }
    result.references.reserve(rows.size());
    for (const auto & value : rows)
    {
        const auto & row = value.as_array();
        Require(row.size() == dimensions, "incorrect reference coordinate dimensions");
        FeatureVector point{};
        for (std::size_t i = 0; i < dimensions; ++i)
        {
            point[i] = ReadBinary64(row[i]);
            Require(result.mad[i].active || point[i] == 0., "nonzero inactive reference coordinate");
        }
        result.references.push_back(point);
    }
    return result;
}

std::vector<ClassificationReferenceIdentity> ReadIdentities(const json::array & rows)
{
    std::vector<ClassificationReferenceIdentity> identities;
    identities.reserve(rows.size());
    for (const auto & value : rows)
    {
        const auto & row = value.as_array();
        Require(row.size() == 3, "invalid reference identity shape");
        Require(row[1].is_int64() && row[2].is_int64(), "reference serial and label must be integers");
        identities.push_back({std::string(row[0].as_string()), row[1].to_number<int>(), row[2].to_number<std::size_t>()});
    }
    return identities;
}

bool IsBundledInventory(std::span<const ClassificationReferenceIdentity> identities)
{
    std::array<bool, kAccessions.size()> sources{};
    for (const auto & identity : identities)
    {
        const auto source = std::ranges::find(kAccessions, identity.accession);
        if (source == kAccessions.end()) return false;
        sources[static_cast<std::size_t>(source - kAccessions.begin())] = true;
    }
    return std::ranges::all_of(sources, [](bool seen) { return seen; });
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

ClassificationClassCounts FittedClassificationModel::ValidateIdentities(
    std::span<const ClassificationReferenceIdentity> identities, bool legacy)
{
    ClassificationClassCounts counts{};
    for (std::size_t i = 0; i < identities.size(); ++i)
    {
        const auto & id = identities[i];
        Require(!id.accession.empty() && std::ranges::none_of(id.accession,
            [](unsigned char c) { return c < 32 || c == 127; }) && id.serial > 0 && id.label < counts.size(),
            "invalid reference source, serial or element");
        Require(i == 0 || std::tie(identities[i - 1].accession, identities[i - 1].serial) <
            std::tie(id.accession, id.serial), "duplicate or out-of-order reference identities");
        ++counts[id.label];
    }
    const auto per_class = legacy ? kGeometryRejectionNeighbors : kIntegratedRejectionNeighbors;
    Require(std::ranges::all_of(counts, [=](auto count) { return count >= per_class; }),
        "reference population has insufficient support in a CNO class");
    Require(identities.size() >= kClassificationCandidates, "reference population must contain at least " +
        std::to_string(kClassificationCandidates) + " references");
    return counts;
}

FeatureVector FittedClassificationState::Transform(const std::array<double, 2> & geometry,
    std::span<const double> signal) const
{
    if (!signal.empty() && geometry.size() + signal.size() != dimensions)
        throw std::invalid_argument("Incorrect number of classification features.");
    auto packed = DecodeElementFeatures(geometry, signal);
    for (std::size_t i = 0; i < geometry.size() + signal.size(); ++i)
        packed[i] = features::TransformFrozenMadValue(packed[i], mad[i]);
    return packed;
}

FittedClassificationModel FittedClassificationModel::Load(const fs::path & path)
{
    return Load(path, false);
}

void FittedClassificationModel::ValidateGeometryActivity() const
{
    Require(m_integrated.mad[0].active || m_integrated.mad[1].active, "both local geometry features are inactive");
}

std::vector<std::string> FittedClassificationModel::FeatureActivityWarnings() const
{
    constexpr std::array<std::string_view, 5> names{
        "Normalized neighbor distance sum", "Closest neighbor distance", "Relative integrated magnitude",
        "Relative width", "Signed integrated charge fraction"};
    std::vector<std::string> warnings;
    std::string inactive;
    for (std::size_t i = 0; i < m_integrated.dimensions; ++i)
    {
        if (m_integrated.mad[i].active) continue;
        if (!inactive.empty()) inactive += ", ";
        inactive += names[i];
    }
    if (!inactive.empty()) warnings.push_back("Inactive features in integrated state: " + inactive + ".");
    if (std::ranges::none_of(std::span{m_integrated.mad}.subspan(2), &features::MadColumn::active))
        warnings.emplace_back("All integrated own-signal features are inactive, so integrated reranking uses geometry only.");
    return warnings;
}

FittedClassificationModel FittedClassificationModel::Load(const fs::path & path, bool bundled)
{
    if (!fs::is_regular_file(path))
        throw std::runtime_error("Cannot open fitted classification model: " + path.string());
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) throw std::runtime_error("Cannot open fitted classification model: " + path.string());
    const auto size = static_cast<std::streamoff>(in.tellg());
    Require(size > 0, "artifact size mismatch");
    std::string bytes(static_cast<std::size_t>(size), '\0');
    in.seekg(0);
    Require(static_cast<bool>(in.read(bytes.data(), size)) && in.peek() == std::char_traits<char>::eof() && !in.bad(),
        "cannot read complete artifact");
    const auto digest = Digest(bytes);
    Require(!bundled || digest == kClassificationArtifactSha256, "artifact SHA-256 mismatch");

    auto document = json::parse(bytes, {}, {.numbers = json::number_precision::precise});
    auto & artifact = document.as_object();
    const auto version = artifact.at("format_version").as_int64();
    const auto & model_version = artifact.at("model_version").as_string();
    const bool legacy = version == kLegacyClassificationFormatVersion;
    const bool family_balanced = version == kFamilyBalancedClassificationFormatVersion;
    Require(family_balanced || (!bundled && (legacy || version == kClassificationFormatVersion)),
        "incompatible artifact format version (supported: 4 custom, 5, 6). Retrain using element_model_training.");
    Require(!model_version.empty() && (!bundled || model_version == kClassificationModelVersion), "invalid model identity");
    Require(artifact.at("feature_contract").as_string() == kClassificationFeatureContract &&
        artifact.at("numeric_encoding").as_string() == "ieee754-binary64-hex-bits" &&
        artifact.at("query_feature_encoding").as_string() == "boost-json-imprecise-v1" &&
        artifact.at("coordinate_contract").as_string() == "standardized-unweighted",
        "incompatible feature or coordinate contract");
    const auto & classes = artifact.at("class_order").as_array();
    Require(classes.size() == kClassificationClasses.size(), "invalid class count");
    for (std::size_t i = 0; i < classes.size(); ++i)
        Require(classes[i].as_string() == kClassificationClasses[i], "invalid class order");
    const auto & config = artifact.at("configuration").as_object();
    const auto candidates = config.at("geometry_candidates").as_int64();
    Require(candidates == static_cast<std::int64_t>(kClassificationCandidates),
        "incompatible geometry_candidates (found " + std::to_string(candidates) + ", requires " +
        std::to_string(kClassificationCandidates) + "). Retrain using element_model_training.");
    Require(config.at("neighbors").as_int64() == kClassificationNeighbors &&
        ReadBinary64(config.at("prior_alpha")) == kClassificationPriorAlpha &&
        ReadBinary64(config.at("geometry_weight")) == 1. && ReadBinary64(config.at("signal_weight")) == 1. &&
        config.at("candidate_pool").as_string() == "signal-qualified-geometry" &&
        config.at("search").as_string() == "exact-squared-distance" &&
        config.at("ties").as_string() == "accession-serial-and-class-order" &&
        config.at("missing_signal").as_string() == "unavailable", "invalid inference configuration");
    if (!legacy)
        Require(config.at("voting_policy").as_string() == kClassificationVotingPolicy, "unsupported voting policy");

    FittedClassificationModel model;
    model.m_version = model_version;
    model.m_artifact_sha256 = digest;
    model.m_provenance = artifact.at("provenance").as_object();
    model.m_identities = ReadIdentities(artifact.at("identities").as_array());
    model.m_class_counts = ValidateIdentities(model.m_identities, legacy);
    const auto reference_count = model.m_identities.size();
    Require(!bundled || (reference_count == kReferenceCount && model.m_class_counts == kClassCounts &&
        IsBundledInventory(model.m_identities)), "incorrect bundled reference source or class support");
    const auto & states = artifact.at("states").as_object();
    model.m_integrated = ReadState(states.at("integrated").as_object(), 5, model.m_class_counts, reference_count);
    const auto * rejection = artifact.if_contains("rejection");
    Require(rejection && rejection->is_object(), "missing rejection calibration");
    const auto & calibration = rejection->as_object();
    model.m_family_balanced = family_balanced;
    const auto & integrated = calibration.at("integrated").as_object();
    model.m_integrated_alpha = legacy ? kLegacyIntegratedRejectionAlpha : ReadBinary64(integrated.at("alpha"));
    model.m_integrated_calibration = ReadCalibration(integrated, kIntegratedRejectionNeighbors, model.m_integrated_alpha);
    model.m_calibration_provenance = calibration.at("provenance").as_object();
    const auto & sources = model.m_calibration_provenance.at("integrated").as_array();
    Require(!sources.empty(), "missing Integrated calibration provenance");
    if (legacy)
    {
        model.m_legacy_geometry_calibration = ReadCalibration(calibration.at("geometry").as_object(),
            kGeometryRejectionNeighbors, kLegacyGeometryRejectionAlpha);
        Require(!model.m_calibration_provenance.at("geometry").as_array().empty(), "missing legacy Geometry calibration provenance");
    }
    else
    {
        Require(model.m_calibration_provenance.size() == 1 && calibration.size() == (family_balanced ? 4 : 3),
            "Integrated-only rejection requires exclusively Integrated state");
        const auto & support = model.m_integrated_calibration.support;
        if (family_balanced)
        {
            Require(integrated.size() == 4 && model.m_integrated_alpha == kFamilyBalancedAlpha &&
                calibration.at("weighting").as_string() == kFamilyBalancedWeighting, "invalid weighted calibration policy");
            ValidateWeightedCalibration(sources, support);
        }
        else
        {
            Require(sources.size() == 1, "unweighted calibration requires exactly one source");
            Require(integrated.size() == 5 &&
                integrated.at("ranks") == QuantileRanks(model.m_integrated_alpha, support), "invalid Integrated quantile ranks");
            const auto qualified = sources.front().as_object().at("qualified_count").to_number<std::size_t>();
            Require(support[0] <= qualified && support[1] <= qualified - support[0] &&
                support[2] == qualified - support[0] - support[1], "Integrated calibration support differs from provenance");
        }
        Require(model.m_provenance.at("class_counts") == json::value_from(model.m_class_counts),
            "training class support differs from provenance");
    }
    Require(calibration.at("method").as_string() == model.RejectionMethod(), "incompatible rejection method");
    model.ValidateGeometryActivity();
    const auto * checksum = artifact.if_contains("payload_sha256");
    Require(checksum && checksum->is_string(), "missing artifact integrity digest");
    const auto expected = std::string(checksum->as_string());
    artifact.erase("payload_sha256");
    Require(Digest(json::serialize(artifact)) == expected, "artifact payload SHA-256 mismatch");
    return model;
}

std::string_view FittedClassificationModel::RejectionMethod() const
{
    if (m_legacy_geometry_calibration) return kLegacyRejectionMethod;
    return m_family_balanced ? kFamilyBalancedRejectionMethod : kIntegratedRejectionMethod;
}

json::object FittedClassificationModel::RejectionMetadata() const
{
    const auto view = [](const RejectionCalibration & state, std::size_t neighbors, double alpha) {
        return json::object{{"neighbors", neighbors}, {"alpha", alpha},
            {"support", json::value_from(state.support)}, {"cutoffs", json::value_from(state.cutoffs)}};
    };
    json::object result{{"method", RejectionMethod()},
        {"provenance", m_calibration_provenance},
        {"integrated", view(m_integrated_calibration, kIntegratedRejectionNeighbors, m_integrated_alpha)}};
    if (m_legacy_geometry_calibration)
        result["geometry"] = view(*m_legacy_geometry_calibration, kGeometryRejectionNeighbors, kLegacyGeometryRejectionAlpha);
    else if (m_family_balanced) result["weighting"] = kFamilyBalancedWeighting;
    else result.at("integrated").as_object()["ranks"] = QuantileRanks(m_integrated_alpha, m_integrated_calibration.support);
    return result;
}

FittedClassificationModel FittedClassificationModel::LoadBundled()
{
    auto directory = ResourceOrigin();
    for (;;)
    {
        for (const fs::path location : {RHBM_GEM_CLASSIFICATION_MODEL_DIR, "share/RHBM_GEM/models"})
        {
            const auto candidate = directory / location / kModelFile;
            if (fs::is_regular_file(candidate)) return Load(candidate, true);
        }
        const auto parent = directory.parent_path();
        if (parent == directory) break;
        directory = parent;
    }
    throw std::runtime_error("Cannot locate bundled classification model " + std::string(kModelFile) + ".");
}

void FittedClassificationModel::Save(const fs::path & path, const json::object & distributions) const
{
    json::array identities;
    identities.reserve(m_identities.size());
    for (const auto & identity : m_identities)
        identities.emplace_back(json::array{identity.accession, identity.serial, identity.label});
    json::object artifact{
        {"format_version", FormatVersion()}, {"model_version", m_version}, {"feature_contract", kClassificationFeatureContract},
        {"class_order", json::value_from(kClassificationClasses)}, {"numeric_encoding", "ieee754-binary64-hex-bits"},
        {"coordinate_contract", "standardized-unweighted"}, {"query_feature_encoding", "boost-json-imprecise-v1"},
        {"configuration", json::object{
            {"neighbors", kClassificationNeighbors}, {"geometry_candidates", kClassificationCandidates},
            {"prior_alpha", WriteBinary64(kClassificationPriorAlpha)}, {"geometry_weight", WriteBinary64(1.)},
            {"signal_weight", WriteBinary64(1.)},
            {"candidate_pool", "signal-qualified-geometry"}, {"search", "exact-squared-distance"},
            {"ties", "accession-serial-and-class-order"}, {"missing_signal", "unavailable"}}},
        {"provenance", m_provenance}, {"identities", std::move(identities)},
        {"states", json::object{{"integrated", WriteState(m_integrated)}}},
        {"rejection", json::object{{"method", RejectionMethod()},
            {"provenance", m_calibration_provenance},
            {"integrated", WriteCalibration(m_integrated_calibration, kIntegratedRejectionNeighbors, m_integrated_alpha)}}}};
    auto & rejection = artifact.at("rejection").as_object();
    if (m_legacy_geometry_calibration)
        rejection["geometry"] = WriteCalibration(*m_legacy_geometry_calibration, kGeometryRejectionNeighbors, kLegacyGeometryRejectionAlpha);
    else
    {
        artifact.at("configuration").as_object()["voting_policy"] = kClassificationVotingPolicy;
        if (m_family_balanced) rejection["weighting"] = kFamilyBalancedWeighting;
        else rejection.at("integrated").as_object()["ranks"] = QuantileRanks(m_integrated_alpha, m_integrated_calibration.support);
    }
    artifact["payload_sha256"] = Digest(json::serialize(artifact));

    const auto staging = path.parent_path() / ("." + path.filename().string() + ".pending");
    if (!fs::create_directory(staging))
        throw std::runtime_error("Fitted model output is already staged at " + staging.string());
    const auto staged_file = staging / "model.json";
    const auto scores_file = path.parent_path() / "calibration_scores.json";
    bool scores_published = false;
    try
    {
        std::ofstream out;
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.open(staged_file, std::ios::binary);
        out << json::serialize(artifact) << '\n';
        out.close();
        static_cast<void>(Load(staged_file));
        if (!distributions.empty())
        {
            const auto staged_scores = staging / scores_file.filename();
            out.open(staged_scores, std::ios::binary);
            out << json::serialize(json::object{{"model_payload_sha256", artifact.at("payload_sha256")},
                {"sources", distributions}}) << '\n';
            out.close();
            fs::create_hard_link(staged_scores, scores_file);
            scores_published = true;
        }
        // Publish the complete file atomically and refuse to replace an existing path.
        fs::create_hard_link(staged_file, path);
    }
    catch (...)
    {
        std::error_code ignored;
        if (scores_published) fs::remove(scores_file, ignored);
        fs::remove_all(staging, ignored);
        throw;
    }
    std::error_code ignored;
    fs::remove_all(staging, ignored);
}

} // namespace rhbm_gem::core::classifier

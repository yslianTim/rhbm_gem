#include "ClassificationOutput.hpp"
#include "utils/domain/FileFingerprint.hpp"

#include <rhbm_gem/utils/domain/Logger.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <boost/json.hpp>

#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>

namespace rhbm_gem::core::command_internal {

namespace fs = std::filesystem;
namespace json = boost::json;
using namespace classifier;
using Clock = std::chrono::steady_clock;

std::string OutputStem(std::string_view key)
{
    constexpr std::string_view hex = "0123456789ABCDEF";
    std::string filename;
    for (const char ch : key)
    {
        const auto c = static_cast<unsigned char>(ch);
        if ((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') ||
            c == '_' || c == '-' || c == '.')
            filename += ch;
        else
        {
            filename += '%';
            filename += hex[c >> 4];
            filename += hex[c & 15];
        }
    }
    return filename + "_element_prediction";
}

void CsvString(std::ostream & out, std::string_view value)
{
    out << '"';
    for (const char ch : value)
    {
        if (ch == '"') out << '"';
        out << ch;
    }
    out << '"';
}

std::string_view StatusName(PredictionStatus status)
{
    switch (status)
    {
    case PredictionStatus::Predicted: return "predicted";
    case PredictionStatus::Unknown: return "unknown";
    case PredictionStatus::Ambiguous: return "ambiguous";
    case PredictionStatus::Unavailable: return "unavailable";
    }
    throw std::logic_error("Unknown prediction status.");
}

constexpr std::array suffixes{".csv", "_sensitivity_runs.csv", "_sensitivity_summary.csv",
    "_sensitivity.png", "_sensitivity_metadata.json", "_metadata.json"};

ClassificationPublication::ClassificationPublication(const ElementPredictionRequest & request,
    std::vector<fs::path> inputs) : m_inputs(std::move(inputs))
{
    m_stem = OutputStem(request.model_key_tag);
    m_folder = request.output_dir / ("." + m_stem + ".pending");
    for (std::size_t i = 0; i < suffixes.size(); ++i)
        if (request.coordinate_sensitivity || i == 0 || i + 1 == suffixes.size())
            m_destinations.push_back(request.output_dir / (m_stem + suffixes[i]));
    Validate();
    if (!fs::create_directory(m_folder))
        throw std::runtime_error("Classification output is already staged at " + m_folder.string());
}

ClassificationPublication::~ClassificationPublication()
{
    if (m_preserve) return;
    std::error_code error;
    fs::remove_all(m_folder, error);
}

fs::path ClassificationPublication::Staged(PredictionFile file) const
{
    return m_folder / (m_stem + suffixes.at(static_cast<std::size_t>(file)));
}

void ClassificationPublication::Validate() const
{
    std::vector<fs::path> protected_paths;
    for (const auto & path : m_inputs)
    {
        if (path.empty()) continue;
        if (!fs::is_regular_file(path))
            throw std::runtime_error("Expected a regular classification input: " + path.string());
        protected_paths.push_back(fs::canonical(path));
    }
    for (const auto & path : m_destinations)
    {
        const auto status = fs::symlink_status(path);
        if (status.type() != fs::file_type::not_found && !fs::is_regular_file(status))
            throw std::runtime_error("Unsafe classification output destination: " + path.string());
        const auto normalized = fs::weakly_canonical(fs::absolute(path));
        for (const auto & other : protected_paths)
            if (normalized == other || (fs::exists(status) && fs::exists(other) && fs::equivalent(path, other)))
                throw std::runtime_error("Classification output conflicts with another file: " + path.string());
        protected_paths.push_back(normalized);
    }
}

void ClassificationPublication::Publish()
{
    std::vector<fs::path> staged, originals;
    for (std::size_t i = 0; i < m_destinations.size(); ++i)
    {
        const auto path = m_folder / m_destinations[i].filename();
        if (!fs::is_regular_file(fs::symlink_status(path)) || !fs::file_size(path))
            throw std::runtime_error("Missing or empty staged prediction file: " + path.string());
        staged.push_back(path);
        originals.push_back(m_folder / ("previous-" + std::to_string(i)));
    }
    Validate();
    std::vector<bool> backed_up(staged.size());
    std::size_t moved{};
    try
    {
        // Withdraw metadata first and publish both metadata files last.
        for (auto i = staged.size(); i-- > 0;)
            if (fs::exists(m_destinations[i]))
            {
                fs::rename(m_destinations[i], originals[i]);
                backed_up[i] = true;
            }
        for (; moved < staged.size(); ++moved)
            fs::rename(staged[moved], m_destinations[moved]);
    }
    catch (...)
    {
        for (std::size_t i = 0; i < staged.size(); ++i)
        {
            std::error_code error;
            if (i < moved) fs::remove(m_destinations[i], error);
            m_preserve |= static_cast<bool>(error);
            if (backed_up[i]) fs::rename(originals[i], m_destinations[i], error);
            m_preserve |= static_cast<bool>(error);
        }
        if (m_preserve)
            throw std::runtime_error("Classification publication failed. Recovery files retained in " + m_folder.string());
        throw;
    }
    Logger::Log(LogLevel::Info, "Saved element predictions to " + m_destinations.front().string());
}

void WritePredictionCsv(std::ostream & out, const ModelObject & model,
    const PreparedClassificationFeatures & features, std::span<const ElementPrediction> predictions,
    bool annotations_available)
{
    out << "atom_serial_id,chain_id,residue_id,atom_name,candidate_element,predicted_element,prediction_status,prediction_branch,"
        "geometry_available,signal_available,rejection_reason,signal_unavailable_reason,compatible_elements,"
        "compatibility_C,compatibility_N,compatibility_O,integrated_nonconformity_C,integrated_nonconformity_N,integrated_nonconformity_O,"
        "vote_C,vote_N,vote_O,score_C,score_N,score_O\n";
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (std::size_t i = 0; i < predictions.size(); ++i)
    {
        const auto & prediction = predictions[i];
        const auto * atom = model.FindAtomPtr(prediction.serial);
        out << prediction.serial << ',';
        if (annotations_available)
        {
            CsvString(out, atom->GetChainID());
            out << ',' << atom->GetSequenceID() << ',';
            CsvString(out, atom->GetAtomID());
        }
        else out << ",,";
        out << ',' << (prediction.candidate ? kClassificationClasses[*prediction.candidate] : "")
            << ',' << (prediction.element ? kClassificationClasses[*prediction.element] : "")
            << ',' << StatusName(prediction.status) << ',' << (prediction.candidate ? "integrated" : "unavailable")
            << ',' << (prediction.geometry_available ? "true" : "false")
            << ',' << (prediction.signal_available ? "true" : "false") << ',' << prediction.failure_reason
            << ',' << features.targets[i].signal_unavailable_reason << ',';
        if (prediction.candidate)
        {
            std::string compatible;
            for (std::size_t label = 0; label < kClassificationClasses.size(); ++label)
            {
                if (!prediction.rejection.compatible[label]) continue;
                if (!compatible.empty()) compatible += ',';
                compatible += kClassificationClasses[label];
            }
            CsvString(out, compatible);
            for (const auto value : prediction.rejection.compatibility) out << ',' << value;
            for (const auto value : prediction.integrated_nonconformity) out << ',' << value;
            for (const auto vote : prediction.raw_votes) out << ',' << vote;
            for (const auto score : prediction.adjusted_scores) out << ',' << score;
        }
        else out << ",,,,,,,,,,,,";
        out << '\n';
    }
}

json::object WriteClassificationOutput(const ClassificationPublication & publication,
    const ElementPredictionRequest & request, const ModelObject & model,
    const FittedClassificationModel & fitted,
    const PreparedClassificationFeatures & features, std::span<const ElementPrediction> predictions,
    const ClassificationPredictionTimings & timing, Clock::time_point start,
    double snapshot_seconds, double artifact_seconds, double index_seconds, double inference_seconds,
    const json::array & warnings, bool annotations_available)
{
    const auto write_start = Clock::now();
    const auto csv = publication.Staged(PredictionFile::Csv);
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.imbue(std::locale::classic());
    out.open(csv, std::ios::binary);
    WritePredictionCsv(out, model, features, predictions, annotations_available);
    out.close();
    ClassSupport element_counts{};
    std::array<std::size_t, 4> status_counts{};
    for (const auto & prediction : predictions)
    {
        ++status_counts[static_cast<std::size_t>(prediction.status)];
        if (prediction.element) ++element_counts[*prediction.element];
    }

    json::object provenance{{"pdb_id",model.GetPdbID()},{"emdb_id",model.GetEmdID()},
        {"resolution_method",model.GetResolutionMethod()}};
    if (const auto resolution = model.GetResolution(); std::isfinite(resolution) && resolution > 0.)
        provenance["resolution_angstrom"] = resolution;
    if (const auto & joint = model.GetAnalysisView().GetJointResult())
    {
        const auto & m = joint->metadata;
        provenance["model_sha256"] = json::value_from(m.model_sha256);
        provenance["map_sha256"] = json::value_from(m.map_sha256);
        provenance["grid_size"] = json::value_from(m.grid_size);
        provenance["grid_spacing_angstrom"] = json::value_from(m.grid_spacing);
        provenance["grid_origin_angstrom"] = json::value_from(m.origin);
        provenance["map_simulation"] = m.simulation;
        provenance["normalization_divisor"] = m.map_normalization->divisor;
    }
    provenance["identity_verification"] = "persisted snapshot and Output/Joint identities";
    provenance["annotations_available"] = annotations_available;
    provenance["map_bytes_reread"] = false;

    const auto csv_sha = FileSha256(csv);
    json::object element_totals, status_totals;
    for (std::size_t label = 0; label < kClassificationClasses.size(); ++label)
        element_totals[kClassificationClasses[label]] = element_counts[label];
    for (std::size_t i = 0; i < status_counts.size(); ++i)
        status_totals[StatusName(static_cast<PredictionStatus>(i))] = status_counts[i];
    const auto unavailable = status_counts[static_cast<std::size_t>(PredictionStatus::Unavailable)];
    json::array feature_names;
    for (const auto & field : kElementFeatures) feature_names.emplace_back(field.name);
    json::object metadata{
        {"output_format_version",4},{"model_version",fitted.Version()},{"model_format_version",kClassificationFormatVersion},
        {"feature_contract",kClassificationFeatureContract},
        {"artifact_sha256",fitted.ArtifactSha256()},{"model_source",request.element_model_file.empty() ? "bundled" : "custom"},
        {"reference_count",fitted.Identities().size()},{"model_key",request.model_key_tag},
        {"joint_run_id",features.joint_run_id.empty() ? json::value{} : json::value{features.joint_run_id}},
        {"provenance",std::move(provenance)},{"rejection",fitted.RejectionMetadata()},
        {"target_scope",request.atom_ids_path.empty() ? "stored-non-hydrogen-output" : "explicit-output-serials"},
        {"target_count",predictions.size()},{"integrated_count",predictions.size() - unavailable},
        {"status_counts",std::move(status_totals)},{"predicted_element_counts",std::move(element_totals)},
        {"integrity_status","passed"},{"warnings",warnings},
        {"csv_file",csv.filename().string()},{"csv_sha256",csv_sha},
        {"workers",request.job_count},
        {"joint_population",json::object{
            {"accepted_output",features.accepted_output},{"accepted_buffer",features.accepted_buffer},
            {"fixed_halo",features.fixed_halo},{"lower_width_bound",features.lower_bound},
            {"upper_width_bound",features.upper_bound},{"median_width_angstrom",json::value_from(features.median_width)},
            {"median_integrated_magnitude",json::value_from(features.median_magnitude)},
            {"original_map_union_mad_1_2a",json::value_from(features.map_union_mad)},
            {"original_map_union_median_1_2a",json::value_from(features.map_union_median)}}},
        {"classifier",json::object{{"classes",json::value_from(kClassificationClasses)},
            {"geometry","normalized-distance-sum-neighbor-means-and-weighted-angular-cosine-dispersion"},{"signal","integrated-jce-own-signal"},
            {"feature_names",std::move(feature_names)},
            {"map_signal","original-grid-v3"},{"denominator","1.4826-times-all-output-unique-grid-index-mad"},
            {"map_range_angstrom","1 < r <= 2"},
            {"neighbor_radius_angstrom",features::kLocalGeometryRadius},
            {"angular_weight_center","third-nearest-distance"},{"angular_transition_width_angstrom",features::kAngularTransitionWidth},
            {"dimensions",kElementFeatures.size()},{"candidate_pool","all-references"},
            {"search","exact-squared-distance"},
            {"voting_neighbors",kClassificationNeighbors},{"prior_alpha",kClassificationPriorAlpha},
            {"signal_weight",1.},{"geometry_weight",1.},{"voting_policy",kClassificationVotingPolicy}}},
        {"score_semantics","prior-adjusted vote scores and cutoff-relative compatibility; neither is a probability"},
        {"seconds",json::object{{"snapshot_load",snapshot_seconds},{"artifact_load",artifact_seconds},
            {"reference_index_build",index_seconds},
            {"geometry",features.geometry_seconds},{"joint_statistics",features.joint_statistics_seconds},
            {"features",features.feature_seconds},{"inference_wall",inference_seconds},
            {"transformation_worker_sum",timing.transformation},
            {"integrated_search_worker_sum",timing.integrated_search},
            {"voting_worker_sum",timing.voting},{"rejection_worker_sum",timing.rejection},
            {"csv_and_checksum",std::chrono::duration<double>(Clock::now() - write_start).count()},
            {"total_to_metadata",std::chrono::duration<double>(Clock::now() - start).count()}}}};
    std::ofstream sidecar;
    sidecar.exceptions(std::ios::badbit | std::ios::failbit);
    sidecar.open(publication.Staged(PredictionFile::Metadata), std::ios::binary);
    sidecar << json::serialize(metadata) << '\n';
    sidecar.close();
    return metadata;
}

} // namespace rhbm_gem::core::command_internal

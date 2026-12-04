#include "detail/CommandRunner.hpp"
#include "detail/ClassificationTargetSerials.hpp"
#include "core/classifier/ClassificationEvaluation.hpp"
#include "core/classifier/ClassificationProvenance.hpp"
#include "core/classifier/ElementClassifier.hpp"
#include "utils/domain/FileFingerprint.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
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
#include <sstream>

namespace rhbm_gem::core {
namespace {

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

std::string_view BranchName(ClassificationBranch branch)
{
    switch (branch)
    {
    case ClassificationBranch::Integrated: return "integrated";
    case ClassificationBranch::GeometryFallback: return "geometry-fallback";
    case ClassificationBranch::Unavailable: return "unavailable";
    }
    throw std::logic_error("Unknown classification branch.");
}

std::string Percent(std::optional<double> value)
{
    if (!value) return "N/A";
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text << std::fixed << std::setprecision(2) << *value * 100. << '%';
    return text.str();
}

void LogClassificationEvaluation(const ModelObject & model, std::span<const ElementPrediction> predictions,
    std::string_view model_version)
{
    std::vector<ClassificationOutcome> outcomes;
    outcomes.reserve(predictions.size());
    for (const auto & row : predictions)
        outcomes.push_back({ClassificationLabel(model.FindAtomPtr(row.serial)->GetElement()), row.element});

    const auto result = EvaluateClassification(outcomes);
    if (!result.evaluated_count)
        Logger::Log(LogLevel::Warning, "No element predictions with usable CNOS reference labels to evaluate.");
    std::ostringstream log;
    log.imbue(std::locale::classic());
    log << "Element Prediction Performance\n" << "Model: " << model_version << '\n'
        << "Element   Count   Recall  Precision   BA(OvR)  Acc.(OvR)\n";
    for (std::size_t i = 0; i < result.per_element.size(); ++i)
    {
        const auto & metrics = result.per_element[i];
        log << std::left << std::setw(7) << kClassificationClasses[i] << std::right
            << std::setw(8) << metrics.support << std::setw(9) << Percent(metrics.recall)
            << std::setw(11) << Percent(metrics.precision) << std::setw(10) << Percent(metrics.balanced_accuracy)
            << std::setw(11) << Percent(metrics.accuracy) << '\n';
    }
    log << "Overall Accuracy          : " << Percent(result.accuracy) << '\n'
        << "Overall Balanced Accuracy : " << Percent(result.balanced_accuracy) << '\n'
        << "Prediction Coverage        : " << Percent(result.coverage) << '\n'
        << "Effective Accuracy         : " << Percent(result.effective_accuracy) << '\n'
        << "Evaluated                  : " << result.evaluated_count << " / " << result.labeled_count << '\n'
        << "Requested                  : " << result.requested_count << '\n'
        << "Correct predictions        : " << result.correct_count << '\n'
        << "Unavailable (labeled)      : " << result.unavailable_count << '\n'
        << "Excluded labels            : " << result.excluded_label_count;
    Logger::Log(LogLevel::Info, log.str());
}

class ClassificationPublication
{
public:
    explicit ClassificationPublication(fs::path folder) : m_folder(std::move(folder))
    {
        if (!fs::create_directory(m_folder))
            throw std::runtime_error("Classification output is already staged at " + m_folder.string());
    }

    ~ClassificationPublication()
    {
        if (m_preserve) return;
        std::error_code error;
        fs::remove_all(m_folder, error);
    }

    fs::path Csv() const { return m_folder / "new.csv"; }
    fs::path Metadata() const { return m_folder / "new.json"; }

    void Publish(const fs::path & csv, const fs::path & metadata, const fs::path & database, const fs::path & model_file)
    {
        const std::array destinations{csv, metadata};
        const std::array originals{m_folder / "previous.csv", m_folder / "previous.json"};
        const std::array staged{Csv(), Metadata()};
        std::array<bool, 2> exists{}, backed_up{}, moved{};
        for (std::size_t i = 0; i < destinations.size(); ++i)
        {
            const auto status = fs::symlink_status(destinations[i]);
            exists[i] = fs::exists(status);
            if (exists[i] && (!fs::is_regular_file(status) || fs::equivalent(destinations[i], database) ||
                (!model_file.empty() && fs::equivalent(destinations[i], model_file))))
                throw std::runtime_error("Unsafe classification output destination: " + destinations[i].string());
        }
        try
        {
            for (const auto i : {1u, 0u})
                if (exists[i])
                {
                    fs::rename(destinations[i], originals[i]);
                    backed_up[i] = true;
                }
            for (const auto i : {0u, 1u})
            {
                fs::rename(staged[i], destinations[i]);
                moved[i] = true;
            }
        }
        catch (...)
        {
            for (const auto i : {0u, 1u})
            {
                std::error_code error;
                if (moved[i]) fs::remove(destinations[i], error);
                m_preserve |= static_cast<bool>(error);
                if (backed_up[i]) fs::rename(originals[i], destinations[i], error);
                m_preserve |= static_cast<bool>(error);
            }
            if (m_preserve)
                throw std::runtime_error("Classification publication failed; recovery files retained in " + m_folder.string());
            throw;
        }
    }

private:
    fs::path m_folder;
    bool m_preserve{};
};

void WriteClassificationOutput(const ElementPredictionRequest & request, const ModelObject & model,
    const FittedClassificationModel & fitted,
    const PreparedClassificationFeatures & features, std::span<const ElementPrediction> predictions,
    const ClassificationPredictionTimings & timing, Clock::time_point start,
    double snapshot_seconds, double artifact_seconds, double index_seconds, double inference_seconds,
    const json::array & warnings)
{
    const auto write_start = Clock::now();
    const auto stem = OutputStem(request.model_key_tag);
    const auto csv = request.output_dir / (stem + ".csv");
    const auto json_path = request.output_dir / (stem + "_metadata.json");
    ClassificationPublication publication(request.output_dir / ("." + stem + ".pending"));
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.imbue(std::locale::classic());
    out.open(publication.Csv(), std::ios::binary);
    out << "atom_serial_id,chain_id,residue_id,atom_name,predicted_element,prediction_status,prediction_branch,"
        "geometry_available,signal_available,failure_reason,signal_unavailable_reason,"
        "vote_C,vote_N,vote_O,vote_S,score_C,score_N,score_O,score_S\n";
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    std::size_t integrated{}, fallback{}, unavailable{};
    for (std::size_t i = 0; i < predictions.size(); ++i)
    {
        const auto & prediction = predictions[i];
        const auto * atom = model.FindAtomPtr(prediction.serial);
        out << prediction.serial << ',';
        CsvString(out, atom->GetChainID());
        out << ',' << atom->GetSequenceID() << ',';
        CsvString(out, atom->GetAtomID());
        out << ',' << (prediction.element ? kClassificationClasses[*prediction.element] : "") << ','
            << (prediction.element ? "predicted" : "unavailable") << ',' << BranchName(prediction.branch)
            << ',' << (prediction.geometry_available ? "true" : "false")
            << ',' << (prediction.signal_available ? "true" : "false") << ',' << prediction.failure_reason
            << ',' << features.targets[i].signal_unavailable_reason;
        if (prediction.element)
        {
            for (const auto vote : prediction.raw_votes) out << ',' << vote;
            for (const auto score : prediction.adjusted_scores) out << ',' << score;
        }
        else out << ",,,,,,,,";
        out << '\n';
        integrated += prediction.branch == ClassificationBranch::Integrated;
        fallback += prediction.branch == ClassificationBranch::GeometryFallback;
        unavailable += prediction.branch == ClassificationBranch::Unavailable;
    }
    out.close();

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
    provenance["identity_verification"] = "persisted v28 snapshot and Output/Joint identities";
    provenance["map_bytes_reread"] = false;

    const auto csv_sha = FileSha256(publication.Csv());
    json::object metadata{
        {"output_format_version",1},{"model_version",fitted.Version()},
        {"artifact_sha256",fitted.ArtifactSha256()},{"model_source",request.element_model_file.empty() ? "bundled" : "custom"},
        {"reference_count",fitted.Identities().size()},{"model_key",request.model_key_tag},
        {"joint_run_id",features.joint_run_id.empty() ? json::value{} : json::value{features.joint_run_id}},
        {"provenance",std::move(provenance)},{"assume_cnos",request.assume_cnos},
        {"target_scope",request.atom_ids_path.empty() ? "stored-non-hydrogen-output" : "explicit-output-serials"},
        {"target_count",predictions.size()},{"integrated_count",integrated},{"fallback_count",fallback},
        {"unavailable_count",unavailable},{"integrity_status","passed"},{"warnings",warnings},
        {"csv_file",csv.filename().string()},{"csv_sha256",csv_sha},
        {"workers",request.job_count},
        {"joint_population",json::object{
            {"accepted_output",features.accepted_output},{"accepted_buffer",features.accepted_buffer},
            {"fixed_halo",features.fixed_halo},{"lower_width_bound",features.lower_bound},
            {"upper_width_bound",features.upper_bound},{"median_width_angstrom",json::value_from(features.median_width)},
            {"median_integrated_magnitude",json::value_from(features.median_magnitude)}}},
        {"classifier",json::object{{"classes",json::value_from(kClassificationClasses)},
            {"geometry","F1"},{"signal","Y5"},{"geometry_candidates",kClassificationCandidates},
            {"voting_neighbors",kClassificationNeighbors},{"prior_alpha",kClassificationPriorAlpha},
            {"signal_weight",kClassificationSignalWeight},{"geometry_weight",1.},{"peeling_weight",0.}}},
        {"score_semantics","prior-adjusted decision scores; uncalibrated"},
        {"seconds",json::object{{"snapshot_load",snapshot_seconds},{"artifact_load",artifact_seconds},
            {"reference_index_build",index_seconds},
            {"geometry",features.geometry_seconds},{"joint_statistics",features.joint_statistics_seconds},
            {"features",features.feature_seconds},{"inference_wall",inference_seconds},
            {"candidate_worker_sum",timing.candidate_search},{"rerank_worker_sum",timing.reranking},
            {"voting_worker_sum",timing.voting},{"fallback_worker_sum",timing.fallback},
            {"csv_and_checksum",std::chrono::duration<double>(Clock::now() - write_start).count()},
            {"total_to_metadata",std::chrono::duration<double>(Clock::now() - start).count()}}}};
    std::ofstream sidecar;
    sidecar.exceptions(std::ios::badbit | std::ios::failbit);
    sidecar.open(publication.Metadata(), std::ios::binary);
    sidecar << json::serialize(metadata) << '\n';
    sidecar.close();
    publication.Publish(csv, json_path, request.database_path, request.element_model_file);
    Logger::Log(LogLevel::Info, "Saved element predictions to " + csv.string());
}

} // namespace

namespace command_internal {

CommandResult ExecuteElementPredictionCommand(const ElementPredictionRequest & request)
{
    CommandRunner<ElementPredictionRequest> runner;
    return runner.Run(request, [](auto & run, auto & options) {
        run.RequireExistingPath(options, &ElementPredictionRequest::database_path);
        run.RequireNonEmptyList(options, &ElementPredictionRequest::model_key_tag);
        run.RequireOptionalExistingPath(options, &ElementPredictionRequest::atom_ids_path);
        run.RequireOptionalExistingPath(options, &ElementPredictionRequest::element_model_file);
        if (!options.assume_cnos)
            run.AddFieldValidationError(&ElementPredictionRequest::assume_cnos, "Explicit CNOS scope is required.");
    }, [&](const auto & options) {
        try
        {
            const auto start = Clock::now();
            if (!fs::is_regular_file(options.database_path))
                throw std::invalid_argument("Analysis database must be a regular file.");
            const auto serials = ReadTargetSerials(options.atom_ids_path);
            const DataRepository repository(options.database_path, DataRepository::Access::ReadOnly);
            const auto model = repository.LoadModel(options.model_key_tag);
            if (model->GetKeyTag() != options.model_key_tag)
                throw std::invalid_argument("Saved Model key does not match the requested identity.");
            const auto model_start = Clock::now();
            auto fitted = options.element_model_file.empty() ? FittedClassificationModel::LoadBundled() :
                FittedClassificationModel::Load(options.element_model_file);
            const auto index_start = Clock::now();
            const ElementClassifier classifier(std::move(fitted));
            const auto preparation_start = Clock::now();
            json::array warnings;
            const auto warn = [&](const std::string & message) {
                warnings.push_back(json::value(message));
                Logger::Log(LogLevel::Warning, message);
            };
            const bool has_bundled_evidence = classifier.Model().ArtifactSha256() == kClassificationArtifactSha256;
            const auto & joint = model->GetAnalysisView().GetJointResult();
            if (!joint)
                warn("No saved Joint result. Only the Geometry fallback is available.");
            else if (joint->metadata.simulation)
                warn(has_bundled_evidence ?
                    "The saved map is a simulation, outside the bundled model's historical experimental domain." :
                    "The saved query map is a simulation.");
            if (has_bundled_evidence && model->GetResolution() >= 2.)
                warn("The stored resolution is outside the bundled model's historical range below 2.0 angstrom.");
            for (const auto & warning : classifier.Model().FeatureActivityWarnings()) warn(warning);

            const auto features = PrepareClassificationFeatures(*model, serials);
            const auto inference_start = Clock::now();
            ClassificationPredictionTimings timing;
            const auto predictions = classifier.Predict(features.targets, options.job_count, &timing);
            const auto inference_seconds = std::chrono::duration<double>(Clock::now() - inference_start).count();
            if (options.evaluate_labels)
            {
                std::vector<int> evaluated_targets;
                evaluated_targets.reserve(predictions.size());
                for (const auto & row : predictions) evaluated_targets.push_back(row.serial);
                const auto source = ReadClassificationSource(*model, features.joint_run_id);
                for (const auto & warning : ClassificationIndependenceWarnings(
                    classifier.Model(), source, evaluated_targets))
                    warn(warning);
            }
            WriteClassificationOutput(options, *model, classifier.Model(), features, predictions, timing, start,
                std::chrono::duration<double>(model_start - start).count(),
                std::chrono::duration<double>(index_start - model_start).count(),
                std::chrono::duration<double>(preparation_start - index_start).count(), inference_seconds, warnings);
            if (options.evaluate_labels) LogClassificationEvaluation(*model, predictions, classifier.Model().Version());
            return true;
        }
        catch (const std::exception & error)
        {
            runner.RequirePrepareCondition(false, error.what());
            return false;
        }
    });
}

} // namespace command_internal
} // namespace rhbm_gem::core

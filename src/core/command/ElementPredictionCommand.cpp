#include "detail/CommandRunner.hpp"
#include "detail/ClassificationTargetSerials.hpp"
#include "core/classifier/ClassificationEvaluation.hpp"
#include "core/classifier/ClassificationProvenance.hpp"
#include "core/classifier/ElementClassifier.hpp"
#include "detail/ClassificationOutput.hpp"
#include "detail/CoordinateSensitivity.hpp"
#include "detail/JointAnnotations.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <boost/json.hpp>

#include <chrono>
#include <iomanip>
#include <locale>
#include <sstream>

namespace rhbm_gem::core {
namespace {

namespace fs = std::filesystem;
namespace json = boost::json;
using namespace classifier;
using Clock = std::chrono::steady_clock;

std::string Percent(std::optional<double> value)
{
    if (!value) return "N/A";
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text << std::fixed << std::setprecision(2) << *value * 100. << '%';
    return text.str();
}

void WriteElementMetrics(std::ostream & log, const ClassificationEvaluationResult & result)
{
    log << "Element Support   Recall  Precision   BA(OvR)  Acc.(OvR)\n";
    for (std::size_t i = 0; i < result.per_element.size(); ++i)
    {
        const auto & metrics = result.per_element[i];
        log << std::left << std::setw(7) << (i < kClassificationClasses.size() ? kClassificationClasses[i] : "Other") << std::right
            << std::setw(8) << metrics.support << std::setw(9) << Percent(metrics.recall)
            << std::setw(11) << Percent(metrics.precision) << std::setw(10) << Percent(metrics.balanced_accuracy)
            << std::setw(11) << Percent(metrics.accuracy) << '\n';
    }
}

void LogClassificationEvaluation(const StratifiedClassificationEvaluation & result,
    std::string_view model_version)
{
    if (!result.all.labeled_count)
        Logger::Log(LogLevel::Warning, "No usable non-hydrogen labels to evaluate.");
    std::ostringstream log;
    log.imbue(std::locale::classic());
    log << "Element Prediction Performance\n" << "Model: " << model_version << "\n\nAll atoms\n";
    WriteElementMetrics(log, result.all);
    log << "\nMain-chain\n";
    WriteElementMetrics(log, result.main_chain);
    log << "\nSide-chain (all remaining targets)\n";
    WriteElementMetrics(log, result.side_chain);

    const std::array groups{&result.all, &result.main_chain, &result.side_chain};
    const auto write_row = [&](std::string_view label, auto cell) {
        log << '\n' << std::left << std::setw(28) << label << std::right;
        for (const auto * group : groups) log << std::setw(14) << cell(*group);
    };
    const auto write_percent = [&](std::string_view label, std::optional<double> ClassificationEvaluationResult::*metric) {
        write_row(label, [metric](const auto & group) { return Percent(group.*metric); });
    };
    using Metrics = ClassificationEvaluationResult;
    log << '\n' << std::left << std::setw(28) << "Metric" << std::right
        << std::setw(14) << "All" << std::setw(14) << "Main-chain" << std::setw(14) << "Side-chain";
    write_row("Evaluated", [](const auto & group) {
        return std::to_string(group.labeled_count) + " / " + std::to_string(group.labeled_count + group.excluded_label_count);
    });
    write_row("Excluded labels", [](const auto & group) { return group.excluded_label_count; });
    write_percent("Known Effective Accuracy", &Metrics::known_effective_accuracy);
    write_percent("Closed-set Accuracy", &Metrics::closed_accuracy);
    write_percent("Known Coverage", &Metrics::known_coverage);
    write_percent("Known False Rejection Rate", &Metrics::known_false_rejection);
    write_percent("Known Abstention Rate", &Metrics::known_abstention);
    write_percent("Unknown Recall", &Metrics::unknown_recall);
    write_percent("Unknown Precision", &Metrics::unknown_precision);
    write_percent("Unknown False Acceptance", &Metrics::unknown_false_acceptance);
    if (result.all.sulfur_unknown_recall) write_percent("S Unknown Recall", &Metrics::sulfur_unknown_recall);
    write_row("Ambiguous Count", [](const auto & group) { return group.ambiguous_count; });
    write_row("Unavailable Count", [](const auto & group) { return group.unavailable_count; });
    Logger::Log(LogLevel::Info, log.str());
}

} // namespace

namespace command_internal {

CommandResult ExecuteElementPredictionCommand(const ElementPredictionRequest & request)
{
    CommandRunner<ElementPredictionRequest> runner;
    return runner.Run(request, [](auto & run, auto & options) {
        run.RequireExistingPath(options, &ElementPredictionRequest::database_path);
        run.RequireOptionalExistingPath(options, &ElementPredictionRequest::joint_database);
        run.RequireNonEmptyList(options, &ElementPredictionRequest::model_key_tag);
        run.RequireOptionalExistingPath(options, &ElementPredictionRequest::atom_ids_path);
        run.RequireOptionalExistingPath(options, &ElementPredictionRequest::element_model_file);
        if (options.coordinate_sensitivity)
        {
            options.evaluate_labels = true;
            options.job_count = std::min(options.job_count, 4);
        }
        else if (!options.map_file_path.empty())
            run.RequirePrepareCondition(false, "Map overrides require --coordinate-sensitivity.");
    }, [&](ElementPredictionRequest options) {
        try
        {
            const auto start = Clock::now();
            if (!fs::is_regular_file(options.database_path))
                throw std::invalid_argument("Analysis database must be a regular file.");
            const DataRepository repository(options.database_path, DataRepository::Access::ReadOnly);
            auto model = repository.LoadModel(options.model_key_tag, options.joint_database);
            if (model->GetKeyTag() != options.model_key_tag)
                throw std::invalid_argument("Saved Model key does not match the requested identity.");
            if (options.coordinate_sensitivity) ResolveSensitivityInputs(options, *model);
            bool annotations_available = true;
            if (repository.RecordKind(options.model_key_tag) == DataRepository::Kind::Joint)
            {
                if (options.evaluate_labels || !options.model_file_path.empty())
                    model = LoadAnnotatedJoint(*model, options.model_file_path);
                else
                    annotations_available = LoadOptionalJointAnnotations(model);
                if (annotations_available && options.model_file_path.empty())
                    options.model_file_path = model->GetAnalysisView().GetJointResult()->metadata.model_path;
            }
            else if (!options.coordinate_sensitivity && !options.model_file_path.empty())
                throw std::invalid_argument("--model relocation requires a Joint-only snapshot.");
            ClassificationPublication publication(options, {options.database_path, options.joint_database, options.atom_ids_path,
                options.element_model_file.empty() ? FittedClassificationModel::BundledPath() : options.element_model_file,
                options.model_file_path, options.map_file_path});
            const auto serials = ReadTargetSerials(options.atom_ids_path);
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
            if (!annotations_available)
                warn("No verified annotations. Chain, residue and atom name fields are empty. Supply --model to restore them.");
            const auto & joint = model->GetAnalysisView().GetJointResult();
            if (!joint)
                warn("No saved Joint result. Prediction requires JCE Own Signal and original map observations.");
            else if (joint->metadata.simulation)
                warn(has_bundled_evidence ?
                    "The saved map is a simulation, outside the bundled model's historical experimental domain." :
                    "The saved query map is a simulation.");
            for (const auto & warning : classifier.Model().FeatureActivityWarnings()) warn(warning);

            const auto features = PrepareClassificationFeatures(*model, serials);
            const auto inference_start = Clock::now();
            ClassificationPredictionTimings timing;
            Logger::Log(LogLevel::Debug, "Global " + std::to_string(kElementFeatures.size()) +
                "D KNN: " + std::to_string(kClassificationNeighbors) + " neighbors from " +
                std::to_string(classifier.Model().Identities().size()) + " references.");
            const auto predictions = classifier.Predict(features.targets, options.job_count, &timing);
            const auto inference_seconds = std::chrono::duration<double>(Clock::now() - inference_start).count();
            StratifiedClassificationEvaluation evaluation;
            std::vector<int> evaluated_targets;
            if (options.evaluate_labels)
            {
                evaluation = EvaluateClassificationByChain(*model, predictions);
                evaluated_targets.reserve(predictions.size());
                for (const auto & row : predictions) evaluated_targets.push_back(row.serial);
                const auto source = ReadClassificationSource(*model, features.joint_run_id);
                for (const auto & warning : ClassificationIndependenceWarnings(
                    classifier.Model(), source, evaluated_targets))
                    warn(warning);
            }
            const auto metadata = WriteClassificationOutput(publication, options, *model, classifier.Model(), features, predictions, timing, start,
                std::chrono::duration<double>(model_start - start).count(),
                std::chrono::duration<double>(index_start - model_start).count(),
                std::chrono::duration<double>(preparation_start - index_start).count(), inference_seconds, warnings,
                annotations_available);
            if (options.evaluate_labels) LogClassificationEvaluation(evaluation, classifier.Model().Version());
            if (options.coordinate_sensitivity)
                RunCoordinateSensitivity(options, publication, *model, classifier, evaluated_targets,
                    evaluation, metadata);
            publication.Publish();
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

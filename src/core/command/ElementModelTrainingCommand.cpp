#include "detail/ClassificationTargetSerials.hpp"
#include "detail/CommandRunner.hpp"
#include "core/classifier/ClassificationModelTrainer.hpp"
#include "utils/domain/FileFingerprint.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <boost/json.hpp>

#include <fstream>
#include <sstream>

namespace rhbm_gem::core::command_internal {
namespace {

namespace fs = std::filesystem;
namespace json = boost::json;
using namespace classifier;

std::string NonEmptyString(const json::object & object, std::string_view field)
{
    const auto * value = object.if_contains(field);
    if (!value || !value->is_string() || value->as_string().empty())
        throw std::invalid_argument("Training manifest requires a nonempty string for " + std::string(field) + ".");
    return std::string(value->as_string());
}

void TrainElementModel(const ElementModelTrainingRequest & request)
{
    if (!fs::is_regular_file(request.training_manifest))
        throw std::invalid_argument("Training manifest must be a regular file.");
    std::ifstream input(request.training_manifest);
    if (!input) throw std::runtime_error("Cannot open training manifest: " + request.training_manifest.string());
    const auto document = json::parse(input, {}, {.numbers = json::number_precision::precise});
    const auto & manifest = document.as_object();
    const auto version = NonEmptyString(manifest, "model_version");
    const auto & datasets = manifest.at("datasets").as_array();
    if (datasets.empty()) throw std::invalid_argument("Training manifest must contain at least one dataset.");
    const auto * calibration = manifest.if_contains("calibration");
    if (!calibration || !calibration->is_object())
        throw std::invalid_argument("Training manifest requires Integrated calibration.");
    const auto & settings = calibration->as_object();
    const auto * sources = settings.if_contains("integrated");
    const bool family_balanced = settings.contains("weighting");
    if (settings.size() != (family_balanced ? 3 : 2) || !settings.contains("alpha") ||
        !sources || !sources->is_array() || sources->as_array().empty())
        throw std::invalid_argument("Training manifest requires a common alpha and Integrated calibration sources.");
    if (family_balanced && NonEmptyString(settings, "weighting") != kFamilyBalancedWeighting)
        throw std::invalid_argument("Unsupported Integrated calibration weighting in the training manifest.");
    if (!family_balanced && sources->as_array().size() != 1)
        throw std::invalid_argument("Multiple Integrated calibration sources require family-balanced weighting.");
    const auto alpha = settings.at("alpha").to_number<double>();
    static_cast<void>(EmpiricalQuantileRank(alpha, 1));
    if (family_balanced && alpha != kFamilyBalancedAlpha)
        throw std::invalid_argument("Family-balanced calibration requires alpha 0.05.");
    if (const auto * voting = manifest.if_contains("voting_policy");
        voting && (!voting->is_string() || voting->as_string() != kClassificationVotingPolicy))
        throw std::invalid_argument("Unsupported voting policy in the training manifest.");

    const auto base = request.training_manifest.parent_path();
    ClassificationModelTrainer trainer;
    const auto read_dataset = [&](const json::value & value, bool calibration_source)
    {
        const auto & dataset = value.as_object();
        const auto database = base / NonEmptyString(dataset, "database");
        const auto key = NonEmptyString(dataset, "model_key");
        const auto source = dataset.contains("source_id") ? NonEmptyString(dataset, "source_id") : key;
        try
        {
            if (!fs::is_regular_file(database))
                throw std::invalid_argument("Analysis database must be a regular file: " + database.string());
            if (dataset.contains("snapshot_sha256") && FileSha256(database) != NonEmptyString(dataset, "snapshot_sha256"))
                throw std::invalid_argument("Analysis snapshot SHA-256 does not match the manifest.");
            const auto serials = dataset.contains("atom_ids") ?
                ReadTargetSerials(base / NonEmptyString(dataset, "atom_ids")) : std::vector<int>{};
            const DataRepository repository(database, DataRepository::Access::ReadOnly);
            const auto model = repository.LoadModel(key);
            if (model->GetKeyTag() != key)
                throw std::invalid_argument("Saved Model key does not match the requested identity.");
            const auto & joint = model->GetAnalysisView().GetJointResult();
            if (dataset.contains("joint_run_id") && (!joint || !joint->contributor_reconstruction ||
                joint->contributor_reconstruction->joint_run_id != NonEmptyString(dataset, "joint_run_id")))
                throw std::invalid_argument("The saved Joint run ID does not match the manifest.");
            if (joint && joint->metadata.simulation)
                Logger::Log(LogLevel::Warning, "Training source " + source + " uses a simulated map.");
            const auto map_processing = dataset.contains("map_processing") ?
                NonEmptyString(dataset, "map_processing") : "unknown";
            const auto report = calibration_source ? trainer.AddCalibrationDataset(source, *model, serials, map_processing,
                family_balanced ? NonEmptyString(dataset, "family") : std::string{}) :
                trainer.AddDataset(source, *model, serials, map_processing);
            if (const auto * count = dataset.if_contains("reference_count"); count &&
                count->to_number<std::size_t>() != report.qualified_count)
                throw std::invalid_argument("Qualified CNO support does not match the manifest.");
            for (const auto & warning : report.warnings)
                Logger::Log(LogLevel::Warning, "Training source " + source + ": " + warning);
            std::ostringstream log;
            log << (calibration_source ? "Calibration source " : "Training source ") << source << " qualified " << report.qualified_count << " / "
                << report.requested_count << " targets";
            for (const auto & [reason, count] : report.excluded) log << '\n' << "  Excluded " << reason << ": " << count;
            Logger::Log(LogLevel::Info, log.str());
        }
        catch (const std::exception & error)
        {
            throw std::runtime_error(std::string(calibration_source ? "Calibration source " : "Training source ") + source + ": " + error.what());
        }
    };
    for (const auto & dataset : datasets) read_dataset(dataset, false);
    for (const auto & source : sources->as_array()) read_dataset(source, true);

    json::object distributions;
    const auto model = trainer.Fit(version, alpha, request.job_count, distributions);
    for (const auto & warning : model.FeatureActivityWarnings()) Logger::Log(LogLevel::Warning, warning);
    const auto path = request.output_dir / "custom_element_model.json";
    model.Save(path, distributions);
    std::ostringstream log;
    log << "Saved fitted element model to " << path.string() << '\n'
        << "Model version: " << model.Version() << '\n'
        << "Artifact SHA-256: " << FileSha256(path) << '\n'
        << "Qualified references: " << model.Identities().size();
    for (std::size_t i = 0; i < model.ClassCounts().size(); ++i)
        log << '\n' << "  " << kClassificationClasses[i] << ": " << model.ClassCounts()[i];
    Logger::Log(LogLevel::Info, log.str());
}

} // namespace

CommandResult ExecuteElementModelTrainingCommand(const ElementModelTrainingRequest & request)
{
    CommandRunner<ElementModelTrainingRequest> runner;
    return runner.Run(request, [](auto & run, auto & options) {
        run.RequireExistingPath(options, &ElementModelTrainingRequest::training_manifest);
    }, [&](const auto & options) {
        try
        {
            TrainElementModel(options);
            return true;
        }
        catch (const std::exception & error)
        {
            runner.RequirePrepareCondition(false, error.what());
            return false;
        }
    });
}

} // namespace rhbm_gem::core::command_internal

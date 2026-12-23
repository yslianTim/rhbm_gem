#include "detail/ClassificationTargetSerials.hpp"
#include "detail/CommandRunner.hpp"
#include "detail/PotentialAnalysis.hpp"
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
    if (datasets.size() < 2) throw std::invalid_argument("Training manifest requires at least two reconstructions.");
    const auto * calibration = manifest.if_contains("calibration");
    if (!calibration || !calibration->is_object())
        throw std::invalid_argument("Training manifest requires Integrated calibration.");
    const auto & settings = calibration->as_object();
    if (settings.contains("weighting"))
        throw std::invalid_argument("Remove calibration.weighting. LORO calibration assigns equal mass to each atom.");
    if (settings.size() != 2 || !settings.contains("alpha") || NonEmptyString(settings, "method") != kLoroCalibrationMethod)
        throw std::invalid_argument("Training manifest requires leave-one-reconstruction-out calibration.");
    if (settings.at("alpha").to_number<double>() != kCalibrationAlpha)
        throw std::invalid_argument("LORO calibration requires alpha 0.02.");
    if (const auto * voting = manifest.if_contains("voting_policy");
        voting && (!voting->is_string() || voting->as_string() != kClassificationVotingPolicy))
        throw std::invalid_argument("Unsupported voting policy in the training manifest.");

    const auto base = request.training_manifest.parent_path();
    ClassificationModelTrainer trainer;
    for (const auto & value : datasets)
    {
        const auto & dataset = value.as_object();
        const auto database = base / NonEmptyString(dataset, "database");
        const auto key = NonEmptyString(dataset, "model_key");
        const auto source = dataset.contains("source_id") ? NonEmptyString(dataset, "source_id") : key;
        const auto family = dataset.contains("family") ? NonEmptyString(dataset, "family") : "";
        try
        {
            if (!fs::is_regular_file(database))
                throw std::invalid_argument("Analysis database must be a regular file: " + database.string());
            if (dataset.contains("snapshot_sha256") && FileSha256(database) != NonEmptyString(dataset, "snapshot_sha256"))
                throw std::invalid_argument("Analysis snapshot SHA-256 does not match the manifest.");
            const auto serials = dataset.contains("atom_ids") ?
                ReadTargetSerials(base / NonEmptyString(dataset, "atom_ids")) : std::vector<int>{};
            const DataRepository repository(database, DataRepository::Access::ReadOnly);
            const auto parent = dataset.contains("joint_database") ?
                base / NonEmptyString(dataset, "joint_database") : fs::path{};
            auto model = repository.LoadModel(key, parent);
            if (model->GetKeyTag() != key)
                throw std::invalid_argument("Saved Model key does not match the requested identity.");
            if (repository.RecordKind(key) == DataRepository::Kind::Joint)
                model = LoadAnnotatedJoint(*model, dataset.contains("model_file") ?
                    base / NonEmptyString(dataset, "model_file") : fs::path{});
            else if (dataset.contains("model_file"))
                throw std::invalid_argument("model_file relocation requires a Joint-only snapshot.");
            const auto & joint = model->GetAnalysisView().GetJointResult();
            if (dataset.contains("joint_run_id") && (!joint ||
                joint->joint_run_id != NonEmptyString(dataset, "joint_run_id")))
                throw std::invalid_argument("The saved Joint run ID does not match the manifest.");
            if (joint && joint->metadata.simulation)
                Logger::Log(LogLevel::Warning, "Training source " + source + " uses a simulated map.");
            const auto map_processing = dataset.contains("map_processing") ?
                NonEmptyString(dataset, "map_processing") : "unknown";
            const auto report = trainer.AddDataset(source, *model, serials, map_processing, family);
            if (const auto * count = dataset.if_contains("reference_count"); count &&
                count->to_number<std::size_t>() != report.qualified_count)
                throw std::invalid_argument("Qualified CNO support does not match the manifest.");
            for (const auto & warning : report.warnings)
                Logger::Log(LogLevel::Warning, "Training source " + source + ": " + warning);
            std::ostringstream log;
            log << "Training source " << source << " qualified " << report.qualified_count << " / "
                << report.requested_count << " targets";
            for (const auto & [reason, count] : report.excluded) log << '\n' << "  Excluded " << reason << ": " << count;
            Logger::Log(LogLevel::Info, log.str());
        }
        catch (const std::exception & error)
        {
            throw std::runtime_error("Training source " + source + ": " + error.what());
        }
    }

    json::object distributions;
    const auto model = trainer.Fit(version, request.job_count, distributions);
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

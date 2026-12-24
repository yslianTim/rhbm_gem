#include "detail/CommandRunner.hpp"
#include "detail/JointAnnotations.hpp"
#include "detail/JointDatabase.hpp"
#include "data/io/QScoreStorage.hpp"
#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/core/PainterFunctions.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>
#include <rhbm_gem/utils/domain/ScopeTimer.hpp>

#include <algorithm>
#include <cstddef>
#include <exception>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

namespace rhbm_gem::core {

namespace {

struct PotentialDisplayInputs
{
    std::vector<std::unique_ptr<rhbm_gem::ModelObject>> model_objects;
    std::unordered_map<
        std::string,
        std::vector<std::unique_ptr<rhbm_gem::ModelObject>>> reference_model_groups;
};

std::optional<PotentialDisplayInputs> LoadPotentialDisplayInputs(
    const PotentialDisplayRequest & request)
{
    ScopeTimer timer{ "PotentialDisplayCommand::BuildDataObject" };
    try
    {
        DataRepository repository{ request.database_path, DataRepository::Access::ReadOnly };
        PotentialDisplayInputs inputs;
        const auto load = [&](const std::string & key) {
            auto model = repository.LoadModel(key, command_internal::JointDatabaseFor(request, key));
            if (request.painter_choice != PainterType::ATOM && request.painter_choice != PainterType::SIGNAL)
            {
                if (!model->GetAnalysisView().HasGroupedAnalysisData())
                    throw std::invalid_argument("This plot requires potential_rhbm group results for key '" + key + "'.");
            }
            else if (const auto & joint = model->GetAnalysisView().GetJointResult();
                     joint && !IsQualifiedJointAnalysisResult(*joint))
                throw std::invalid_argument("No qualified Joint points for key '" + key +
                    "'. Check the Joint database for diagnostics.");
            else if (request.painter_choice == PainterType::SIGNAL &&
                     repository.RecordKind(key) == DataRepository::Kind::Joint)
                command_internal::LoadOptionalJointAnnotations(model);
            if (!request.qscore_database.empty())
                qscore_storage::Load(request.qscore_database, key, *model);
            return model;
        };

        auto model_size{ request.model_key_tag_list.size() };
        size_t model_count{ 1 };
        Logger::Log(LogLevel::Info, "Load model object list:");
        inputs.model_objects.reserve(model_size);
        for (const auto & key : request.model_key_tag_list)
        {
            Logger::ProgressBar(model_count, model_size);
            inputs.model_objects.emplace_back(load(key));
            model_count++;
        }

        for (const auto & [map_key, key_tag_list] : request.reference_model_groups)
        {
            auto ref_model_size{ key_tag_list.size() };
            size_t ref_model_count{ 1 };
            auto & ref_model_objects{ inputs.reference_model_groups[map_key] };
            ref_model_objects.reserve(ref_model_size);
            Logger::Log(LogLevel::Info, "Load ["+ map_key +"] reference model object list:");
            for (const auto & key_tag : key_tag_list)
            {
                Logger::ProgressBar(ref_model_count, ref_model_size);
                ref_model_objects.emplace_back(load(key_tag));
                ref_model_count++;
            }
        }

        Logger::Log(LogLevel::Info,
            "Total number of model object sets to be display: "
            + std::to_string(request.model_key_tag_list.size()));
        return inputs;
    }
    catch(const std::exception & e)
    {
        Logger::Log(LogLevel::Error,
            "PotentialDisplayCommand::BuildDataObject : Failed to load display inputs: "
                + std::string(e.what()));
        return std::nullopt;
    }
}

bool ApplyDataObjectSelection(
    const std::vector<std::unique_ptr<ModelObject>> & model_objects,
    const std::vector<int> & atom_ids,
    CommandRunner<PotentialDisplayRequest> & runner)
{
    ScopeTimer timer{ "PotentialDisplayCommand::RunDataObjectSelection" };
    for (const auto & model : model_objects)
    {
        std::set<int> missing(atom_ids.begin(), atom_ids.end());
        model->SelectAtoms([&](const AtomObject & atom)
        {
            const auto entry = AtomLocalPotentialView::For(atom);
            if (!entry.IsAvailable()) return false;
            const auto & source = entry.GetJointStageEstimate().source;
            if (source.method != EstimateMethod::JointComponents) return atom_ids.empty();
            if (source.role != FittingRole::OutputTarget) return false;
            return atom_ids.empty() || missing.erase(atom.GetSerialID()) != 0;
        });
        if (!missing.empty())
        {
            std::string message = "No drawable Joint Output for key '" + model->GetKeyTag() + "' at atom serials";
            for (const int id : missing) message += " " + std::to_string(id);
            runner.AddFieldValidationError(&PotentialDisplayRequest::atom_ids, message);
            return false;
        }
    }
    return true;
}

ModelObjectList BuildModelObjectList(
    const std::vector<std::unique_ptr<rhbm_gem::ModelObject>> & model_objects)
{
    ModelObjectList model_list;
    model_list.reserve(model_objects.size());
    for (const auto & model_object : model_objects)
    {
        model_list.emplace_back(model_object.get());
    }
    return model_list;
}

ReferenceModelGroupMap BuildReferenceModelGroupMap(
    const std::unordered_map<
        std::string,
        std::vector<std::unique_ptr<rhbm_gem::ModelObject>>> & reference_model_groups)
{
    ReferenceModelGroupMap reference_model_group_map;
    for (const auto & [class_key, ref_model_list] : reference_model_groups)
    {
        auto & model_list{ reference_model_group_map[class_key] };
        model_list.reserve(ref_model_list.size());
        for (const auto & model_object : ref_model_list)
        {
            model_list.emplace_back(model_object.get());
        }
    }
    return reference_model_group_map;
}

void NormalizeAndValidateRequest(
    CommandRunner<PotentialDisplayRequest> & runner,
    PotentialDisplayRequest & request)
{
    runner.RequireEnum(request, &PotentialDisplayRequest::painter_choice);
    if (request.painter_choice != PainterType::ATOM)
        request.atom_ids.clear();
    else if (std::ranges::any_of(request.atom_ids, [](int id) { return id <= 0; }))
        runner.AddFieldValidationError(&PotentialDisplayRequest::atom_ids, "Atom serials must be positive.");
    command_internal::ValidateJointDatabases(runner, request);
    runner.RequireOptionalExistingPath(request, &PotentialDisplayRequest::qscore_database);
    if (!request.qscore_database.empty() && request.painter_choice != PainterType::SIGNAL)
        runner.AddFieldValidationError(&PotentialDisplayRequest::qscore_database,
            "External QScores require --painter signal.");
    runner.RequireNonEmptyList(request, &PotentialDisplayRequest::model_key_tag_list);
    for (const auto & [group_name, members] : request.reference_model_groups)
    {
        if (group_name.empty())
        {
            runner.AddFieldValidationError(&PotentialDisplayRequest::reference_model_groups,
                "Reference group name cannot be empty.");
            continue;
        }
        if (members.empty())
        {
            runner.AddFieldValidationError(&PotentialDisplayRequest::reference_model_groups,
                "Reference group '" + group_name + "' cannot be empty.");
        }
    }
}

bool ExecutePreparedRequest(const PotentialDisplayRequest & request, CommandRunner<PotentialDisplayRequest> & runner)
{
    auto inputs{ LoadPotentialDisplayInputs(request) };
    if (!inputs.has_value()) return false;

    if (!ApplyDataObjectSelection(inputs->model_objects, request.atom_ids, runner)) return false;

    ScopeTimer timer{ "PotentialDisplayCommand::RunDisplay" };
    const auto output_folder{ request.output_dir.string() };
    const auto model_objects{ BuildModelObjectList(inputs->model_objects) };
    switch (request.painter_choice)
    {
        case PainterType::GAUS:
        {
            PaintGaus(model_objects, output_folder);
            break;
        }
        case PainterType::SIGNAL:
        {
            PaintSignal(model_objects, output_folder);
            break;
        }
        case PainterType::COLLECTIVE:
        {
            PaintCollective(model_objects, BuildReferenceModelGroupMap(inputs->reference_model_groups), output_folder);
            break;
        }
        case PainterType::COMPARISON:
        {
            const auto reference_model_groups{
                BuildReferenceModelGroupMap(inputs->reference_model_groups)
            };
            PaintComparison(model_objects, reference_model_groups, output_folder);
            break;
        }
        case PainterType::DEMO:
        {
            const auto reference_model_groups{
                BuildReferenceModelGroupMap(inputs->reference_model_groups)
            };
            PaintDemo(model_objects, reference_model_groups, output_folder);
            break;
        }
        case PainterType::ATOM:
        {
            PaintAtom(model_objects, output_folder);
            break;
        }
        default:
            Logger::Log(LogLevel::Warning,
                        "Invalid painter choice input: ["
                        + std::to_string(static_cast<int>(request.painter_choice)) + "]");
            Logger::Log(LogLevel::Warning,
                        "Available Painter Choices:\n"
                        "  [0] GausPainter\n"
                        "  [2] ComparisonPainter\n"
                        "  [3] DemoPainter\n"
                        "  [4] AtomPainter\n"
                        "  [5] SignalPainter\n"
                        "  [6] CollectivePainter");
            break;
    }
    return true;
}

} // namespace

namespace command_internal {

CommandResult ExecutePotentialDisplayCommand(const PotentialDisplayRequest & request)
{
    CommandRunner<PotentialDisplayRequest> runner;
    return runner.Run(request, NormalizeAndValidateRequest,
        [&](const auto & prepared) { return ExecutePreparedRequest(prepared, runner); });
}

} // namespace command_internal

} // namespace rhbm_gem::core

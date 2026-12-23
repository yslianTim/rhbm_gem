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
#include <rhbm_gem/utils/domain/AtomSelector.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>
#include <rhbm_gem/utils/domain/ScopeTimer.hpp>

#include <cstddef>
#include <exception>
#include <memory>
#include <optional>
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
        const bool filters = !request.pick_chain_id.empty() || !request.veto_chain_id.empty() ||
            !request.pick_residue.empty() || !request.veto_residue.empty() ||
            !request.pick_element.empty() || !request.veto_element.empty();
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
                    "'. Use result_dump --printer joint for diagnostics.");
            else if (repository.RecordKind(key) == DataRepository::Kind::Joint)
            {
                if (filters) model = command_internal::LoadAnnotatedJoint(*model);
                else if (request.painter_choice == PainterType::SIGNAL)
                    command_internal::LoadOptionalJointAnnotations(model);
            }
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

AtomSelector BuildAtomSelector(const PotentialDisplayRequest & request)
{
    AtomSelector selector;
    selector.PickChainID(request.pick_chain_id);
    selector.PickResidueType(request.pick_residue);
    selector.PickElementType(request.pick_element);
    selector.VetoChainID(request.veto_chain_id);
    selector.VetoResidueType(request.veto_residue);
    selector.VetoElementType(request.veto_element);
    return selector;
}

void ApplyModelSelection(rhbm_gem::ModelObject & model_object, AtomSelector & selector)
{
    model_object.SelectAtoms(
        [&selector](const rhbm_gem::AtomObject & atom)
        {
            return selector.GetSelectionFlag(
                       atom.GetChainID(),
                       atom.GetResidue(),
                       atom.GetElement())
                && rhbm_gem::AtomLocalPotentialView::For(atom).IsAvailable()
                && (rhbm_gem::AtomLocalPotentialView::For(atom).GetJointStageEstimate().source.method != EstimateMethod::JointComponents
                    || rhbm_gem::AtomLocalPotentialView::For(atom).GetJointStageEstimate().source.role == FittingRole::OutputTarget);
        });
}

void ApplyDataObjectSelection(
    const std::vector<std::unique_ptr<rhbm_gem::ModelObject>> & model_objects,
    AtomSelector & selector)
{
    ScopeTimer timer{ "PotentialDisplayCommand::RunDataObjectSelection" };
    for (const auto & model_object : model_objects)
    {
        ApplyModelSelection(*model_object, selector);
    }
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

bool ExecutePreparedRequest(const PotentialDisplayRequest & request)
{
    auto inputs{ LoadPotentialDisplayInputs(request) };
    if (!inputs.has_value()) return false;

    auto selector{ BuildAtomSelector(request) };
    ApplyDataObjectSelection(inputs->model_objects, selector);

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
            selector.Print();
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
    return CommandRunner<PotentialDisplayRequest>{}.Run(
        request,
        NormalizeAndValidateRequest,
        ExecutePreparedRequest);
}

} // namespace command_internal

} // namespace rhbm_gem::core

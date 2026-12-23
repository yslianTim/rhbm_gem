#include "detail/CommandRunner.hpp"
#include "detail/PotentialAnalysisDiagnostics.hpp"
#include "detail/PotentialAnalysis.hpp"
#include "detail/SimulationManifest.hpp"
#include "core/estimator/PotentialFittingWorkflow.hpp"
#include "core/estimator/joint_component/WidthCalibration.hpp"
#include "utils/domain/FileFingerprint.hpp"
#include "data/io/detail/JointResultJson.hpp"

#include "data/io/JointGeometry.hpp"
#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/io/ModelMapFileIO.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>
#include <rhbm_gem/data/object/JointAnalysisResult.hpp>
#include <rhbm_gem/data/object/ModelAnalysisEditor.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <iomanip>
#include <locale>
#include <memory>
#include <sstream>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace rhbm_gem::core {

std::string detail::BuildLowPassAdvice(const JointAnalysisResult & fit)
{
    using namespace joint_component;
    if (!fit.initialization.valid || IsQualifiedJointAnalysisResult(fit) || fit.metadata.simulation ||
        !fit.metadata.map_normalization || !fit.metadata.map_normalization->applied)
        return {};

    auto stem=std::filesystem::path{fit.metadata.map_path}.stem().string();
    std::ranges::transform(stem, stem.begin(), [](unsigned char ch) { return std::toupper(ch); });
    if (stem.ends_with("_LPF")) return {};

    // For unavailable calibration, the evidence stores donor and target counts
    // in value and threshold. Passed calibration stores the width bounds instead.
    const auto check=std::ranges::find_if(fit.evidence, [](const JointCheck & evidence)
    {
        return evidence.name=="global-width-calibration" && evidence.status==JointCheckStatus::Unavailable
            && evidence.scope==JointEvidenceScope::AssembledGlobal;
    });
    if (check==fit.evidence.end() || !check->value || !check->threshold ||
        *check->threshold<MinimumQualifiedWidthDonors)
        return {};

    std::string_view reason=check->reason;
    constexpr std::string_view prefix=WidthCalibrationUnavailablePrefix;
    if (!reason.starts_with(prefix)) return {};
    reason.remove_prefix(prefix.size());
    if (reason!=NoQualifiedWidthDonors && reason!=TooFewQualifiedWidthDonors &&
        reason!=InsufficientWidthDonorCoverage)
        return {};

    std::ostringstream advice;
    advice.imbue(std::locale::classic());
    advice << "[Joint] Qualified width donors: " << static_cast<std::size_t>(*check->value)
        << " / " << static_cast<std::size_t>(*check->threshold)
        << " (" << std::fixed << std::setprecision(2) << 100.0 * *check->value / *check->threshold
        << "% coverage, " << 100.0 * MinimumQualifiedDonorCoverage << "% required).\n"
        "Map signal quality may be insufficient for local Gaussian estimation. "
        "Verify map provenance and map-model alignment. If the input is an EMDB VA Raw Map, "
        "consider a resolution-matched low-pass filter before retrying potential_joint. "
        "Use the EMDB nominal resolution in angstroms:\n"
        "  python3 resources/tools/user/low_pass_filter.py \"<input-map>\" <EMDB-resolution>";
    return advice.str();
}

namespace {

struct PreparedPotentialAnalysisInputs
{
    std::unique_ptr<ModelObject> model_object;
    JointAnalysisMetadata metadata;
};

std::string TrimChainId(const std::string & chain_id)
{
    const auto first{ std::find_if_not(chain_id.begin(), chain_id.end(), [](unsigned char character)
    {
        return std::isspace(character) != 0;
    }) };
    if (first == chain_id.end())
    {
        return {};
    }
    const auto last{ std::find_if_not(chain_id.rbegin(), chain_id.rend(), [](unsigned char character)
    {
        return std::isspace(character) != 0;
    }).base() };
    return std::string(first, last);
}

void NormalizeAndValidateRequest(
    CommandRunner<PotentialJointRequest> & runner,
    PotentialJointRequest & request)
{
    runner.RequireExistingPath(request, &PotentialJointRequest::model_file_path);
    runner.RequireExistingPath(request, &PotentialJointRequest::map_file_path);
    runner.RequireNonEmptyList(request, &PotentialJointRequest::saved_key_tag);
    std::vector<std::string> selected_chain_ids;
    std::unordered_set<std::string> unique_chain_ids;
    bool has_empty_chain_id{};
    for (const auto & chain_id : request.selected_chain_ids)
    {
        auto normalized_chain_id{ TrimChainId(chain_id) };
        if (normalized_chain_id.empty())
        {
            has_empty_chain_id = true;
        }
        else if (unique_chain_ids.insert(normalized_chain_id).second)
        {
            selected_chain_ids.emplace_back(std::move(normalized_chain_id));
        }
    }
    request.selected_chain_ids = std::move(selected_chain_ids);
    if (has_empty_chain_id)
    {
        runner.AddFieldValidationError(&PotentialJointRequest::selected_chain_ids,
            "--select-chain cannot contain an empty chain ID.");
    }
    if (request.job_count > 4)
    {
        request.job_count = 4;
        runner.AddFieldNormalizationWarning(&PotentialJointRequest::job_count,
            "Joint initialization is limited to four workers.");
    }
}

} // namespace

namespace command_internal {

std::unique_ptr<MapObject> LoadPotentialMap(JointAnalysisMetadata & metadata)
{
#ifdef RHBM_GEM_TEST_INSTRUMENTATION
    ++potential_map_loads;
#endif
    auto map = ReadMap(metadata.map_path);
    if (!map || FileSha256(metadata.map_path) != metadata.map_sha256)
        throw std::runtime_error("Map SHA-256 changed while preparing Joint input.");
    JointMapNormalization normalization{!metadata.simulation, false, 1};
    if (!metadata.simulation)
    {
        const auto divisor = map->MapValueArrayNormalization();
        normalization.applied = divisor.has_value();
        normalization.divisor = divisor.value_or(1);
    }
    metadata.grid_size = map->GetGridSize();
    metadata.grid_spacing = map->GetGridSpacing();
    metadata.origin = map->GetOrigin();
    metadata.map_normalization = normalization;
    return map;
}

CommandOutcome PotentialOutcome(const JointAnalysisResult & fit)
{
    if (!fit.initialization.valid) return CommandOutcome::JointInitializationFailed;
    if (!IsQualifiedJointAnalysisResult(fit)) return CommandOutcome::JointNotConverged;
    return CommandOutcome::JointQualified;
}

CommandOutcome FitPotentialModel(ModelObject & model, MapObject & map, JointAnalysisMetadata metadata,
    int jobs, bool quiet)
{
    FitOptions options;
    options.joint_initialization_thread_size = jobs;
    options.quiet_mode = quiet;
    detail::RunJointWorkflow(map, model, options);

    const auto & fit = *model.GetAnalysisView().GetJointResult();
    metadata.support_sha256 = fit.metadata.support_sha256;
    metadata.geometry_sha256 = JointGeometrySha256(model);
    metadata.selection_sha256 = JointSelectionSha256(model);
    metadata.software = fit.metadata.software;
    metadata.solver = fit.metadata.solver;
    const auto outcome = PotentialOutcome(fit);
    model.EditAnalysis().UpdateJointMetadata(std::move(metadata));
    return outcome;
}

} // namespace command_internal

namespace {

bool ExecutePreparedRequest(
    const PotentialJointRequest & request,
    PreparedPotentialAnalysisInputs inputs,
    CommandOutcome & outcome)
{
    auto model_object = std::move(inputs.model_object);
    auto & metadata = inputs.metadata;
    metadata.map_path = std::filesystem::absolute(request.map_file_path).string();
    metadata.simulation = request.simulation_flag;
    auto map_object = command_internal::LoadPotentialMap(metadata);
    const auto fit_outcome = command_internal::FitPotentialModel(*model_object, *map_object, std::move(metadata), request.job_count, false);
    map_object.reset();

    DataRepository repository{ request.database_path };
    repository.SaveJoint(*model_object, request.saved_key_tag);
    outcome = fit_outcome;
    const auto & fit=*model_object->GetAnalysisView().GetJointResult();
    std::size_t available=0;
    for (const auto & component:fit.components)
    {
        available+=component.state.has_value();
        Logger::Log(LogLevel::Info,"Joint component "+component.id+": stop="+component.stop_reason+
            ", runtime_convergence="+std::string(joint_result_io::StatusText(component.runtime_convergence))+
            ", target_runtime_convergence="+std::string(joint_result_io::StatusText(component.target_runtime_convergence)));
    }
    Logger::Log(LogLevel::Info,"Joint result saved: search_completed="+std::to_string(fit.search_completed)+
        ", available_components="+std::to_string(available)+"/"+std::to_string(fit.components.size())+
        ", runtime_convergence="+std::string(joint_result_io::StatusText(fit.runtime_convergence))+
        ", target_runtime_convergence="+std::string(joint_result_io::StatusText(fit.target_runtime_convergence)));
    if (!fit.initialization.valid) Logger::Log(LogLevel::Warning,"Joint initialization unavailable: "+fit.initialization.reason);
    if (outcome == CommandOutcome::JointInitializationFailed)
    {
        Logger::Log(LogLevel::Warning,"Joint initialization failed; diagnostic result was saved (CLI exit 2).");
    }
    else if (outcome == CommandOutcome::JointNotConverged)
    {
        Logger::Log(LogLevel::Warning,"Joint fitting did not converge; diagnostic result was saved (CLI exit 3).");
        const auto advice=detail::BuildLowPassAdvice(fit);
        if (!advice.empty()) Logger::Log(LogLevel::Warning, advice);
    }
    else
    {
        Logger::Log(LogLevel::Info,"Joint fitting qualified.");
    }
    model_object->EditAnalysis().ClearTransientFitStates();
    return true;
}

void ValidatePreparedRequest(
    CommandRunner<PotentialJointRequest> & runner,
    const PotentialJointRequest & request,
    PreparedPotentialAnalysisInputs & inputs)
{
    try
    {
        inputs.model_object = ReadJointGeometry(request.model_file_path, &inputs.metadata);
    }
    catch (const std::exception & error)
    {
        runner.AddFieldValidationError(&PotentialJointRequest::model_file_path,
            "Unable to load model for target validation: " + std::string(error.what()));
        return;
    }
    if (inputs.model_object == nullptr)
    {
        runner.AddFieldValidationError(&PotentialJointRequest::model_file_path,
            "Unable to load model for target validation.");
        return;
    }

    const auto manifest = request.map_file_path.string() + ".simulation.json";
    try
    {
        inputs.metadata.map_sha256 = FileSha256(request.map_file_path);
        if (request.simulation_flag)
        {
            const auto width = simulation::ReadVerifiedBlurringWidth(
                manifest, *inputs.metadata.map_sha256, *inputs.metadata.model_sha256);
            inputs.model_object->ApplySimulationMetadata(width);
        }
    }
    catch (const std::exception & error)
    {
        runner.AddFieldValidationError(&PotentialJointRequest::map_file_path,
            (request.simulation_flag ? manifest : request.map_file_path.string()) + ": " + error.what());
        return;
    }

    std::unordered_set<std::string> available_chain_ids;
    for (const auto & atom : inputs.model_object->GetAtomList())
    {
        available_chain_ids.insert(atom->GetChainID());
    }
    bool has_unknown_chain{};
    for (const auto & chain_id : request.selected_chain_ids)
    {
        if (available_chain_ids.contains(chain_id))
        {
            continue;
        }
        has_unknown_chain = true;
        runner.AddFieldValidationError(&PotentialJointRequest::selected_chain_ids,
            "Chain ID '" + chain_id + "' specified by --select-chain does not exist in the model.");
    }
    if (has_unknown_chain)
    {
        return;
    }

    const std::unordered_set<std::string> selected_chain_ids{
        request.selected_chain_ids.begin(), request.selected_chain_ids.end()
    };
    inputs.model_object->SelectAtoms([&selected_chain_ids](const AtomObject & atom)
    {
        return atom.GetElement() != Element::HYDROGEN
            && (selected_chain_ids.empty() || selected_chain_ids.contains(atom.GetChainID()));
    });
    if (inputs.model_object->GetSelectedAtomCount() == 0)
    {
        runner.AddFieldValidationError(&PotentialJointRequest::selected_chain_ids,
            request.selected_chain_ids.empty()
                ? "The model contains no non-hydrogen target atoms."
                : "--select-chain selected no non-hydrogen target atoms.");
    }
}

} // namespace

namespace command_internal {

CommandResult ExecutePotentialJointCommand(const PotentialJointRequest & request)
{
    PreparedPotentialAnalysisInputs inputs;
    CommandOutcome outcome{CommandOutcome::Completed};
    auto result = CommandRunner<PotentialJointRequest>{}.Run(
        request,
        NormalizeAndValidateRequest,
        [&inputs](auto & runner, const auto & prepared)
        {
            ValidatePreparedRequest(runner, prepared, inputs);
        },
        [&inputs,&outcome](const PotentialJointRequest & prepared)
        {
            try { return ExecutePreparedRequest(prepared, std::move(inputs), outcome); }
            catch (const std::exception & error)
            {
                Logger::Log(LogLevel::Error,"PotentialJointCommand : "+std::string(error.what()));
                return false;
            }
        });
    result.outcome = outcome;
    return result;
}

} // namespace command_internal

} // namespace rhbm_gem::core

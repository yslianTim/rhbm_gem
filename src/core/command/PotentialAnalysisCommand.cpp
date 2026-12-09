#include "detail/CommandRunner.hpp"
#include "detail/PotentialAnalysisDiagnostics.hpp"
#include "core/estimator/PotentialFittingWorkflow.hpp"
#include "core/estimator/joint_component/WidthCalibration.hpp"
#include "utils/domain/FileFingerprint.hpp"
#include "data/io/detail/JointResultJson.hpp"

#include <rhbm_gem/core/QScoreHelper.hpp>
#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/io/ModelMapFileIO.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>
#include <rhbm_gem/data/object/JointAnalysisResult.hpp>
#include <rhbm_gem/data/object/ModelAnalysisEditor.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#include <algorithm>
#include <map>
#include <cctype>
#include <filesystem>
#include <iomanip>
#include <limits>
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
        "consider a resolution-matched low-pass filter before retrying potential_analysis. "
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

std::string BuildAtomCountingSummary(const ModelObject & model_object)
{
    std::map<Element, std::size_t> element_counts;
    for (const auto * atom : model_object.GetSelectedAtoms())
    {
        element_counts[atom->GetElement()]++;
    }

    std::string description{
        "Number of selected atom = " + std::to_string(model_object.GetSelectedAtomCount())
    };
    for (const auto & [element, count] : element_counts)
    {
        description +=
            "\n - Element type: " + ChemicalDataHelper::GetLabel(element) + " include "
            + std::to_string(count) + " atoms.";
    }
    return description;
}

std::string BuildAtomGroupingSummary(const ModelObject & model_object)
{
    return "Atomic model includes "
        + std::to_string(model_object.GetAnalysisView()
            .CollectAtomGroupKeys().size())
        + " atom groups.";
}

void NormalizeAndValidateRequest(
    CommandRunner<PotentialAnalysisRequest> & runner,
    PotentialAnalysisRequest & request)
{
    runner.RequireExistingPath(request, &PotentialAnalysisRequest::model_file_path);
    runner.RequireExistingPath(request, &PotentialAnalysisRequest::map_file_path);
    runner.RequireFiniteNonNegativeScalar(
        request, &PotentialAnalysisRequest::simulated_map_resolution);
    runner.RequireNonEmptyList(request, &PotentialAnalysisRequest::saved_key_tag);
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
        runner.AddFieldValidationError(&PotentialAnalysisRequest::selected_chain_ids,
            "--select-chain cannot contain an empty chain ID.");
    }
    if (request.job_count > 4)
    {
        request.job_count = 4;
        runner.AddFieldNormalizationWarning(&PotentialAnalysisRequest::job_count,
            "Joint initialization is limited to four workers.");
    }
}

bool ExecutePreparedRequest(
    const PotentialAnalysisRequest & request,
    PreparedPotentialAnalysisInputs inputs,
    CommandOutcome & outcome)
{
    JointAnalysisMetadata metadata{ std::move(inputs.metadata) };
    auto model_object{ std::move(inputs.model_object) };
    std::unique_ptr<MapObject> map_object;
    try
    {
        map_object = ReadMap(request.map_file_path);
        if (FileSha256(request.model_file_path)!=*metadata.model_sha256 ||
            FileSha256(request.map_file_path)!=*metadata.map_sha256)
            throw std::runtime_error("Model/map file changed while preparing joint input.");
    }
    catch (const std::exception & e)
    {
        Logger::Log(LogLevel::Error, "PotentialAnalysisCommand : " + std::string(e.what()));
        return false;
    }
    if (model_object == nullptr || map_object == nullptr)
    {
        Logger::Log(LogLevel::Error,
            "PotentialAnalysisCommand : model/map object missing after load.");
        return false;
    }
    if (request.simulation_flag)
    {
        model_object->ApplySimulationMetadata(request.simulated_map_resolution);
    }
    JointMapNormalization normalization{!request.simulation_flag,false,1};
    if (!request.simulation_flag)
    {
        const auto divisor=map_object->MapValueArrayNormalization();
        normalization.applied=divisor.has_value();
        normalization.divisor=divisor.value_or(1);
    }

    try
    {
        const auto [reference_height, reference_offset]{
            GetReferenceGaussianParameters(*map_object)
        };
        for (const auto & atom : model_object->GetAtomList())
        {
            atom->SetStandardQScore(std::numeric_limits<double>::quiet_NaN());
        }
        double selected_score_sum{};
        for (auto * atom : model_object->GetSelectedAtoms())
        {
            const auto score{ CalculateQScoreForAtom(
                *atom, *map_object, *model_object, reference_height, reference_offset) };
            atom->SetStandardQScore(score);
            selected_score_sum += score;
        }
        model_object->SetStandardAverageQScore(
            selected_score_sum / static_cast<double>(model_object->GetSelectedAtomCount()));
        model_object->SetReferenceHeight(reference_height);
        model_object->SetReferenceOffset(reference_offset);
    }
    catch (const std::exception & e)
    {
        Logger::Log(LogLevel::Error,
            "PotentialAnalysisCommand : reference Gaussian/Q-score calculation failed: "
                + std::string(e.what()));
        return false;
    }

    Logger::Log(LogLevel::Info, BuildAtomCountingSummary(*model_object));

    FitOptions options;
    options.joint_initialization_thread_size = request.job_count;
    try
    {
        RunPotentialFittingWorkflow(*map_object, *model_object, options);
    }
    catch (const std::exception & e)
    {
        Logger::Log(LogLevel::Error,
            "PotentialAnalysisCommand : potential fitting failed: " + std::string(e.what()));
        return false;
    }

    Logger::Log(LogLevel::Info, BuildAtomGroupingSummary(*model_object));
    {
        const auto & fit=*model_object->GetAnalysisView().GetJointResult();
        metadata.model_path=request.model_file_path.string(); metadata.map_path=request.map_file_path.string();
        metadata.grid_size=map_object->GetGridSize(); metadata.grid_spacing=map_object->GetGridSpacing();
        metadata.origin=map_object->GetOrigin(); metadata.simulation=request.simulation_flag;
        metadata.map_normalization=normalization;
        metadata.software=fit.metadata.software;
        metadata.solver=fit.metadata.solver;
        model_object->EditAnalysis().UpdateJointMetadata(std::move(metadata));
    }

    DataRepository repository{ request.database_path };
    repository.SaveModel(*model_object, request.saved_key_tag);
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
    if (!fit.initialization.valid)
    {
        outcome = CommandOutcome::JointInitializationFailed;
        Logger::Log(LogLevel::Warning,"Joint initialization failed; diagnostic result was saved (CLI exit 2).");
    }
    else if (!IsQualifiedJointAnalysisResult(fit))
    {
        outcome = CommandOutcome::JointNotConverged;
        Logger::Log(LogLevel::Warning,"Joint fitting did not converge; diagnostic result was saved (CLI exit 3).");
        const auto advice=detail::BuildLowPassAdvice(fit);
        if (!advice.empty()) Logger::Log(LogLevel::Warning, advice);
    }
    else if (HasUnavailableJointContributorReconstruction(fit))
    {
        outcome = CommandOutcome::JointDownstreamUnavailable;
        Logger::Log(LogLevel::Warning,
            "Joint fitting qualified but contributor reconstruction was unavailable; "
            "diagnostic result was saved (CLI exit 4).");
    }
    else
    {
        outcome = CommandOutcome::JointQualified;
        Logger::Log(LogLevel::Info,"Joint fitting qualified.");
    }
    model_object->EditAnalysis().ClearTransientFitStates();
    return true;
}

void ValidatePreparedRequest(
    CommandRunner<PotentialAnalysisRequest> & runner,
    const PotentialAnalysisRequest & request,
    PreparedPotentialAnalysisInputs & inputs)
{
    runner.RequirePrepareCondition(
        !request.simulation_flag || request.simulated_map_resolution > 0.0,
        "Expected a positive simulated-map resolution when '--simulation true' is selected.");
    if (request.simulation_flag && request.simulated_map_resolution <= 0.0)
    {
        return;
    }

    try
    {
        inputs.metadata.model_sha256 = FileSha256(request.model_file_path);
        inputs.metadata.map_sha256 = FileSha256(request.map_file_path);
        inputs.model_object = ReadModel(request.model_file_path);
    }
    catch (const std::exception & error)
    {
        runner.AddFieldValidationError(&PotentialAnalysisRequest::model_file_path,
            "Unable to load model for target validation: " + std::string(error.what()));
        return;
    }
    if (inputs.model_object == nullptr)
    {
        runner.AddFieldValidationError(&PotentialAnalysisRequest::model_file_path,
            "Unable to load model for target validation.");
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
        runner.AddFieldValidationError(&PotentialAnalysisRequest::selected_chain_ids,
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
        runner.AddFieldValidationError(&PotentialAnalysisRequest::selected_chain_ids,
            request.selected_chain_ids.empty()
                ? "The model contains no non-hydrogen target atoms."
                : "--select-chain selected no non-hydrogen target atoms.");
    }
}

} // namespace

namespace command_internal {

CommandResult ExecutePotentialAnalysisCommand(const PotentialAnalysisRequest & request)
{
    PreparedPotentialAnalysisInputs inputs;
    CommandOutcome outcome{CommandOutcome::Completed};
    auto result = CommandRunner<PotentialAnalysisRequest>{}.Run(
        request,
        NormalizeAndValidateRequest,
        [&inputs](auto & runner, const auto & prepared)
        {
            ValidatePreparedRequest(runner, prepared, inputs);
        },
        [&inputs,&outcome](const PotentialAnalysisRequest & prepared)
        {
            try { return ExecutePreparedRequest(prepared, std::move(inputs), outcome); }
            catch (const std::exception & error)
            {
                Logger::Log(LogLevel::Error,"PotentialAnalysisCommand : "+std::string(error.what()));
                return false;
            }
        });
    result.outcome = outcome;
    return result;
}

} // namespace command_internal

} // namespace rhbm_gem::core

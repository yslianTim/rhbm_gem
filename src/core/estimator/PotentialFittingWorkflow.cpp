#include "PotentialFittingWorkflow.hpp"
#include "core/estimator/InitialStage.hpp"
#include "core/estimator/GroupingStage.hpp"
#include "core/estimator/gaussian_fit/PreparedLocalGaussianFit.hpp"
#include "core/estimator/joint_component/ContributorReconstruction.hpp"
#include "core/estimator/joint_component/JointComponentEstimator.hpp"
#include "core/estimator/joint_component/JointCliProgressReporter.hpp"
#include "core/estimator/joint_component/PostFitPeeling.hpp"
#include "core/estimator/joint_component/PostJointQScore.hpp"
#include "core/estimator/joint_component/ResourceWork.hpp"
#include "core/estimator/joint_component/WidthCalibration.hpp"
#include "data/detail/PostJointLocalValidation.hpp"
#include "data/detail/ModelAnalysisData.hpp"
#include <boost/endian/conversion.hpp>
#include <boost/hash2/sha2.hpp>

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <rhbm_gem/data/object/ModelAnalysisEditor.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>
#include <rhbm_gem/utils/math/ArrayHelper.hpp>

#include <boost/uuid/random_generator.hpp>
#include <boost/uuid/uuid_io.hpp>
#include <Eigen/Cholesky>
#include <Eigen/QR>
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <new>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace rhbm_gem::core::detail {
namespace {
bool SameSource(const EstimateSource & a, const EstimateSource & b)
{
    return a.method == b.method && a.atom_id == b.atom_id && a.component_id == b.component_id &&
        a.run_id == b.run_id && a.role == b.role;
}
}

PostJointLocalResult FitPostJointLocalTarget(
    const JointPostprocessingContext & postprocessing, const ModelObject & model,
    int atom_id, const PostFitPeelingResult & peeling,
    const FitOptions & options, JointPostprocessingMetrics & metrics)
{
    const auto atom = model.FindAtomPtr(atom_id);
    const auto local = AtomLocalPotentialView::For(*atom);
    const auto & joint = local.GetJointStageEstimate();
    PostJointLocalResult result;
    result.source = joint.source;
    result.sample_count = peeling.samples.size();
    result.status = EvidenceStatus::Ineligible;
    if (joint.source.method != EstimateMethod::JointComponents || joint.source.role != FittingRole::OutputTarget)
    { result.reason = "not-a-joint-target"; return result; }
    if (!joint.point) { result.reason = "missing-joint-endpoint"; return result; }
    result.fixed_charge = {joint.point->GetOffset(), joint.point->GetWidth()};
    if (joint.convergence != JointCheckStatus::Passed)
    { result.reason = "joint-endpoint-not-qualified"; return result; }
    if (!SameSource(joint.source, peeling.source))
        throw std::invalid_argument("Post-Joint local fitting source mismatch.");

    auto phase_start = std::chrono::steady_clock::now();
    const auto prepared_samples = postprocessing.BuildPostJointLocalSamples(atom_id, peeling);
    metrics.charge_correction_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - phase_start).count();
    result.fixed_charge = prepared_samples.fixed_charge;
    for (const auto & sample : prepared_samples.samples)
        if (!sample.reason.empty())
            result.sample_failures.push_back({sample.original_row_index, sample.distance, sample.reason, sample.global_grid_index});
    auto gaussian_samples = prepared_samples.BuildGaussianSamples();
    result.corrected_sample_count=gaussian_samples.size();
    result.positive_sample_count=static_cast<std::size_t>(std::count_if(gaussian_samples.begin(),gaussian_samples.end(),
        [](const auto & sample){return sample.response>0.0;}));
    std::vector<double> responses;
    responses.reserve(gaussian_samples.size());
    for (const auto & sample : gaussian_samples) responses.push_back(sample.response);

    const GaussianModel3D no_charge{0.0, 1.0, 0.0};
    const PreparedLocalGaussianDesign design{gaussian_samples, 0.0, PostJointLocalFittingRadius};
    const auto dataset = design.BuildSelectedDataset(responses, no_charge);
    result.effective_sample_count = static_cast<std::size_t>(dataset.y.size());
    if (dataset.y.size() <= 2)
    { result.status = EvidenceStatus::Unavailable; result.reason = "insufficient-positive-responses"; return result; }
    Eigen::ColPivHouseholderQR<RHBMDesignMatrix> design_qr(dataset.X);
    if (dataset.X.cols() != 2 || design_qr.rank() != 2)
    { result.status = EvidenceStatus::Unavailable; result.reason = "rank-deficient-local-design"; return result; }

    phase_start = std::chrono::steady_clock::now();
    const double alpha = TrainLocalGaussianAlpha(dataset,options.thread_size);
    metrics.local_alpha_training_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - phase_start).count();
    if (!std::isfinite(alpha) || alpha < 0.0)
    { result.status = EvidenceStatus::Unavailable; result.reason = "local-alpha-training-failed"; return result; }
    phase_start = std::chrono::steady_clock::now();
    result.fit = EstimateLocalGaussianDataset(dataset,alpha,options.thread_size,0.0);
    metrics.local_mdpde_fitting_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - phase_start).count();
    result.fit.alpha_r = alpha;
    if (!result.fit.fit_result)
    { result.status = EvidenceStatus::Unavailable; result.reason = "local-mdpde-result-unavailable"; return result; }
    auto & fit = *result.fit.fit_result;
    result.fit.diagnostics = LocalFitDiagnostics{fit.status, fit.sigma_square, fit.diagnostics,
        fit.refinement, fit.failed_only_recovery};
    const auto reject = [&result](std::string reason) {
        result.status = EvidenceStatus::Unavailable;
        result.reason = std::move(reason);
        result.information.reset();
        result.fit.fit_result.reset();
        return result;
    };
    const auto & ols = result.fit.ols.GetModel();
    const auto & mdpde = result.fit.mdpde.GetModel();
    if (fit.Qualification() == RHBMSolveQualification::Unqualified ||
        fit.status != RHBMEstimationStatus::SUCCESS)
        return reject("local-mdpde-unqualified");
    if (!fit.beta_ols.allFinite() || !fit.beta_mdpde.allFinite() ||
        !std::isfinite(ols.GetAmplitude()) || ols.GetAmplitude() <= 0.0 ||
        !std::isfinite(ols.GetWidth()) || ols.GetWidth() <= 0.0 ||
        !std::isfinite(mdpde.GetAmplitude()) || mdpde.GetAmplitude() <= 0.0 ||
        !std::isfinite(mdpde.GetWidth()) || mdpde.GetWidth() <= 0.0)
        return reject("invalid-local-parameters");
    if (!std::isfinite(fit.sigma_square) || fit.sigma_square <= 0.0 ||
        fit.sigma_square == std::numeric_limits<double>::max() ||
        fit.data_weight.diagonal().size() != dataset.y.size() ||
        fit.data_covariance.diagonal().size() != dataset.y.size() ||
        !fit.data_weight.diagonal().allFinite() || !fit.data_covariance.diagonal().allFinite() ||
        (fit.data_weight.diagonal().array() <= 0.0).any() ||
        (fit.data_covariance.diagonal().array() <= 0.0).any())
        return reject("invalid-local-working-covariance");

    const Eigen::VectorXd inverse_variance = fit.data_covariance.diagonal().cwiseInverse();
    RHBMInformation information;
    information.precision = dataset.X.transpose() * inverse_variance.asDiagonal() * dataset.X;
    information.moment = dataset.X.transpose() * (inverse_variance.array() * dataset.y.array()).matrix();
    const Eigen::Matrix2d precision = information.precision;
    Eigen::LLT<Eigen::Matrix2d> precision_factor(precision);
    if (!information.precision.allFinite() || !information.moment.allFinite() ||
        precision_factor.info() != Eigen::Success)
        return reject("invalid-local-measurement-information");

    result.information = std::move(information);
    result.status = EvidenceStatus::Available;
    result.reason.clear();
    result.fit.fit_result.reset();
    const auto assessment = data_internal::AssessPostJointLocalResult(
        result, atom_id, joint, &peeling);
    if (!assessment.valid) return reject(assessment.reason);
    return result;
}

namespace {
void LogJointInfo(const std::string & message)
{
    Logger::FinishProgressLine();
    Logger::Log(LogLevel::Info, message);
}

void LogJointDebug(const std::string & message)
{
    Logger::FinishProgressLine();
    Logger::Log(LogLevel::Debug, message);
}

void LogJointWarning(const std::string & message)
{
    Logger::FinishProgressLine();
    Logger::Log(LogLevel::Warning, message);
}

}

#ifdef RHBM_GEM_TEST_INSTRUMENTATION
JointPostprocessingSnapshotHook & JointPostprocessingSnapshotHookForTesting()
{
    static thread_local JointPostprocessingSnapshotHook hook{};
    return hook;
}
#endif

namespace {
JointAnalysisResult SolveJointStage(
    const MapObject & map, const JointProblem & problem, const JointInitialization & initialization, const FitOptions & options,
    double construction_seconds, double initialization_seconds)
{
    std::optional<JointCliProgressReporter> reporter;
    joint_component::JointProgressObserver observer;
    if (!options.quiet_mode)
    {
        reporter.emplace();
        observer = reporter->Observer();
    }
    auto fit = FitJointComponentsInitializedWithProgress(problem, initialization, observer,
        joint_component::AssessWidthGridSpacing(map));
    fit.costs.construction_seconds = construction_seconds;
    fit.costs.initialization_seconds = initialization_seconds;
    auto snapshot = CaptureJointAnalysisResult(std::move(fit));
#ifdef RHBM_GEM_TEST_INSTRUMENTATION
    if (const auto hook = JointPostprocessingSnapshotHookForTesting()) hook(snapshot);
#endif
    return snapshot;
}
} // namespace

std::string JointSupportSha256(const JointProblem & problem)
{
    boost::hash2::sha2_256 hash;
    const auto append = [&](std::uint64_t value) {
        const auto bytes = boost::endian::native_to_little(value);
        hash.update(&bytes, sizeof(bytes));
    };
    for (const auto * domain : {&problem.OriginalInput(), &problem.Input()})
    {
        append(domain->support.size());
        for (const auto & support : domain->support)
        {
            append(support.size());
            for (const auto & entry : support)
            {
                append(entry.row);
                append(std::bit_cast<std::uint64_t>(entry.squared_distance));
            }
        }
    }
    return boost::hash2::to_string(hash.result());
}

namespace {
void PublishJointStage(MapObject & map, ModelObject & model, const JointProblem & problem,
    JointAnalysisResult snapshot)
{
    snapshot.metadata.grid_size=map.GetGridSize();
    snapshot.metadata.grid_spacing=map.GetGridSpacing();
    snapshot.metadata.origin=map.GetOrigin();
    snapshot.metadata.support_sha256=JointSupportSha256(problem);
    snapshot.original_observations=problem.OriginalInput().observations;
    const auto run_id=boost::uuids::to_string(boost::uuids::random_generator()());
    snapshot.joint_run_id=run_id;
    auto editor=model.EditAnalysis();
    if (IsQualifiedJointAnalysisResult(snapshot))
        editor.ApplyJointResult(std::move(snapshot),run_id);
    else
    {
        LogJointWarning("[Joint] Qualification failed; preserving diagnostics and skipping downstream processing.");
        editor.SetJointResult(std::move(snapshot));
    }
    editor.BindJointMapObservations(map);
}
} // namespace

JointProblem RunJointWorkflow(MapObject & map, ModelObject & model, const FitOptions & options)
{
    const auto construction_start = std::chrono::steady_clock::now();
    const auto problem = BuildJointProblem(map, model);
    const auto construction_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - construction_start).count();
    if (!options.quiet_mode)
    {
        const auto & domain=*problem.OriginalInput().selection_domain;
        const auto & counts=*domain.buffer_expansion;
        std::ostringstream message;
        message << "[Joint] Problem ready | output_targets=" << domain.output_indices.size()
            << " | buffer_targets=" << domain.buffer_indices.size()
            << " | fitting_targets=" << domain.FittingCount()
            << " | external_halos=" << counts.external_halos
            << " | original_rows=" << counts.original_rows
            << " | fitting_rows=" << counts.fit_rows
            << " | recovered_rows=" << counts.recovered_rows;
        LogJointInfo(message.str());
        std::ostringstream detail;
        detail << "[Joint] Problem build elapsed=" << construction_seconds << 's'
            << " | contributors=" << problem.OriginalInput().atom_ids.size();
        LogJointDebug(detail.str());
    }
    const auto initial_stage_start = std::chrono::steady_clock::now();
    const auto initial_stage_result = [&] {
        const auto workset = BuildInitialStageWorkset(model, problem);
        model.EditAnalysis().InitializeJointFromSelection();
        return RunInitialStage(map, model, workset, options);
    }();
    const auto initialization_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - initial_stage_start).count();
    auto snapshot = SolveJointStage(
        map, problem, initial_stage_result, options, construction_seconds, initialization_seconds);
    PublishJointStage(map, model, problem, std::move(snapshot));
    return problem;
}

namespace {
bool RunJointStagePostprocessing(
    MapObject & map, ModelObject & model, const JointProblem & problem,
    const FitOptions & options, JointPostprocessingMetrics & postprocessing_metrics)
{
    postprocessing_metrics.rss_before_postprocessing_bytes = joint_component::CurrentRssBytes();
    auto & snapshot=ModelAnalysisData::Of(model).joint_result.value();
    if (!IsQualifiedJointAnalysisResult(snapshot) || snapshot.contributor_reconstruction)
        throw std::invalid_argument("RHBM requires a qualified Joint-only result.");
    auto reconstruction=BuildContributorReconstruction(model,problem,snapshot,snapshot.joint_run_id);
    const auto & audit=reconstruction.audit;
    snapshot.contributor_reconstruction=reconstruction.TakeSnapshot();
    if (audit.unavailable)
    {
        snapshot.evidence.push_back({std::string(JointContributorReconstructionEvidenceName),
            JointCheckStatus::Unavailable,JointEvidenceScope::AssembledGlobal,{}, {},
            std::string(NoQualifiedReconstructionDonors)});
        LogJointWarning("[Joint] Contributor reconstruction unavailable: no qualified donors.");
    }
    if (!options.quiet_mode)
    {
        std::ostringstream message;
        message << "[Joint] Contributor reconstruction | direct=" << audit.direct_contributor_count
            << " | donors=" << audit.qualified_donor_count
            << " | external_halos=" << audit.reconstructed_halos << " | unavailable=" << audit.unavailable
            << " | lower_bound=" << audit.lower_bound << " | upper_bound=" << audit.upper_bound
            << " | conditioning_rejected=" << audit.conditioning_rejected
            << " | overlapping_rejections=" << audit.overlapping_rejections
            << " | assessment=" << audit.assessment_seconds << "s"
            << " | collection=" << audit.collection_seconds << "s | index=" << audit.index_seconds
            << "s | query=" << audit.query_seconds << 's';
        LogJointInfo(message.str());
    }
    const auto & joint_snapshot = *model.GetAnalysisView().GetJointResult();
    reconstruction.published_snapshot=&joint_snapshot;
    bool qscore_published{};
    try
    {
        JointPostprocessingMetrics qscore_metrics;
        auto results=BuildPostJointQScores(
            map,model,problem,joint_snapshot,&reconstruction,qscore_metrics);
        model.EditAnalysis().ApplyPostJointQScoresBatch(std::move(results));
        postprocessing_metrics.qscore_targets=qscore_metrics.qscore_targets;
        postprocessing_metrics.qscore_available=qscore_metrics.qscore_available;
        postprocessing_metrics.qscore_unavailable=qscore_metrics.qscore_unavailable;
        postprocessing_metrics.qscore_samples=qscore_metrics.qscore_samples;
        postprocessing_metrics.qscore_contributions=qscore_metrics.qscore_contributions;
        postprocessing_metrics.qscore_halos=qscore_metrics.qscore_halos;
        postprocessing_metrics.qscore_extra_halos=qscore_metrics.qscore_extra_halos;
        postprocessing_metrics.qscore_unavailable_halos=qscore_metrics.qscore_unavailable_halos;
        postprocessing_metrics.estimated_qscore_peak_bytes=qscore_metrics.estimated_qscore_peak_bytes;
        postprocessing_metrics.qscore_seconds=qscore_metrics.qscore_seconds;
        qscore_published=true;
    }
    catch (const std::bad_alloc &)
    {
        throw;
    }
    catch (const std::exception & error)
    {
        model.EditAnalysis().ClearPostJointQScores();
        LogJointWarning("[QScore] Joint-peeled comparison skipped: "+std::string(error.what()));
    }
    if (qscore_published && !options.quiet_mode)
    {
        std::ostringstream message;
        message << "[QScore] Joint-peeled comparisons | targets=" << postprocessing_metrics.qscore_targets
            << " | available=" << postprocessing_metrics.qscore_available
            << " | unavailable=" << postprocessing_metrics.qscore_unavailable
            << " | samples=" << postprocessing_metrics.qscore_samples
            << " | contributions=" << postprocessing_metrics.qscore_contributions
            << " | halos=" << postprocessing_metrics.qscore_halos
            << " | extra_halos=" << postprocessing_metrics.qscore_extra_halos
            << " | unavailable_halos=" << postprocessing_metrics.qscore_unavailable_halos
            << " | elapsed=" << postprocessing_metrics.qscore_seconds << "s"
            << " | estimated_payload_bytes=" << postprocessing_metrics.estimated_qscore_peak_bytes;
        LogJointInfo(message.str());
    }
    if (audit.unavailable) return false;
    auto phase_start = std::chrono::steady_clock::now();
    auto contributor_universe=BuildJointPeelingContributorUniverse(model,problem,joint_snapshot);
    const JointPostprocessingContext postprocessing(map, model, problem, joint_snapshot,
        &postprocessing_metrics,&reconstruction,
        std::move(contributor_universe));
    postprocessing_metrics.context_construction_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - phase_start).count();
    postprocessing_metrics.rss_after_context_bytes = joint_component::CurrentRssBytes();
    phase_start = std::chrono::steady_clock::now();
    auto peeling_updates = postprocessing.BuildPostFitPeelingBatch(
        std::span<const std::size_t>(joint_snapshot.selection_domain->output_indices));
    model.EditAnalysis().ApplyPostFitPeelingsBatch(std::move(peeling_updates));
    if (postprocessing_metrics.missing_contributor_samples)
    {
        std::ostringstream warning;
        warning << "[Joint] Peeling data integrity issue | missing_contributors="
            << postprocessing_metrics.missing_contributor_samples;
        LogJointWarning(warning.str());
    }
    std::vector<const AtomObject *> joint_targets;
    for (const auto * atom : model.GetSelectedAtoms())
    {
        const auto local = AtomLocalPotentialView::For(*atom);
        const auto & estimate = local.GetJointStageEstimate();
        if (estimate.source.method != EstimateMethod::JointComponents || estimate.source.role != FittingRole::OutputTarget)
            continue;
        joint_targets.push_back(atom);
    }
    postprocessing_metrics.peeling_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - phase_start).count();
    postprocessing_metrics.rss_after_peeling_bytes = joint_component::CurrentRssBytes();
    std::vector<std::pair<int, PostJointLocalResult>> local_updates;
    for (const auto * atom : joint_targets)
    {
        const auto local = AtomLocalPotentialView::For(*atom);
        const auto & estimate = local.GetJointStageEstimate();
        if (estimate.source.method != EstimateMethod::JointComponents || estimate.source.role != FittingRole::OutputTarget ||
            estimate.source.component_id.empty()) continue;
        const auto & peeling = local.GetPostFitPeeling();
        PostJointLocalResult result;
        if (peeling) result = FitPostJointLocalTarget(
            postprocessing, model, atom->GetSerialID(), *peeling, options, postprocessing_metrics);
        else
        {
            result.source = estimate.source;
            result.status = EvidenceStatus::Unavailable;
            result.reason = "peeling-unavailable";
            result.sample_count = 0;
            if (estimate.point)
                result.fixed_charge = {estimate.point->GetOffset(), estimate.point->GetWidth()};
        }
        local_updates.emplace_back(atom->GetSerialID(), std::move(result));
    }
    model.EditAnalysis().ApplyPostJointLocalResultsBatch(std::move(local_updates));
    postprocessing_metrics.estimated_peak_postprocessing_payload_bytes +=
        joint_targets.capacity() * sizeof(const AtomObject *);
    postprocessing_metrics.rss_after_local_bytes = joint_component::CurrentRssBytes();
    if (!options.quiet_mode) LogJointInfo(BuildJointTargetSpotSummary(model));
    return true;
}
} // namespace

void RunRhbmWorkflow(
    MapObject & map, ModelObject & model, const JointProblem & problem,
    const FitOptions & options, JointPostprocessingMetrics & postprocessing_metrics)
{
    postprocessing_metrics = {};
    const auto postprocessing_start = std::chrono::steady_clock::now();
    const auto record_postprocessing_time = [&] {
        postprocessing_metrics.total_postprocessing_seconds = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - postprocessing_start).count();
    };
    if (!RunJointStagePostprocessing(
        map, model, problem, options, postprocessing_metrics))
    {
        record_postprocessing_time();
        return;
    }
    if (!options.quiet_mode) LogJointInfo("[GroupingStage] Fitting groups from Post-Joint Local results.");
    model.EditAnalysis().RebuildAtomGroupsFromSelection();
    model.EditAnalysis().InitializeGroupAlpha(0.0);
    RunGroupingStage(model, options, &postprocessing_metrics);
    postprocessing_metrics.rss_after_group_bytes = joint_component::CurrentRssBytes();
    record_postprocessing_time();
    if (!options.quiet_mode)
    {
        LogJointDebug("[Joint] Original-grid Peeling workspace="+
            std::to_string(postprocessing_metrics.estimated_peeling_workspace_bytes)+" bytes | elapsed="+std::to_string(postprocessing_metrics.peeling_seconds)+"s");
        LogJointDebug("[Joint] Postprocessing elapsed="+std::to_string(postprocessing_metrics.total_postprocessing_seconds)+"s");
        LogJointInfo("[Joint] Completed.");
    }
}

#ifdef RHBM_GEM_TEST_INSTRUMENTATION
void RunPotentialFittingWorkflowForSelection(
    MapObject & map, ModelObject & model, const FitOptions & options, JointPostprocessingMetrics * metrics)
{
    const auto problem=RunJointWorkflow(map,model,options);
    JointPostprocessingMetrics local;
    if (IsQualifiedJointAnalysisResult(*model.GetAnalysisView().GetJointResult()))
        RunRhbmWorkflow(map,model,problem,options,metrics ? *metrics : local);
}

void CompletePotentialFittingWorkflow(
    MapObject & map, ModelObject & model, const JointProblem & problem, JointAnalysisResult snapshot,
    const FitOptions & options, JointPostprocessingMetrics & metrics)
{
    PublishJointStage(map,model,problem,std::move(snapshot));
    if (IsQualifiedJointAnalysisResult(*model.GetAnalysisView().GetJointResult()))
        RunRhbmWorkflow(map,model,problem,options,metrics);
}
#endif

} // namespace rhbm_gem::core::detail

namespace rhbm_gem::core {
namespace {
constexpr std::array<Spot, 5> kLocalMDPDESummarySpotList{
    Spot::C, Spot::CA, Spot::CB, Spot::N, Spot::O
};

struct GaussianModelParameterSamples
{
    std::vector<double> amplitude_list, width_list, offset_list;
    std::size_t unavailable{}, not_converged{};
};
} // namespace

std::string BuildJointTargetSpotSummary(const ModelObject & model_object)
{
    constexpr int kSpotColumnWidth = 4;
    constexpr int kValidColumnWidth = 5;
    constexpr int kNotConvergedColumnWidth = 13;
    constexpr int kUnavailableColumnWidth = 11;
    constexpr int kMeanColumnWidth = 6;
    constexpr int kStandardDeviationColumnWidth = 4;
    constexpr int kParameterColumnWidth = kMeanColumnWidth + 3 + kStandardDeviationColumnWidth;
    std::map<Spot, GaussianModelParameterSamples> spots;
    for (const auto * atom : model_object.GetSelectedAtoms())
    {
        if (atom->GetSpecialAtomFlag()) continue;
        const auto spot = atom->GetSpot();
        if (std::find(kLocalMDPDESummarySpotList.begin(), kLocalMDPDESummarySpotList.end(), spot) ==
            kLocalMDPDESummarySpotList.end()) continue;
        const auto view = AtomLocalPotentialView::For(*atom);
        const auto * estimate = view.IsAvailable() ? &view.GetJointStageEstimate() : nullptr;
        const bool joint = estimate && estimate->source.method == EstimateMethod::JointComponents;
        if (joint && estimate->source.role != FittingRole::OutputTarget) continue;
        auto & samples = spots[spot];
        if (!joint) { ++samples.unavailable; continue; }
        if (estimate->convergence != JointCheckStatus::Passed || !estimate->point)
        {
            if (estimate->convergence == JointCheckStatus::Failed) ++samples.not_converged;
            else ++samples.unavailable;
            continue;
        }
        const auto & point = *estimate->point;
        samples.amplitude_list.push_back(point.GetAmplitude());
        samples.width_list.push_back(point.GetWidth());
        samples.offset_list.push_back(point.GetOffset());
    }
    std::ostringstream summary;
    summary << "Joint Target estimate summary by Spot:\nEstimator: joint-components"
        "\nPopulation: selected targets excluding special atoms; A/tau/C: Joint Target estimates; "
        "C(J): Joint charge coefficient; s.d.: between-atom dispersion"
        << "\n| " << std::left << std::setw(kSpotColumnWidth) << "Spot"
        << " | " << std::setw(kValidColumnWidth) << "valid"
        << " | " << std::setw(kNotConvergedColumnWidth) << "not-converged"
        << " | " << std::setw(kUnavailableColumnWidth) << "unavailable"
        << " | " << std::setw(kParameterColumnWidth) << "A mean / s.d."
        << " | " << std::setw(kParameterColumnWidth) << "tau mean / s.d."
        << " | " << std::setw(kParameterColumnWidth) << "C(J) mean / s.d."
        << " |";
    for (const auto & [spot, samples] : spots)
    {
        summary << "\n| " << std::left << std::setw(kSpotColumnWidth) << ChemicalDataHelper::GetLabel(spot)
            << " | " << std::right << std::setw(kValidColumnWidth) << samples.amplitude_list.size()
            << " | " << std::setw(kNotConvergedColumnWidth) << samples.not_converged
            << " | " << std::setw(kUnavailableColumnWidth) << samples.unavailable;
        for (const auto * values : {&samples.amplitude_list, &samples.width_list, &samples.offset_list})
        {
            if (values->empty())
            {
                summary << " | " << std::left << std::setw(kParameterColumnWidth) << "unavailable";
                continue;
            }
            const auto mean = array_helper::ComputeMean(values->data(), values->size());
            summary << " | " << std::right << std::fixed << std::setprecision(2)
                << std::setw(kMeanColumnWidth) << mean << " / "
                << std::setw(kStandardDeviationColumnWidth)
                << array_helper::ComputeStandardDeviation(values->data(), values->size(), mean);
        }
        summary << " |";
    }
    if (spots.empty()) summary << "\nNo matching selected targets available.";
    return summary.str();
}

#ifdef RHBM_GEM_TEST_INSTRUMENTATION
void RunPotentialFittingWorkflow(MapObject & map, ModelObject & model, const FitOptions & options)
{
    model.ApplyElementSelection(Element::HYDROGEN, true);
    if (model.GetSelectedAtoms().empty())
        throw std::invalid_argument("Potential fitting requires at least one selected non-hydrogen target.");

    detail::RunPotentialFittingWorkflowForSelection(map, model, options);
}
#endif

} // namespace rhbm_gem::core

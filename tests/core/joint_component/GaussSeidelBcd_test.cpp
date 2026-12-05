#include <gtest/gtest.h>
#include "support/JointBcdDiagnostic.hpp"
#include "support/JointBlockCoordinate.hpp"
#include "support/JointComponentChecks.hpp"
#include "core/estimator/joint_component/Problem.hpp"
#include "core/estimator/joint_component/ResourceWork.hpp"
#include "core/estimator/joint_component/StructuralPartition.hpp"
#include "core/estimator/joint_component/TargetEvidence.hpp"
#include "core/estimator/joint_component/JointComponentEstimator.hpp"
#include <rhbm_gem/utils/domain/Logger.hpp>
#include <algorithm>
#include <array>
#include <bit>
#include "support/JointSyntheticWorkload.hpp"
#include <cstdint>
#include <cmath>
#include <limits>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace {
namespace n=rhbm_gem::core::joint_component;
namespace b=joint_component_test::joint_block;
using rhbm_gem::core::JointProblem;
void CheckSingleBlock(const std::string & topology,int atoms)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload(topology,atoms));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector eta=n::Vector::Constant(atoms,std::log(.55));
    n::BcdSearchPolicy policy; policy.maximum_sweeps=30;
    policy.convergence_criteria=n::PracticalJointConvergenceCriteria;
    policy.width_bounds.upper=std::log(2.2);
    std::vector<n::BcdSweepRecord> sweeps;
    const auto result=joint_component_test::SearchBcdFixture(problem,eta,policy,&sweeps);
    ASSERT_TRUE(result.search_converged)<<result.reason;
    ASSERT_TRUE(result.certification)<<result.reason;
    ASSERT_TRUE(result.certification->verified())<<result.certification->trust.reason;
    EXPECT_GE(sweeps.size(),2u);
    EXPECT_GT(result.first_order_stationarity_sweep,0u);
    EXPECT_GE(result.confirmed_stationarity_sweep,result.first_order_stationarity_sweep);
    EXPECT_EQ(result.sweep_count,sweeps.size());
    EXPECT_EQ(result.certification_sweep,result.confirmed_stationarity_sweep);
    EXPECT_EQ(result.certification_sweep,sweeps.size());
    EXPECT_LE(sweeps.back().global_ac_kkt,policy.convergence_criteria.global_ac_kkt);
    EXPECT_LE(sweeps.back().global_eta_gradient_inf_norm,policy.convergence_criteria.global_eta_gradient);
    EXPECT_LE(sweeps.back().cache_replay_error,2e-12);
    EXPECT_TRUE(result.certification->assessment.primary.valid);
    EXPECT_TRUE(result.certification->assessment.independent_replay.passed);
    EXPECT_TRUE(result.certification->qualified());
    EXPECT_TRUE(result.accepted_state_integrity);
    const auto bounded=joint_component_test::matched::joint_component::FitBoundedJointComponentsForTesting(
        problem,std::vector<double>(static_cast<std::size_t>(atoms),.55),2.2);
    ASSERT_EQ(bounded.components.size(),1u);
    ASSERT_TRUE(bounded.components.front().candidate_diagnostic);
    EXPECT_EQ(bounded.components.front().candidate_diagnostic->convergence_criteria_id,"practical-v2");
    EXPECT_EQ(bounded.RuntimeConvergence(),rhbm_gem::JointCheckStatus::Passed);
    EXPECT_TRUE(bounded.search_completed);
    const auto & component=bounded.components.front();
    ASSERT_TRUE(component.state);
    ASSERT_TRUE(bounded.assembled_state && bounded.prediction && bounded.objective);
    EXPECT_EQ(component.search_sweeps,result.sweep_count);
    EXPECT_EQ(component.first_order_stationarity_sweep,result.first_order_stationarity_sweep);
    EXPECT_EQ(component.confirmed_stationarity_sweep,result.confirmed_stationarity_sweep);
    EXPECT_EQ(component.endpoint_certification_sweep,result.certification_sweep);
    EXPECT_EQ(component.stop_reason,"block-stationary");
    const auto & endpoint=result.certification->assessment.primary;
    const double objective=endpoint.certificate.objective/(data.context.scale*data.context.scale);
    EXPECT_LE(std::abs(*bounded.objective-objective),1e-12);
    ASSERT_EQ(bounded.prediction->size(),static_cast<std::size_t>(result.state.prediction.size()));
    for(std::size_t row=0;row<bounded.prediction->size();++row)
    {
        const double prediction=(*bounded.prediction)[row];
        EXPECT_LE(std::abs(prediction-result.state.prediction.data()[row]),2e-12+2e-13*std::abs(prediction));
    }
    ASSERT_EQ(component.state->ac.size(),static_cast<std::size_t>(endpoint.beta.size()));
    for(std::size_t k=0;k<component.state->ac.size();++k)
        EXPECT_LE(std::abs(component.state->ac[k]-endpoint.beta.data()[k]),
            1e-10*(1+std::abs(endpoint.beta.data()[k])));
    ASSERT_EQ(component.state->log_tau.size(),static_cast<std::size_t>(endpoint.eta.size()));
    for(std::size_t k=0;k<component.state->log_tau.size();++k)
        EXPECT_LE(std::abs(component.state->log_tau[k]-endpoint.eta.data()[k]),1e-10);
    auto stopped_search=bounded; stopped_search.search_completed=false;
    EXPECT_EQ(stopped_search.RuntimeConvergence(),rhbm_gem::JointCheckStatus::Passed);
    for(const auto & sweep:sweeps)
        EXPECT_LE(sweep.objective_after,sweep.objective_before+n::BlockObjectiveReplayEnclosure(sweep.objective_before));
    EXPECT_EQ(data.partition.components.size(),1u);
}

JointProblem PureExclusionChain(std::size_t atoms)
{
    auto input=joint_component_test::SyntheticJointWorkload("chain",static_cast<int>(atoms));
    input.selection_domain.emplace();
    input.selection_domain->contributor_policy=std::string(rhbm_gem::BufferExpansionContributorPolicy);
    input.selection_domain->output_indices.resize(atoms);
    std::iota(input.selection_domain->output_indices.begin(),input.selection_domain->output_indices.end(),0);
    input.selection_domain->buffer_expansion=rhbm_gem::JointBufferExpansionProvenance{
        input.observations.size(),input.observations.size(),0,0,0,0};
    return JointProblem(std::move(input));
}

bool BitwiseEqual(double left,double right)
{return std::bit_cast<std::uint64_t>(left)==std::bit_cast<std::uint64_t>(right);}
bool BitwiseEqual(const n::Vector & left,const n::Vector & right)
{
    if(left.size()!=right.size()) return false;
    for(Eigen::Index i=0;i<left.size();++i)
        if(!BitwiseEqual(left(i),right(i))) return false;
    return true;
}
bool BitwiseEqual(const n::BlockCoordinateState & left,const n::BlockCoordinateState & right)
{
    return BitwiseEqual(left.eta,right.eta) && BitwiseEqual(left.beta,right.beta) &&
        BitwiseEqual(left.prediction,right.prediction) && BitwiseEqual(left.residual,right.residual) &&
        BitwiseEqual(left.objective,right.objective);
}
bool ObjectiveDecision(double before,double after,double local_before,double local_after,bool unchanged)
{
    const double delta=after-before;
    const double enclosure=n::BlockObjectiveReplayEnclosure(std::max(std::abs(before),std::abs(after)));
    const double consistency=std::abs(delta+local_before-local_after);
    return n::WithinBlockObjectiveReplay(consistency,std::max(std::abs(before),std::abs(after))) &&
        (delta<=0 || (local_after<=local_before && delta<=enclosure)) && !unchanged;
}
struct IncrementalObjectiveAudit
{
    std::size_t candidates{},decision_disagreements{};
};
void AuditIncrementalCandidate(const rhbm_gem::core::JointProblemInput & input,
    const rhbm_gem::JointParameterLayout & layout,n::VectorRef observations,double scale,
    const n::BcdCandidateEvent & event,IncrementalObjectiveAudit & audit)
{
    ASSERT_TRUE(std::isfinite(event.candidate_objective));
    ++audit.candidates;
    const auto old_replay=b::Replay(input,layout,observations,event.accepted_before.eta,
        event.accepted_before.beta,scale);
    const auto candidate_replay=b::Replay(input,layout,observations,event.candidate_eta,event.candidate_beta,scale);
    EXPECT_EQ(event.affected_prediction.size(),static_cast<Eigen::Index>(event.affected_rows.size()));
    EXPECT_EQ(event.affected_residual.size(),static_cast<Eigen::Index>(event.affected_rows.size()));
    for(std::size_t k=0;k<event.affected_rows.size();++k)
    {
        const auto row=static_cast<Eigen::Index>(event.affected_rows[k]);
        EXPECT_DOUBLE_EQ(event.affected_prediction(static_cast<Eigen::Index>(k)),candidate_replay.prediction(row));
        EXPECT_DOUBLE_EQ(event.affected_residual(static_cast<Eigen::Index>(k)),candidate_replay.residual(row));
    }
    for(const auto row_value:layout.informative_rows)
    {
        if(std::find(event.affected_rows.begin(),event.affected_rows.end(),
            static_cast<Eigen::Index>(row_value))!=event.affected_rows.end()) continue;
        const auto row=static_cast<Eigen::Index>(row_value);
        EXPECT_DOUBLE_EQ(event.accepted_before.prediction(row),candidate_replay.prediction(row));
        EXPECT_DOUBLE_EQ(event.accepted_before.residual(row),candidate_replay.residual(row));
    }
    const bool unchanged=(event.candidate_eta.array()==event.accepted_before.eta.array()).all() &&
        (event.candidate_beta.array()==event.accepted_before.beta.array()).all();
    const double old_reference=old_replay.objective;
    const double candidate_reference=candidate_replay.objective;
    EXPECT_LE(std::abs(event.candidate_objective-candidate_reference),
        n::BlockObjectiveReplayEnclosure(candidate_reference));
    EXPECT_EQ(event.accepted,ObjectiveDecision(event.accepted_before.objective,candidate_reference,
        event.local_objective_before,event.local_objective_after,unchanged));
    const bool estimated_decision=ObjectiveDecision(event.accepted_before.objective,event.candidate_objective,
        event.local_objective_before,event.local_objective_after,unchanged);
    const bool reference_decision=ObjectiveDecision(old_reference,candidate_reference,
        event.local_objective_before,event.local_objective_after,unchanged);
    audit.decision_disagreements+=estimated_decision!=reference_decision || event.accepted!=reference_decision;
}

TEST(JointBcdSearchTest, ProfileEndpointMatchesFixedStateEvaluation)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector eta=n::Vector::Constant(3,std::log(.55));
    const auto profile=n::EvaluateProfile(data.domain,data.y,eta,&data.context);
    ASSERT_TRUE(profile.valid)<<profile.reason;
    const auto state=n::EvaluateState(data.domain,data.y,profile.eta,profile.beta,data.context);
    ASSERT_TRUE(state.valid)<<state.reason;

    EXPECT_TRUE(BitwiseEqual(profile.eta,state.eta));
    EXPECT_TRUE(BitwiseEqual(profile.beta,state.beta));
    EXPECT_TRUE(BitwiseEqual(profile.gradient,state.gradient));
    EXPECT_TRUE(BitwiseEqual(profile.certificate.objective,state.certificate.objective));
    EXPECT_TRUE(BitwiseEqual(profile.certificate.projected_kkt,state.certificate.projected_kkt));
    EXPECT_EQ(profile.certificate.evaluated,state.certificate.evaluated);
    EXPECT_EQ(profile.certificate.available,state.certificate.available);
    EXPECT_EQ(profile.certificate.feasible,state.certificate.feasible);
    EXPECT_EQ(profile.certificate.kkt_passed,state.certificate.kkt_passed);
    EXPECT_EQ(profile.certificate.width_bound_applied,state.certificate.width_bound_applied);
    EXPECT_EQ(profile.certificate.width_bound_feasible,state.certificate.width_bound_feasible);
    EXPECT_TRUE(BitwiseEqual(profile.certificate.width_bound_projected_kkt,
        state.certificate.width_bound_projected_kkt));
}

TEST(JointBcdSearchTest, ReplayWorkspacePreservesExactSearchResultsAcrossRuns)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const n::Vector eta=n::Vector::Constant(3,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=1; policy.maximum_sweeps=4;
    policy.width_bounds.upper=std::log(2.2);
    std::vector<n::BcdSweepRecord> first_sweeps;
    const auto first=joint_component_test::SearchBcdFixture(problem,eta,policy,&first_sweeps);
    std::vector<n::BcdSweepRecord> second_sweeps;
    const auto second=joint_component_test::SearchBcdFixture(problem,eta,policy,&second_sweeps);

    EXPECT_EQ(first.reason,second.reason);
    EXPECT_EQ(first.total_block_solves,second.total_block_solves);
    EXPECT_EQ(first.total_profile_evaluations,second.total_profile_evaluations);
    ASSERT_EQ(first.blocks.size(),second.blocks.size());
    ASSERT_EQ(first_sweeps.size(),second_sweeps.size());
    EXPECT_TRUE(BitwiseEqual(first.state.eta,second.state.eta));
    EXPECT_TRUE(BitwiseEqual(first.state.beta,second.state.beta));
    EXPECT_TRUE(BitwiseEqual(first.state.prediction,second.state.prediction));
    EXPECT_TRUE(BitwiseEqual(first.state.residual,second.state.residual));
    EXPECT_TRUE(BitwiseEqual(first.state.objective,second.state.objective));

    for(std::size_t i=0;i<first.blocks.size();++i)
    {
        const auto & left=first.blocks[i]; const auto & right=second.blocks[i];
        EXPECT_EQ(left.sweep,right.sweep); EXPECT_EQ(left.block,right.block);
        EXPECT_EQ(left.status,right.status); EXPECT_EQ(left.reason,right.reason);
        EXPECT_EQ(left.accepted,right.accepted); EXPECT_EQ(left.recovery_retry,right.recovery_retry);
        EXPECT_EQ(left.recovery_success,right.recovery_success);
        EXPECT_TRUE(BitwiseEqual(left.local_objective_before,right.local_objective_before));
        EXPECT_TRUE(BitwiseEqual(left.local_objective_after,right.local_objective_after));
        EXPECT_TRUE(BitwiseEqual(left.global_replay_delta,right.global_replay_delta));
    }
    for(std::size_t i=0;i<first_sweeps.size();++i)
    {
        EXPECT_EQ(first_sweeps[i].accepted_blocks,second_sweeps[i].accepted_blocks);
        EXPECT_EQ(first_sweeps[i].unchanged_blocks,second_sweeps[i].unchanged_blocks);
        EXPECT_EQ(first_sweeps[i].block_solves,second_sweeps[i].block_solves);
        EXPECT_TRUE(BitwiseEqual(first_sweeps[i].objective_after,second_sweeps[i].objective_after));
        EXPECT_TRUE(BitwiseEqual(first_sweeps[i].cache_replay_error,second_sweeps[i].cache_replay_error));
    }
}

TEST(JointBcdSearchTest, CandidateObserverDoesNotChangeSearch)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector eta=n::Vector::Constant(3,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=1; policy.maximum_sweeps=4;
    policy.width_bounds.upper=std::log(2.2);
    const auto baseline=joint_component_test::SearchBcdFixture(problem,eta,policy);
    std::size_t candidate_count{},accepted_count{};
    policy.candidate_observer=[&](const n::BcdCandidateEvent & event) {
        ++candidate_count; accepted_count+=event.accepted;
        EXPECT_EQ(event.candidate_eta.size(),event.accepted_before.eta.size());
        EXPECT_EQ(event.candidate_beta.size(),event.accepted_before.beta.size());
        EXPECT_GT(event.affected_rows.size(),0u);
        EXPECT_TRUE(std::isfinite(event.candidate_objective));
        const auto replay=b::Replay(*data.input,data.layout,data.y,event.candidate_eta,
            event.candidate_beta,data.context.scale);
        EXPECT_LE(std::abs(event.candidate_objective-replay.objective),
            n::BlockObjectiveReplayEnclosure(replay.objective));
    };
    const auto observed=joint_component_test::SearchBcdFixture(problem,eta,policy);

    EXPECT_GT(candidate_count,0u);
    EXPECT_GT(accepted_count,0u);
    EXPECT_EQ(baseline.reason,observed.reason);
    EXPECT_EQ(baseline.search_converged,observed.search_converged);
    ASSERT_EQ(baseline.certification.has_value(),observed.certification.has_value());
    if(baseline.certification)
        EXPECT_EQ(baseline.certification->verified(),observed.certification->verified());
    EXPECT_EQ(baseline.total_block_solves,observed.total_block_solves);
    EXPECT_EQ(baseline.sweep_count,observed.sweep_count);
    EXPECT_TRUE(BitwiseEqual(baseline.state.eta,observed.state.eta));
    EXPECT_TRUE(BitwiseEqual(baseline.state.beta,observed.state.beta));
    EXPECT_TRUE(BitwiseEqual(baseline.state.prediction,observed.state.prediction));
    EXPECT_TRUE(BitwiseEqual(baseline.state.residual,observed.state.residual));
    EXPECT_TRUE(BitwiseEqual(baseline.state.objective,observed.state.objective));
}

TEST(JointBcdSearchTest, IncrementalObjectiveMatchesIndependentFullReplay)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector eta=n::Vector::Constant(3,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=2; policy.maximum_sweeps=40;
    policy.convergence_criteria=n::PracticalJointConvergenceCriteria;
    policy.width_bounds.upper=std::log(2.2);
    IncrementalObjectiveAudit audit;
    policy.candidate_observer=[&](const n::BcdCandidateEvent & event) {
        AuditIncrementalCandidate(*data.input,data.layout,data.y,data.context.scale,event,audit);
    };
    std::vector<n::BcdSweepRecord> sweeps;
    const auto result=joint_component_test::SearchBcdFixture(problem,eta,policy,&sweeps);

    ASSERT_TRUE(result.search_converged)<<result.reason;
    ASSERT_TRUE(result.certification)<<result.reason;
    ASSERT_TRUE(result.certification->verified())<<result.certification->trust.reason;
    EXPECT_TRUE(result.certification->assessment.independent_replay.passed);
    EXPECT_GT(audit.candidates,0u);
    EXPECT_EQ(audit.decision_disagreements,0u);
    EXPECT_EQ(result.work.incremental_objective_evaluations,audit.candidates);
    EXPECT_EQ(result.work.objective_reconciliations,result.sweep_count);
    EXPECT_EQ(result.work.full_candidate_replays,0u);
    EXPECT_TRUE(std::all_of(sweeps.begin(),sweeps.end(),
        [](const auto & sweep){return sweep.objective_cache_refreshed;}));
}

TEST(JointBcdSearchTest, IncrementalObjectiveQualifiesAtActiveWidthUpperBound)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const n::Vector initial_eta=n::Vector::Constant(3,std::log(.5));
    n::BcdSearchPolicy policy; policy.core_atoms=2; policy.maximum_sweeps=40;
    policy.convergence_criteria=n::PracticalJointConvergenceCriteria;
    policy.width_bounds.upper=std::log(.5);
    std::vector<n::BcdSweepRecord> sweeps;
    const auto result=joint_component_test::SearchBcdFixture(problem,initial_eta,policy,&sweeps);
    ASSERT_TRUE(result.search_converged)<<result.reason;
    ASSERT_TRUE(result.certification)<<result.reason;
    ASSERT_TRUE(result.certification->verified())<<result.certification->trust.reason;
    EXPECT_TRUE(result.certification->assessment.independent_replay.passed);
    ASSERT_TRUE(result.final_sweep);
    EXPECT_TRUE(result.final_sweep->width_bound_applied);
    EXPECT_GT(result.final_sweep->active_width_bound_count,0u);
    EXPECT_LE(result.final_sweep->maximum_width_bound_violation,0.0);
    EXPECT_LE(result.final_sweep->projected_eta_gradient_inf_norm,
        n::PracticalJointConvergenceCriteria.global_eta_gradient);
    EXPECT_EQ(result.work.objective_reconciliations,result.sweep_count);
    EXPECT_GT(result.work.incremental_objective_evaluations,0u);
    EXPECT_TRUE(std::all_of(sweeps.begin(),sweeps.end(),
        [](const auto & sweep){return sweep.objective_cache_refreshed;}));
}

TEST(JointBcdSearchTest, EverySweepReconcilesObjectiveAfterReplayAudit)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",300));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector initial_eta=n::Vector::Constant(300,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=12; policy.maximum_sweeps=30;
    policy.convergence_criteria=n::PracticalJointConvergenceCriteria;
    policy.width_bounds.upper=std::log(2.2);
    IncrementalObjectiveAudit audit;
    policy.candidate_observer=[&](const n::BcdCandidateEvent & event) {
        AuditIncrementalCandidate(*data.input,data.layout,data.y,data.context.scale,event,audit);
    };
    std::vector<n::BcdSweepRecord> sweeps;
    const auto result=joint_component_test::SearchBcdFixture(problem,initial_eta,policy,&sweeps);

    ASSERT_TRUE(result.search_converged)<<result.reason;
    ASSERT_TRUE(result.certification)<<result.reason;
    ASSERT_TRUE(result.certification->verified())<<result.certification->trust.reason;
    EXPECT_TRUE(result.certification->assessment.independent_replay.passed);
    EXPECT_TRUE(result.certification->qualified());
    EXPECT_TRUE(result.accepted_state_integrity);
    EXPECT_EQ(audit.candidates,result.work.incremental_objective_evaluations);
    EXPECT_EQ(audit.decision_disagreements,0u);
    EXPECT_EQ(result.work.objective_reconciliations,result.sweep_count);
    EXPECT_EQ(sweeps.size(),result.sweep_count);
    EXPECT_TRUE(std::all_of(sweeps.begin(),sweeps.end(),
        [](const auto & sweep){return sweep.objective_cache_refreshed;}));
    const auto replay=b::Replay(*data.input,data.layout,data.y,
        result.state.eta,result.state.beta,data.context.scale);
    EXPECT_LE(std::abs(result.state.objective-replay.objective),
        n::BlockObjectiveReplayEnclosure(replay.objective));
}

TEST(JointBcdSearchTest, SweepReplayMismatchFailsBeforeObjectiveReconciliation)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector eta=n::Vector::Constant(3,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=2; policy.maximum_sweeps=1;
    policy.width_bounds.upper=std::log(2.2);
    policy.perturb_sweep_replay_objective_for_testing=true;
    std::vector<n::BcdSweepRecord> sweeps;
    const auto result=joint_component_test::SearchBcdFixture(problem,eta,policy,&sweeps);

    ASSERT_TRUE(result.final_sweep.has_value());
    ASSERT_EQ(result.sweep_count,1u);
    EXPECT_TRUE(sweeps.empty());
    EXPECT_EQ(result.reason,"block-cache-replay-failed");
    EXPECT_FALSE(result.final_sweep->objective_cache_refreshed);
    EXPECT_EQ(result.work.objective_reconciliations,0u);
    EXPECT_GT(result.final_sweep->objective_replay_error,
        n::BlockObjectiveReplayEnclosure(result.final_sweep->objective_after));
    const auto replay=b::Replay(*data.input,data.layout,data.y,
        result.state.eta,result.state.beta,data.context.scale);
    EXPECT_NE(result.state.objective,replay.objective);
}

TEST(JointBcdSearchTest, IncrementalObjectiveRemainsQualifiedAcrossInitialWidths)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    for(const double width:std::array<double,3>{.35,.55,.9})
    {
        const n::Vector initial_eta=n::Vector::Constant(3,std::log(width));
        n::BcdSearchPolicy policy; policy.core_atoms=2; policy.maximum_sweeps=40;
        policy.convergence_criteria=n::PracticalJointConvergenceCriteria;
        policy.width_bounds.upper=std::log(2.2);
        std::vector<n::BcdSweepRecord> sweeps;
        const auto result=joint_component_test::SearchBcdFixture(problem,initial_eta,policy,&sweeps);
        ASSERT_TRUE(result.search_converged)<<result.reason;
        ASSERT_TRUE(result.certification)<<result.reason;
        ASSERT_TRUE(result.certification->verified())<<result.certification->trust.reason;
        EXPECT_TRUE(result.certification->assessment.independent_replay.passed);
        EXPECT_TRUE(result.certification->qualified());
        EXPECT_TRUE(result.accepted_state_integrity);
        EXPECT_GT(result.work.incremental_objective_evaluations,0u);
        EXPECT_EQ(result.work.objective_reconciliations,result.sweep_count);
        EXPECT_TRUE(std::all_of(sweeps.begin(),sweeps.end(),
            [](const auto & sweep){return sweep.objective_cache_refreshed;}));
    }
}

TEST(JointBcdSearchTest, SignedCancellationQualifiesWhenOnlyKktGateIsSatisfied)
{
    auto input=joint_component_test::SyntheticJointWorkload("chain",3);
    for(std::size_t atom=0;atom<3;++atom)
        for(const auto & support:input.support[atom])
        {
            const auto basis=n::EvaluateKernel(support.squared_distance,.5,2.5);
            if(atom==0) input.observations[support.row]-=2.0*basis.gaussian;
            if(atom!=1) input.observations[support.row]-=.4*basis.charge;
        }
    JointProblem problem(std::move(input));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector initial_eta=n::Vector::Constant(3,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=2; policy.maximum_sweeps=500;
    policy.convergence_criteria=n::PracticalJointConvergenceCriteria;
    policy.width_bounds.upper=std::log(2.2);
    IncrementalObjectiveAudit audit;
    policy.candidate_observer=[&](const n::BcdCandidateEvent & event) {
        AuditIncrementalCandidate(*data.input,data.layout,data.y,data.context.scale,event,audit);
    };
    const auto result=joint_component_test::SearchBcdFixture(problem,initial_eta,policy);

    EXPECT_GT(audit.candidates,0u);
    EXPECT_EQ(audit.decision_disagreements,0u);
    EXPECT_EQ(result.work.incremental_objective_evaluations,audit.candidates);
    EXPECT_EQ(result.reason,"block-stationary")<<" sweeps="<<result.sweep_count
        <<" first_kkt="<<result.first_order_stationarity_sweep
        <<" confirmed="<<result.confirmed_stationarity_sweep;
    EXPECT_TRUE(result.search_converged);
    ASSERT_TRUE(result.certification)<<result.reason;
    EXPECT_TRUE(result.certification->verified());
    EXPECT_TRUE(result.certification->assessment.independent_replay.passed);
    EXPECT_TRUE(result.certification->qualified());
    EXPECT_TRUE(result.accepted_state_integrity);
    ASSERT_TRUE(result.final_sweep);
    EXPECT_LE(result.final_sweep->global_ac_kkt,n::PracticalJointConvergenceCriteria.global_ac_kkt);
    EXPECT_LE(result.final_sweep->stationarity_eta_gradient_inf_norm,
        n::PracticalJointConvergenceCriteria.global_eta_gradient);
    EXPECT_EQ(result.confirmed_stationarity_sweep,result.sweep_count);
}

TEST(JointBcdSearchTest, HardCaseIncrementalObjectiveAndReplayQualification)
{
    using Input=rhbm_gem::core::JointProblemInput;
    struct Fixture {std::string name; Input input; std::size_t core_atoms;};
    std::vector<Fixture> fixtures;
    fixtures.push_back({"high-overlap-cube-8",
        joint_component_test::SyntheticJointWorkload("cube",8),4});
    auto rank_deficient=joint_component_test::SyntheticJointWorkload("chain",3);
    for(auto & support:rank_deficient.support)
        for(auto & entry:support) entry.squared_distance=0.0;
    fixtures.push_back({"rank-deficient-constant-support",
        std::move(rank_deficient),2});
    Input near_singular;
    near_singular.atom_ids={"1","2"};
    near_singular.row_ids={"0","1","2","3","4"};
    near_singular.observations.assign(5,0.0);
    near_singular.support={{{0,.1},{1,.5},{2,1.0},{3,1.5},{4,2.0}},
        {{0,.1+1e-8},{1,.5-1e-8},{2,1.0+1e-8},{3,1.5-1e-8},{4,2.0+1e-8}}};
    near_singular.selection_domain.emplace(); near_singular.selection_domain->output_indices={0,1};
    for(std::size_t row=0;row<near_singular.observations.size();++row)
    {
        const auto first=n::EvaluateKernel(near_singular.support[0][row].squared_distance,.7,2.5);
        const auto second=n::EvaluateKernel(near_singular.support[1][row].squared_distance,.7,2.5);
        near_singular.observations[row]=1.0*first.gaussian+.2*first.charge+
            1.4*second.gaussian-.1*second.charge;
    }
    fixtures.push_back({"near-singular-overlapping-support",
        std::move(near_singular),2});
    auto low_signal=joint_component_test::SyntheticJointWorkload("chain",3);
    for(std::size_t row=0;row<low_signal.observations.size();++row)
        low_signal.observations[row]=1e-5*std::sin(.17*static_cast<double>(row));
    fixtures.push_back({"low-signal-noise-only",
        std::move(low_signal),2});
    Input weak_width;
    weak_width.atom_ids={"1","2"};
    for(Eigen::Index row=0;row<12;++row)
    {
        weak_width.row_ids.push_back(std::to_string(row));
        const double first_square=.22*static_cast<double>(row);
        const double second_radius=.12*static_cast<double>(row)+.31;
        weak_width.support.resize(2);
        weak_width.support[0].push_back({static_cast<std::size_t>(row),first_square});
        weak_width.support[1].push_back({static_cast<std::size_t>(row),second_radius*second_radius});
    }
    const std::array<double,2> truth_widths{.72,1.08},truth_coefficients{1.25,.19};
    const std::array<double,2> second_coefficients{.83,.11};
    weak_width.observations.resize(12);
    for(Eigen::Index row=0;row<12;++row)
    {
        const double first_square=weak_width.support[0][static_cast<std::size_t>(row)].squared_distance;
        const double second_square=weak_width.support[1][static_cast<std::size_t>(row)].squared_distance;
        const auto first=n::EvaluateKernel(first_square,truth_widths[0],2.5);
        const auto second=n::EvaluateKernel(second_square,truth_widths[1],2.5);
        weak_width.observations[static_cast<std::size_t>(row)]=truth_coefficients[0]*first.gaussian+
            truth_coefficients[1]*first.charge+second_coefficients[0]*second.gaussian+
            second_coefficients[1]*second.charge;
    }
    fixtures.push_back({"weak-width-direction",
        std::move(weak_width),2});

    for(auto & fixture:fixtures)
    {
        JointProblem problem(std::move(fixture.input));
        const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
        n::Vector initial_eta;
        if(fixture.name=="weak-width-direction")
        {initial_eta.resize(2); initial_eta<<std::log(.72),std::log(1.08);}
        else initial_eta=n::Vector::Constant(static_cast<Eigen::Index>(data.context.atom_ids.size()),std::log(.55));
        n::BcdSearchPolicy policy; policy.core_atoms=fixture.core_atoms; policy.maximum_sweeps=100;
        policy.convergence_criteria=n::PracticalJointConvergenceCriteria;
        policy.width_bounds.upper=std::log(2.2);
        IncrementalObjectiveAudit audit;
        policy.candidate_observer=[&](const n::BcdCandidateEvent & event) {
            AuditIncrementalCandidate(*data.input,data.layout,data.y,data.context.scale,event,audit);
        };
        const auto result=joint_component_test::SearchBcdFixture(problem,initial_eta,policy);
        ASSERT_EQ(result.state.eta.size(),initial_eta.size())<<fixture.name<<':'<<result.reason;
        const auto replay=b::Replay(*data.input,data.layout,data.y,
            result.state.eta,result.state.beta,data.context.scale);
        EXPECT_TRUE(result.state.eta.allFinite())<<fixture.name;
        EXPECT_TRUE(result.state.beta.allFinite())<<fixture.name;
        EXPECT_EQ(result.global_state_memory_estimate.status,n::MemoryStatus::Pass)<<fixture.name;
        EXPECT_LE(std::abs(result.state.objective-replay.objective),
            n::BlockObjectiveReplayEnclosure(replay.objective))<<fixture.name;
        EXPECT_EQ(audit.decision_disagreements,0u)<<fixture.name;
        EXPECT_EQ(result.work.incremental_objective_evaluations,audit.candidates)<<fixture.name;
        EXPECT_EQ(result.work.objective_reconciliations,result.sweep_count)<<fixture.name;
        if(fixture.name=="rank-deficient-constant-support" ||
            fixture.name=="near-singular-overlapping-support")
        {
            EXPECT_EQ(result.reason,"block-recovery-exhausted")<<fixture.name;
            EXPECT_FALSE(result.search_converged)<<fixture.name;
            EXPECT_FALSE(result.certification)<<fixture.name;
        }
        else if(fixture.name=="low-signal-noise-only")
        {
            EXPECT_EQ(result.reason,"block-stationary")<<fixture.name
                <<" sweeps="<<result.sweep_count
                <<" first_kkt="<<result.first_order_stationarity_sweep
                <<" confirmed="<<result.confirmed_stationarity_sweep
                <<" objective="<<result.state.objective;
            EXPECT_TRUE(result.search_converged)<<fixture.name;
            ASSERT_TRUE(result.certification)<<fixture.name;
            EXPECT_TRUE(result.certification->verified())<<fixture.name<<':'<<result.certification->trust.reason;
            EXPECT_TRUE(result.certification->assessment.independent_replay.passed)<<fixture.name;
            ASSERT_TRUE(result.final_sweep)<<fixture.name;
            EXPECT_LE(result.final_sweep->global_ac_kkt,
                n::PracticalJointConvergenceCriteria.global_ac_kkt)<<fixture.name;
            EXPECT_LE(result.final_sweep->stationarity_eta_gradient_inf_norm,
                n::PracticalJointConvergenceCriteria.global_eta_gradient)<<fixture.name;
            EXPECT_TRUE(result.certification->qualified())<<fixture.name;
            EXPECT_TRUE(result.accepted_state_integrity)<<fixture.name;
        }
        else
        {
            EXPECT_TRUE(result.search_converged)<<fixture.name<<':'<<result.reason;
            ASSERT_TRUE(result.certification)<<fixture.name;
            EXPECT_TRUE(result.certification->verified())<<fixture.name<<':'<<result.certification->trust.reason;
            EXPECT_TRUE(result.certification->assessment.independent_replay.passed)<<fixture.name;
        }
    }
}

TEST(JointBcdSearchTest, AffectedReplayFallsBackBeforeScratchExceedsMemoryBudget)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector eta=n::Vector::Constant(3,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=2; policy.maximum_sweeps=5;
    policy.convergence_criteria=n::PracticalJointConvergenceCriteria;
    policy.collect_diagnostics=true;
    policy.width_bounds.upper=std::log(2.2);
    const auto affected=n::SearchBcdComponent(data.domain,data.layout,data.y,eta,data.context,policy);
    ASSERT_FALSE(affected.work.full_replay_memory_fallback);
    ASSERT_EQ(affected.global_state_memory_estimate.status,n::MemoryStatus::Pass);

    auto full_replay_shape=affected.global_state_memory_estimate.shape;
    full_replay_shape.affected_replay_scratch=false;
    const auto full_replay_plan=n::PlanMemory(full_replay_shape,n::MemoryStage::GlobalStateEvaluation);
    ASSERT_EQ(full_replay_plan.status,n::MemoryStatus::Pass);
    const auto affected_at_full_budget=n::PlanMemory(affected.global_state_memory_estimate.shape,
        n::MemoryStage::GlobalStateEvaluation,full_replay_plan.estimated_peak_bytes);
    EXPECT_EQ(affected_at_full_budget.status,n::MemoryStatus::Reject);

    auto fallback_policy=policy;
    fallback_policy.global_state_memory_budget_for_testing=full_replay_plan.estimated_peak_bytes;
    const auto fallback=n::SearchBcdComponent(data.domain,data.layout,data.y,eta,data.context,fallback_policy);
    ASSERT_TRUE(fallback.work.full_replay_memory_fallback);
    EXPECT_GT(fallback.work.full_candidate_replays,0u);
    EXPECT_EQ(fallback.work.affected_candidate_replays,0u);
    EXPECT_EQ(fallback.work.incremental_objective_evaluations,0u);
    EXPECT_EQ(fallback.work.full_candidate_replays,affected.work.affected_candidate_replays);
    ASSERT_TRUE(affected.search_converged);
    EXPECT_EQ(fallback.search_converged,affected.search_converged);
    ASSERT_TRUE(affected.accepted_state_integrity);
    EXPECT_EQ(fallback.accepted_state_integrity,affected.accepted_state_integrity);
    for(const auto * result:{&affected,&fallback})
    {
        ASSERT_TRUE(result->certification);
        EXPECT_TRUE(result->certification->qualified());
        EXPECT_TRUE(result->certification->assessment.endpoint_verified);
        EXPECT_TRUE(result->certification->assessment.independent_replay.passed);
    }
    ASSERT_EQ(fallback.blocks.size(),affected.blocks.size());
    for(std::size_t i=0;i<affected.blocks.size();++i)
    {
        SCOPED_TRACE(i);
        const auto & incremental=affected.blocks[i];
        const auto & full=fallback.blocks[i];
        EXPECT_EQ(incremental.accepted,full.accepted);
        EXPECT_EQ(incremental.reason,full.reason);
        EXPECT_LE(std::abs(incremental.objective_before-full.objective_before),
            n::BlockObjectiveReplayEnclosure(full.objective_before));
        EXPECT_LE(std::abs(incremental.objective_after-full.objective_after),
            n::BlockObjectiveReplayEnclosure(full.objective_after));
    }
    EXPECT_EQ(affected.reason,fallback.reason);
    EXPECT_EQ(affected.sweep_count,fallback.sweep_count);
    EXPECT_TRUE(BitwiseEqual(affected.state.eta,fallback.state.eta));
    EXPECT_TRUE(BitwiseEqual(affected.state.beta,fallback.state.beta));
    EXPECT_TRUE(BitwiseEqual(affected.state.prediction,fallback.state.prediction));
    EXPECT_TRUE(BitwiseEqual(affected.state.residual,fallback.state.residual));
    EXPECT_TRUE(BitwiseEqual(affected.state.objective,fallback.state.objective));
    const auto replay=b::Replay(*data.input,data.layout,data.y,
        fallback.state.eta,fallback.state.beta,data.context.scale);
    EXPECT_TRUE(BitwiseEqual(fallback.state.prediction,replay.prediction));
    EXPECT_TRUE(BitwiseEqual(fallback.state.residual,replay.residual));
    EXPECT_LE(std::abs(fallback.state.objective-replay.objective),
        n::BlockObjectiveReplayEnclosure(replay.objective));
}

TEST(JointBcdSearchTest, E1MemoryPreflightRejectsBeforeCreatingAcceptedState)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector eta=n::Vector::Constant(3,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=2; policy.maximum_sweeps=2;
    policy.width_bounds.upper=std::log(2.2);
    policy.global_state_memory_budget_for_testing=1;
    const auto result=n::SearchBcdComponent(data.domain,data.layout,data.y,
        eta,data.context,policy);

    EXPECT_NE(result.reason.find("resource-limit"),std::string::npos);
    EXPECT_EQ(result.memory_estimate.status,n::MemoryStatus::Reject);
    EXPECT_EQ(result.state.eta.size(),0);
    EXPECT_EQ(result.state.beta.size(),0);
    EXPECT_EQ(result.total_block_solves,0u);
    EXPECT_EQ(result.total_accepted_local_updates,0u);
    EXPECT_FALSE(result.accepted_state_integrity);
}

TEST(JointBcdSearchTest, E1NonfiniteObservationsFailBeforeAcceptedStateCreation)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    n::Vector observations=data.y;
    observations(0)=std::numeric_limits<double>::quiet_NaN();
    const n::Vector eta=n::Vector::Constant(3,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=2; policy.maximum_sweeps=2;
    policy.width_bounds.upper=std::log(2.2);
    const auto result=n::SearchBcdComponent(data.domain,data.layout,observations,
        eta,data.context,policy);

    EXPECT_EQ(result.reason,"block-invalid-partition");
    EXPECT_EQ(result.state.eta.size(),0);
    EXPECT_EQ(result.state.beta.size(),0);
    EXPECT_EQ(result.total_block_solves,0u);
    EXPECT_EQ(result.total_accepted_local_updates,0u);
    EXPECT_FALSE(result.accepted_state_integrity);
}

TEST(JointBcdSearchTest, E1NonfiniteObjectiveDoesNotAcceptOrPartiallyCommitCandidate)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector observations=n::Vector::Constant(data.y.size(),1e200);
    const n::Vector eta=n::Vector::Constant(3,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=2; policy.maximum_sweeps=2;
    policy.width_bounds.upper=std::log(2.2);
    const auto result=n::SearchBcdComponent(data.domain,data.layout,observations,
        eta,data.context,policy);
    const auto initial_replay=b::Replay(*data.input,data.layout,observations,
        eta,n::Vector::Zero(6),data.context.scale);

    ASSERT_TRUE(std::isinf(initial_replay.objective));
    EXPECT_FALSE(result.search_converged);
    EXPECT_EQ(result.reason,"block-cache-replay-failed");
    EXPECT_TRUE(std::isinf(result.state.objective));
    EXPECT_EQ(result.work.affected_candidate_replays,0u);
    EXPECT_EQ(result.work.full_candidate_replays,0u);
    EXPECT_EQ(result.work.candidate_replay_skipped_unchanged,0u);
    EXPECT_EQ(result.total_accepted_local_updates,0u);
    EXPECT_FALSE(result.accepted_state_integrity);
    EXPECT_TRUE(BitwiseEqual(result.state.eta,eta));
    EXPECT_TRUE(BitwiseEqual(result.state.beta,n::Vector::Zero(6)));
}

TEST(JointBcdSearchTest, CandidateLocalObjectiveIncreasePreservesAcceptedBeforeState)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",1));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector eta=n::Vector::Constant(1,std::log(.5));
    n::BcdSearchPolicy policy; policy.maximum_sweeps=1;
    policy.width_bounds.upper=std::log(2.2);
    policy.collect_diagnostics=true;
    const auto prefix=n::SearchBcdComponent(data.domain,data.layout,data.y,eta,data.context,policy);
    policy.maximum_sweeps=2;
    const auto result=n::SearchBcdComponent(data.domain,data.layout,data.y,eta,data.context,policy);

    ASSERT_EQ(result.blocks.size(),2u);
    EXPECT_TRUE(result.blocks[0].accepted);
    const auto & rejected=result.blocks[1];
    EXPECT_GT(rejected.local_objective_after,rejected.local_objective_before);
    EXPECT_EQ(rejected.status,"unchanged");
    EXPECT_EQ(rejected.reason,"block-objective-increase");
    EXPECT_FALSE(rejected.accepted);
    EXPECT_TRUE(result.accepted_state_integrity);
    EXPECT_EQ(result.recovery_attempts,0u);
    EXPECT_TRUE(BitwiseEqual(result.state,prefix.state));
    const auto replay=b::Replay(*data.input,data.layout,data.y,
        result.state.eta,result.state.beta,data.context.scale);
    EXPECT_LE(std::abs(result.state.objective-replay.objective),
        n::BlockObjectiveReplayEnclosure(replay.objective));
}

TEST(JointBcdSearchTest, CandidateConsistencyAndNonfiniteFaultsPreserveAcceptedBeforeState)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector eta=n::Vector::Constant(3,std::log(.55));
    constexpr std::array faults{
        n::BcdCandidateFaultForTesting::ObjectiveConsistencyFailure,
        n::BcdCandidateFaultForTesting::NaNObjective,
        n::BcdCandidateFaultForTesting::NaNParameter,
        n::BcdCandidateFaultForTesting::InfinitePrediction,
        n::BcdCandidateFaultForTesting::InfiniteResidual};
    n::BcdSearchPolicy policy; policy.core_atoms=2; policy.maximum_sweeps=1;
    policy.width_bounds.upper=std::log(2.2);
    policy.collect_diagnostics=true;
    auto run=[&] {return n::SearchBcdComponent(data.domain,data.layout,data.y,eta,data.context,policy);};
    auto shape=run().global_state_memory_estimate.shape;
    shape.affected_replay_scratch=false;
    const auto plan=n::PlanMemory(shape,n::MemoryStage::GlobalStateEvaluation);
    ASSERT_EQ(plan.status,n::MemoryStatus::Pass);
    for(const bool fallback:{false,true})
    {
        SCOPED_TRACE(fallback);
        if(fallback) policy.global_state_memory_budget_for_testing=plan.estimated_peak_bytes;
        for(const auto fault:faults)
        {
            SCOPED_TRACE(static_cast<int>(fault));
            std::optional<n::BlockCoordinateState> failed_candidate_before;
            policy.candidate_fault_for_testing=[&](std::size_t sweep,std::size_t block,const auto & state) {
                if(sweep==1 && block==2)
                {
                    failed_candidate_before=state;
                    return fault;
                }
                return n::BcdCandidateFaultForTesting::None;
            };
            const auto result=run();
            policy.candidate_fault_for_testing={};

            ASSERT_TRUE(failed_candidate_before.has_value());
            ASSERT_EQ(result.blocks.size(),2u);
            EXPECT_TRUE(result.blocks[0].accepted);
            EXPECT_EQ(result.blocks[1].status,"failed");
            EXPECT_EQ(result.blocks[1].reason,"block-objective-replay-failed");
            EXPECT_EQ(result.reason,"block-objective-replay-failed");
            const auto & failed=result.blocks[1];
            EXPECT_FALSE(failed.accepted);
            EXPECT_FALSE(result.accepted_state_integrity);
            EXPECT_FALSE(result.certification);
            EXPECT_EQ(result.recovery_attempts,0u);
            EXPECT_EQ(result.work.full_replay_memory_fallback,fallback);
            EXPECT_EQ(result.work.full_candidate_replays,fallback ? 2u : 0u);
            EXPECT_EQ(result.work.affected_candidate_replays,fallback ? 0u : 2u);
            if(fault==n::BcdCandidateFaultForTesting::NaNObjective)
                EXPECT_TRUE(std::isnan(failed.objective_after));
            if(fault==n::BcdCandidateFaultForTesting::ObjectiveConsistencyFailure)
                EXPECT_GT(failed.local_global_delta_error,failed.objective_replay_enclosure);
            EXPECT_TRUE(BitwiseEqual(result.state,*failed_candidate_before));
            const auto replay=b::Replay(*data.input,data.layout,data.y,
                result.state.eta,result.state.beta,data.context.scale);
            EXPECT_TRUE(BitwiseEqual(result.state.prediction,replay.prediction));
            EXPECT_TRUE(BitwiseEqual(result.state.residual,replay.residual));
            EXPECT_LE(std::abs(result.state.objective-replay.objective),
                n::BlockObjectiveReplayEnclosure(replay.objective));
        }
    }
}

TEST(JointBcdSearchTest, PositiveObjectiveDeltaConsistencyConditionBoundsTheAcceptanceCase)
{
    const double boundary_delta=n::BlockObjectiveReplayEnclosure(0.0);
    const double boundary_reference=boundary_delta;
    const double boundary_error=std::abs(boundary_delta+0.0-0.0);
    ASSERT_TRUE(n::WithinBlockObjectiveReplay(boundary_error,boundary_reference));
    EXPECT_LE(boundary_delta,n::BlockObjectiveReplayEnclosure(boundary_reference));

    const double outside_delta=1e-12+4e-24;
    const double outside_reference=outside_delta;
    const double outside_error=std::abs(outside_delta+0.0-0.0);
    EXPECT_FALSE(n::WithinBlockObjectiveReplay(outside_error,outside_reference));
    EXPECT_GT(outside_delta,n::BlockObjectiveReplayEnclosure(outside_reference));
    for(const auto nonfinite:{std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()})
    {
        EXPECT_FALSE(n::WithinBlockObjectiveReplay(nonfinite,boundary_reference));
        EXPECT_FALSE(n::WithinBlockObjectiveReplay(0.0,nonfinite));
    }
}

TEST(JointBcdSearchTest, UnchangedCandidateSkipsOnlyCandidateReplay)
{
    auto input=joint_component_test::SyntheticJointWorkload("chain",3);
    std::fill(input.observations.begin(),input.observations.end(),0.0);
    JointProblem problem(std::move(input));
    const n::Vector eta=n::Vector::Constant(3,std::log(.5));
    n::BcdSearchPolicy policy; policy.core_atoms=1; policy.maximum_sweeps=30;
    policy.width_bounds.upper=std::log(2.2);
    std::vector<n::BcdSweepRecord> sweeps;
    const auto result=joint_component_test::SearchBcdFixture(problem,eta,policy,&sweeps);

    EXPECT_GT(result.work.candidate_replay_skipped_unchanged,0u);
    EXPECT_LT(result.work.full_candidate_replays+result.work.affected_candidate_replays,result.total_block_solves);
    EXPECT_LE(result.work.full_candidate_replays+result.work.affected_candidate_replays+
        result.work.candidate_replay_skipped_unchanged,
        result.total_block_solves);
    EXPECT_EQ(result.work.sweep_replays,sweeps.size());
    std::size_t unchanged_records{};
    for(const auto & block:result.blocks)
        if(block.reason=="block-unchanged")
        {
            ++unchanged_records;
            EXPECT_FALSE(block.accepted);
            EXPECT_TRUE(BitwiseEqual(block.objective_before,block.objective_after));
            EXPECT_TRUE(BitwiseEqual(block.global_replay_delta,0.0));
            EXPECT_LE(block.local_global_delta_error,block.objective_replay_enclosure);
        }
    EXPECT_EQ(unchanged_records,result.work.candidate_replay_skipped_unchanged);
}


TEST(JointBcdSearchTest, PreparedConditioningUsesValidatedContextWidthBound)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    auto context=data.context; context.width_bounds.upper=std::log(.5);
    n::BcdSearchPolicy policy; policy.core_atoms=1; policy.maximum_sweeps=40;
    policy.convergence_criteria=n::PracticalJointConvergenceCriteria;
    const n::Vector eta=n::Vector::Constant(3,std::log(.49));
    const auto inherited=n::SearchBcdComponent(data.domain,data.layout,data.y,eta,context,policy);
    policy.width_bounds.upper=context.width_bounds.upper;
    const auto explicit_bound=n::SearchBcdComponent(data.domain,data.layout,data.y,eta,context,policy);
    EXPECT_TRUE(BitwiseEqual(inherited.state,explicit_bound.state));
    EXPECT_EQ(inherited.reason,explicit_bound.reason);
    EXPECT_EQ(inherited.sweep_count,explicit_bound.sweep_count);
    ASSERT_TRUE(inherited.search_converged)<<inherited.reason;
    ASSERT_TRUE(explicit_bound.search_converged)<<explicit_bound.reason;
    ASSERT_EQ(inherited.local_conditioning.size(),3u);
    ASSERT_EQ(inherited.local_conditioning.size(),explicit_bound.local_conditioning.size());
    for(std::size_t block=0;block<inherited.local_conditioning.size();++block)
    {
        const auto & left=inherited.local_conditioning[block];
        const auto & right=explicit_bound.local_conditioning[block];
        EXPECT_EQ(left.active_width_bound_targets,right.active_width_bound_targets);
        EXPECT_EQ(left.local_projected_width_kkt,right.local_projected_width_kkt);
        EXPECT_EQ(left.local_tau,right.local_tau);
    }
    const auto rejected=[&](std::optional<double> context_bound,std::optional<double> policy_bound,
        const std::string & reason) {
        context.width_bounds.upper=context_bound; policy.width_bounds.upper=policy_bound;
        const auto result=n::SearchBcdComponent(data.domain,data.layout,data.y,eta,context,policy);
        EXPECT_EQ(result.reason,reason);
        EXPECT_EQ(result.block_preparations,0u);
        EXPECT_EQ(result.state.eta.size(),0);
    };
    rejected(std::log(.5),std::log(.6),"invalid-global-width-interval");
    rejected(std::log(.5),std::numeric_limits<double>::infinity(),"invalid-global-width-interval");
    rejected(std::numeric_limits<double>::quiet_NaN(),std::log(.5),"invalid-global-width-interval");
    rejected(std::nullopt,std::nullopt,"invalid-width-interval");
    rejected(std::numeric_limits<double>::infinity(),std::nullopt,"invalid-width-interval");
}

TEST(JointBcdSearchTest, ProductionBoundedSearchReleasesTheStartingUpperFace)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const double eta_max=std::log(.55);
    const n::Vector initial=n::Vector::Constant(3,eta_max);
    n::BcdSearchPolicy policy;
    policy.core_atoms=4;
    policy.maximum_sweeps=1;
    policy.width_bounds.upper=eta_max;
    const auto result=joint_component_test::SearchBcdFixture(problem,initial,policy);
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const auto & bounded_lm=result.work.bounded_lm;
    EXPECT_GT(bounded_lm.subproblem_solves,0u);
    EXPECT_EQ(bounded_lm.failed_subproblems,0u);
    EXPECT_GT(bounded_lm.active_set_iterations,0u);
    EXPECT_TRUE(std::isfinite(bounded_lm.maximum_subproblem_kkt));
    ASSERT_EQ(result.blocks.size(),1u)<<result.reason;
    ASSERT_EQ(result.state.eta.size(),3);
    EXPECT_LE(result.state.eta.maxCoeff(),eta_max+1e-14);
    EXPECT_GT(bounded_lm.working_set_releases,0u);
    ASSERT_TRUE(result.final_sweep);
    EXPECT_TRUE(result.final_sweep->width_bound_applied);
    auto context=data.context; context.width_bounds.upper=eta_max;
    const auto primary=n::EvaluateStateStreaming(data.domain,data.y,result.state.eta,result.state.beta,context);
    ASSERT_TRUE(primary.valid)<<primary.reason;
    const auto replay=n::CheckIndependentReplay(data.domain,data.y,primary,context);
    ASSERT_TRUE(replay.available && replay.valid)<<replay.reason;
    EXPECT_TRUE(replay.width_bound_applied);
    EXPECT_TRUE(replay.width_bound_feasible);
    EXPECT_DOUBLE_EQ(result.final_sweep->global_eta_gradient_inf_norm,
        primary.gradient.lpNorm<Eigen::Infinity>());
    EXPECT_DOUBLE_EQ(result.final_sweep->projected_eta_gradient_inf_norm,
        replay.independent_width_projected_kkt);
    EXPECT_DOUBLE_EQ(result.final_sweep->stationarity_eta_gradient_inf_norm,
        result.final_sweep->projected_eta_gradient_inf_norm);
    EXPECT_EQ(result.final_sweep->active_width_bound_count,replay.active_width_bounds);
}

TEST(JointBcdSearchTest, AssembledBoundedWidthStationarityUsesIndependentProjectedKkt)
{
    auto problem=PureExclusionChain(3);
    const double eta_max=std::log(.4);
    n::BcdExecutionPolicy policy;
    policy.width_bounds.upper=eta_max;
    const auto fit=n::FitBcdComponentsImpl(problem,std::vector<double>(3,.4),policy);
    const auto stationarity=std::find_if(fit.evidence.begin(),fit.evidence.end(),[](const auto & check) {
        return check.name=="width-stationarity" &&
            check.scope==rhbm_gem::JointEvidenceScope::AssembledGlobal;
    });
    ASSERT_NE(stationarity,fit.evidence.end());
    EXPECT_EQ(stationarity->reason,"independent-bound-aware-projected-width-kkt");
    ASSERT_TRUE(stationarity->value.has_value());
    const auto bound_feasibility=std::find_if(fit.evidence.begin(),fit.evidence.end(),[](const auto & check) {
        return check.name=="width-bound-feasibility" &&
            check.scope==rhbm_gem::JointEvidenceScope::AssembledGlobal;
    });
    ASSERT_NE(bound_feasibility,fit.evidence.end());
    EXPECT_EQ(bound_feasibility->status,rhbm_gem::JointCheckStatus::Passed);
    ASSERT_TRUE(fit.assembled_state.has_value());
    double projected_inf{},raw_inf{};
    bool active_bound{};
    for(std::size_t atom=0;atom<fit.assembled_state->log_tau.size();++atom)
    {
        const double eta=fit.assembled_state->log_tau[atom];
        const double gradient=fit.assembled_state->eta_gradient[atom];
        projected_inf=std::max(projected_inf,std::abs(eta-std::min(eta-gradient,eta_max)));
        raw_inf=std::max(raw_inf,std::abs(gradient));
        active_bound|=eta>=eta_max-1e-12;
    }
    EXPECT_TRUE(active_bound);
    EXPECT_GT(raw_inf,n::PracticalJointConvergenceCriteria.global_eta_gradient);
    EXPECT_NEAR(*stationarity->value,projected_inf,1e-12);
    EXPECT_LE(*stationarity->value,n::PracticalJointConvergenceCriteria.global_eta_gradient);
    EXPECT_EQ(stationarity->status,rhbm_gem::JointCheckStatus::Passed);
}

void CheckMultiBlockBudgetFailure(const std::string & topology)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload(topology,32));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    n::StructuralTopology structural_topology(data.domain,data.context.atom_ids,data.layout);
    const auto partition=structural_topology.BuildCores(16);
    ASSERT_EQ(partition.cores.size(),2u);
    const n::Vector eta=n::Vector::Constant(32,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=16; policy.maximum_sweeps=0;
    policy.width_bounds.upper=std::log(2.2);
    const auto result=joint_component_test::SearchBcdFixture(problem,eta,policy);
    EXPECT_FALSE(result.search_converged);
    EXPECT_EQ(result.reason,"block-sweep-budget");
    EXPECT_FALSE(result.certification);
    EXPECT_EQ(result.certification_attempts,0u);
}
}
TEST(JointBcdSearchTest, SmallSingleBlockFixturesUseExistingEndpointCertification)
{
    CheckSingleBlock("chain",8); CheckSingleBlock("cube",8);
    CheckSingleBlock("chain",32); CheckSingleBlock("cube",32);
}
TEST(JointBcdSearchTest, MultiBlockZeroSweepBudgetCannotCertify)
{
    CheckMultiBlockBudgetFailure("chain"); CheckMultiBlockBudgetFailure("cube");
}
TEST(JointBcdSearchTest, CheapStationarityNeedsCompleteSweepConfirmation)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",8));
    const n::Vector eta=n::Vector::Constant(8,std::log(.55));
    n::BcdSearchPolicy policy; policy.maximum_sweeps=1;
    policy.width_bounds.upper=std::log(2.2);
    std::vector<n::BcdSweepRecord> candidate_sweeps;
    const auto candidate=joint_component_test::SearchBcdFixture(problem,eta,policy,&candidate_sweeps);
    EXPECT_FALSE(candidate.search_converged);
    EXPECT_EQ(candidate.reason,"block-sweep-budget");
    EXPECT_EQ(candidate_sweeps.size(),1u);
    EXPECT_EQ(candidate.first_order_stationarity_sweep,0u);
    EXPECT_EQ(candidate.confirmed_stationarity_sweep,0u);

    policy.maximum_sweeps=30;
    std::vector<n::BcdSweepRecord> confirmed_sweeps;
    const auto confirmed=joint_component_test::SearchBcdFixture(problem,eta,policy,&confirmed_sweeps);
    ASSERT_TRUE(confirmed.search_converged)<<confirmed.reason;
    EXPECT_GT(confirmed.first_order_stationarity_sweep,0u);
    EXPECT_GE(confirmed.confirmed_stationarity_sweep,confirmed.first_order_stationarity_sweep);
    EXPECT_EQ(confirmed.confirmed_stationarity_sweep,confirmed_sweeps.size());
}

TEST(JointBcdSearchTest, EndpointCertificationRetryScheduleIsPreserved)
{
    std::size_t next_retry_sweep{};
    EXPECT_FALSE(n::ShouldAttemptBcdCertification(
        n::BcdStationarityState::CandidateStationary,2,next_retry_sweep));
    EXPECT_TRUE(n::ShouldAttemptBcdCertification(
        n::BcdStationarityState::ConfirmedStationary,2,next_retry_sweep));
    EXPECT_EQ(next_retry_sweep,12u);
    EXPECT_FALSE(n::ShouldAttemptBcdCertification(
        n::BcdStationarityState::ConfirmedStationary,11,next_retry_sweep));
    EXPECT_TRUE(n::ShouldAttemptBcdCertification(
        n::BcdStationarityState::ConfirmedStationary,12,next_retry_sweep));
    EXPECT_EQ(next_retry_sweep,22u);
}

TEST(JointBcdSearchTest, FailedBlockRetriesAfterLaterBlocksUpdateTheNeighborState)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",2));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector initial_eta=n::Vector::Constant(2,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=1; policy.maximum_sweeps=1;
    policy.width_bounds.upper=std::log(2.2); policy.collect_diagnostics=true;
    policy.force_width_failure_for_testing=[](std::size_t block,std::size_t sweep) {
        return block==0 && sweep==0;
    };
    const auto prefix=n::SearchBcdComponent(data.domain,data.layout,data.y,initial_eta,data.context,policy);
    ASSERT_EQ(prefix.sweep_count,1u);
    ASSERT_EQ(prefix.blocks.size(),2u);
    EXPECT_EQ(prefix.blocks.front().status,"retry-pending");
    ASSERT_TRUE(prefix.blocks.back().accepted);
    ASSERT_GT(prefix.state.beta.tail<2>().norm(),0.0);

    policy.maximum_sweeps=6;
    const auto result=n::SearchBcdComponent(data.domain,data.layout,data.y,initial_eta,data.context,policy);
    EXPECT_EQ(result.recovery_attempts,1u);
    EXPECT_EQ(result.recovery_successes,1u);
    EXPECT_TRUE(result.accepted_state_integrity);
    EXPECT_EQ(result.unresolved_failures,0u);
    const auto retried=std::find_if(result.blocks.begin(),result.blocks.end(),[](const auto & block) {
        return block.block==1 && block.sweep==2;
    });
    ASSERT_NE(retried,result.blocks.end());
    EXPECT_TRUE(retried->recovery_retry);
    EXPECT_EQ(retried->recovery_attempt,1u);
    EXPECT_TRUE(retried->accepted);
    EXPECT_TRUE(retried->recovery_success);
    EXPECT_TRUE(BitwiseEqual(retried->objective_before,prefix.state.objective));
    EXPECT_LE(retried->local_global_delta_error,retried->objective_replay_enclosure);
    const auto replay=b::Replay(*data.input,data.layout,data.y,
        result.state.eta,result.state.beta,data.context.scale);
    EXPECT_TRUE(BitwiseEqual(result.state.prediction,replay.prediction));
    EXPECT_TRUE(BitwiseEqual(result.state.residual,replay.residual));
    EXPECT_LE(std::abs(result.state.objective-replay.objective),
        n::BlockObjectiveReplayEnclosure(replay.objective));
    EXPECT_GT(result.work.incremental_objective_evaluations,0u);
}

TEST(JointBcdSearchTest, ExhaustedBlockRecoveryLeavesTheLastAcceptedComponentStateUntouched)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",2));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector initial_eta=n::Vector::Constant(2,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=1; policy.maximum_sweeps=1;
    policy.width_bounds.upper=std::log(2.2);
    policy.force_width_failure_for_testing=[](std::size_t block,std::size_t) {return block==0;};
    const auto prefix=n::SearchBcdComponent(data.domain,data.layout,data.y,initial_eta,data.context,policy);
    ASSERT_EQ(prefix.sweep_count,1u);
    ASSERT_GT(prefix.state.beta.norm(),0.0);
    policy.maximum_sweeps=6;
    const auto previous_level=Logger::GetLogLevel();
    Logger::SetLogLevel(LogLevel::Warning);
    testing::internal::CaptureStderr();
    const auto result=n::SearchBcdComponent(data.domain,data.layout,data.y,
        initial_eta,data.context,policy);
    const auto warnings=testing::internal::GetCapturedStderr();
    Logger::SetLogLevel(previous_level);
    for(const auto * key:{" ac_free_design_rank="," ac_linear_solve_count=",
        " ac_working_set_releases="," ac_scaled_projected_kkt="})
        EXPECT_NE(warnings.find(key),std::string::npos)<<key;
    for(const auto * key:{" linear_rank="," linear_solve_count=",
        " active_set_releases="," scaled_projected_kkt="})
        EXPECT_EQ(warnings.find(key),std::string::npos)<<key;
    EXPECT_FALSE(result.search_converged);
    EXPECT_EQ(result.reason,"block-recovery-exhausted");
    EXPECT_EQ(result.recovery_attempts,1u);
    EXPECT_EQ(result.recovery_successes,0u);
    EXPECT_FALSE(result.accepted_state_integrity);
    EXPECT_GT(result.unresolved_failures,0u);
    EXPECT_EQ(result.sweep_count,1u);
    EXPECT_EQ(result.first_order_stationarity_sweep,0u);
    EXPECT_TRUE(BitwiseEqual(result.state,prefix.state));
    const auto replay=b::Replay(*data.input,data.layout,data.y,
        result.state.eta,result.state.beta,data.context.scale);
    EXPECT_LE(std::abs(result.state.objective-replay.objective),
        n::BlockObjectiveReplayEnclosure(replay.objective));
    EXPECT_FALSE(result.certification.has_value());
}

TEST(JointBcdSearchTest, SearchResultAndIndependentCertificationStaySeparate)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",32));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector initial_eta=n::Vector::Constant(32,std::log(.55));
    const n::Domain domain=data.domain;
    const auto context=data.context;
    n::BcdSearchPolicy quiet_policy; quiet_policy.core_atoms=16; quiet_policy.maximum_sweeps=3;
    quiet_policy.width_bounds.upper=std::log(2.2);
    const auto quiet=n::SearchBcdComponent(domain,data.layout,data.y,initial_eta,context,quiet_policy);
    auto diagnostic_policy=quiet_policy; diagnostic_policy.collect_diagnostics=true;
    const auto diagnostic=n::SearchBcdComponent(domain,data.layout,data.y,initial_eta,context,diagnostic_policy);
    const auto quiet_state=quiet.state;
    const auto quiet_certification=n::CertifyBcdEndpoint(domain,data.y,quiet.state,context);
    const auto diagnostic_certification=n::CertifyBcdEndpoint(domain,data.y,diagnostic.state,context);
    const auto resource_limited=n::CertifyBcdEndpoint(domain,data.y,quiet.state,context,
        n::JointMemoryPlanningBudgetBytes+1);

    EXPECT_TRUE(quiet.blocks.empty());
    EXPECT_FALSE(diagnostic.blocks.empty());
    ASSERT_TRUE(diagnostic.final_sweep);
    ASSERT_TRUE(quiet.final_sweep.has_value());
    EXPECT_EQ(quiet.sweep_count,diagnostic.sweep_count);
    EXPECT_EQ(quiet.total_block_solves,diagnostic.total_block_solves);
    EXPECT_EQ(quiet.total_profile_evaluations,diagnostic.total_profile_evaluations);
    EXPECT_EQ(quiet.block_preparations,2u);
    EXPECT_EQ(quiet.domain_preparations,quiet.block_preparations);
    EXPECT_EQ(quiet.mapping_preparations,quiet.block_preparations);
    EXPECT_EQ(diagnostic.block_preparations,quiet.block_preparations);
    EXPECT_EQ(quiet.reason,diagnostic.reason);
    EXPECT_EQ(quiet.search_converged,diagnostic.search_converged);
    EXPECT_EQ(quiet_certification.verified(),diagnostic_certification.verified());
    EXPECT_TRUE((quiet.state.eta.array()==quiet_state.eta.array()).all());
    EXPECT_TRUE((quiet.state.beta.array()==quiet_state.beta.array()).all());
    EXPECT_TRUE((quiet.state.eta.array()==diagnostic.state.eta.array()).all());
    EXPECT_TRUE((quiet.state.beta.array()==diagnostic.state.beta.array()).all());
    EXPECT_DOUBLE_EQ(quiet.state.objective,diagnostic.state.objective);
    EXPECT_DOUBLE_EQ(quiet.final_sweep->global_ac_kkt,diagnostic.final_sweep->global_ac_kkt);
    EXPECT_DOUBLE_EQ(quiet.final_sweep->global_eta_gradient_inf_norm,
        diagnostic.final_sweep->global_eta_gradient_inf_norm);
    EXPECT_TRUE(resource_limited.resource_limited());
    EXPECT_EQ(resource_limited.verification_memory_estimate.status,n::MemoryStatus::Reject);
    EXPECT_EQ(resource_limited.resource_limit_reason(),
        "resource-limit:endpoint-verification:estimated-peak-exceeds-budget");
    EXPECT_TRUE((quiet_certification.assessment.primary.eta.array()==
        diagnostic_certification.assessment.primary.eta.array()).all());
    EXPECT_TRUE((quiet_certification.assessment.primary.eta.array()==quiet.state.eta.array()).all());
    EXPECT_TRUE((quiet_certification.assessment.primary.beta.array()==quiet.state.beta.array()).all());
}

TEST(JointBcdSearchTest, ReplayStructureFollowsComponentLocalRows)
{
    rhbm_gem::core::JointProblemInput input;
    input.atom_ids={"a","b"};
    input.row_ids={"r0","r1","r2","r3","r4","r5","r6","r7","r8","r9","constant"};
    input.observations.resize(11);
    input.support.resize(2);
    const std::vector<double> squares{0.0,.25,1.0,2.25,4.0};
    for(std::size_t k=0;k<squares.size();++k)
        for(std::size_t atom=0;atom<2;++atom)
        {
            const auto row=2*k+atom;
            input.support[atom].push_back({row,squares[k]});
            const auto basis=n::EvaluateKernel(squares[k],.6,2.5);
            input.observations[row]=(atom==0 ? 1.3 : 2.1)*basis.gaussian+
                (atom==0 ? .1 : -.2)*basis.charge;
        }
    input.observations.back()=.4;

    const JointProblem problem(std::move(input));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    ASSERT_EQ(data.partition.components.size(),2u);
    EXPECT_EQ(data.partition.components[0].rows,(n::Indices{0,2,4,6,8}));
    EXPECT_EQ(data.partition.components[1].rows,(n::Indices{1,3,5,7,9}));
    EXPECT_EQ(data.partition.constant_rows,(n::Indices{10}));

    const auto fit=joint_component_test::matched::joint_component::FitBoundedJointComponentsForTesting(
        problem,{.55,.55},2.2);
    ASSERT_EQ(fit.components.size(),2u);
    for(const auto & component:fit.components)
    {
        ASSERT_TRUE(component.candidate_diagnostic) << component.stop_reason;
        EXPECT_EQ(component.candidate_diagnostic->endpoint_verification_status,
            rhbm_gem::JointCheckStatus::Passed);
        ASSERT_TRUE(component.state) << component.stop_reason;
    }
}

TEST(JointBcdSearchTest, EmptyOrInvalidReplayRowMappingCannotAcceptState)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",2));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector eta=n::Vector::Constant(2,std::log(.55));
    auto check_invalid=[&](const rhbm_gem::JointParameterLayout & layout) {
        n::BcdSearchPolicy policy; policy.width_bounds.upper=std::log(2.2);
        const auto result=n::SearchBcdComponent(data.domain,layout,data.y,eta,data.context,policy);
        EXPECT_EQ(result.reason,"block-invalid-partition");
        EXPECT_EQ(result.state.eta.size(),0);
        EXPECT_FALSE(result.search_converged);
    };
    auto empty_layout=data.layout;
    empty_layout.informative_rows.clear();
    check_invalid(empty_layout);
    auto invalid_layout=data.layout;
    invalid_layout.informative_rows.front()=static_cast<std::size_t>(data.domain.rows);
    check_invalid(invalid_layout);
}

TEST(JointBcdSearchTest, BcdAcceptsAtMostOneTrustedLocalUpdatePerBlockVisit)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",32));
    const n::Vector eta=n::Vector::Constant(32,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=16; policy.maximum_sweeps=2;
    policy.width_bounds.upper=std::log(2.2);
    const auto result=joint_component_test::SearchBcdFixture(problem,eta,policy);
    ASSERT_FALSE(result.blocks.empty());
    for(const auto & block:result.blocks)
    {
        EXPECT_LE(block.accepted_updates,1);
    }
}

TEST(JointBcdSearchTest, KktStationarityCriteriaHaveInclusiveFiniteBoundaries)
{
    const auto & strict=n::StrictJointConvergenceCriteria;
    const auto & practical=n::PracticalJointConvergenceCriteria;
    EXPECT_TRUE(n::IsValidJointConvergenceCriteria(strict));
    EXPECT_TRUE(n::IsValidJointConvergenceCriteria(practical));

    EXPECT_EQ(n::ClassifyBcdStationarity(5e-8,0,true,strict),
        n::BcdStationarityState::NotStationary);
    EXPECT_EQ(n::ClassifyBcdStationarity(5e-8,0,true,practical),
        n::BcdStationarityState::ConfirmedStationary);
    EXPECT_EQ(n::ClassifyBcdStationarity(0,5e-10,true,strict),
        n::BcdStationarityState::NotStationary);
    EXPECT_EQ(n::ClassifyBcdStationarity(0,5e-10,true,practical),
        n::BcdStationarityState::ConfirmedStationary);
    EXPECT_EQ(n::ClassifyBcdStationarity(practical.global_ac_kkt,0,false,practical),
        n::BcdStationarityState::CandidateStationary);
    EXPECT_EQ(n::ClassifyBcdStationarity(practical.global_ac_kkt,0,true,practical),
        n::BcdStationarityState::ConfirmedStationary);
    EXPECT_EQ(n::ClassifyBcdStationarity(
        std::nextafter(practical.global_ac_kkt,0.0),0,true,practical),
        n::BcdStationarityState::ConfirmedStationary);
    EXPECT_EQ(n::ClassifyBcdStationarity(
        std::nextafter(practical.global_ac_kkt,std::numeric_limits<double>::infinity()),0,true,practical),
        n::BcdStationarityState::NotStationary);
    EXPECT_EQ(n::ClassifyBcdStationarity(0,practical.global_eta_gradient,true,practical),
        n::BcdStationarityState::ConfirmedStationary);
    EXPECT_EQ(n::ClassifyBcdStationarity(0,
        std::nextafter(practical.global_eta_gradient,0.0),true,practical),
        n::BcdStationarityState::ConfirmedStationary);
    EXPECT_EQ(n::ClassifyBcdStationarity(0,
        std::nextafter(practical.global_eta_gradient,std::numeric_limits<double>::infinity()),true,practical),
        n::BcdStationarityState::NotStationary);

    const double nan=std::numeric_limits<double>::quiet_NaN();
    const double infinity=std::numeric_limits<double>::infinity();
    EXPECT_EQ(n::ClassifyBcdStationarity(nan,0,true,practical),
        n::BcdStationarityState::NotStationary);
    EXPECT_EQ(n::ClassifyBcdStationarity(0,infinity,true,practical),
        n::BcdStationarityState::NotStationary);
    EXPECT_EQ(n::ClassifyBcdStationarity(-1,0,true,practical),
        n::BcdStationarityState::NotStationary);
    EXPECT_EQ(n::ClassifyBcdStationarity(0,-1,true,practical),
        n::BcdStationarityState::NotStationary);

    auto invalid=practical; invalid.global_ac_kkt=nan;
    EXPECT_FALSE(n::IsValidJointConvergenceCriteria(invalid));
    EXPECT_EQ(n::ClassifyBcdStationarity(0,0,true,invalid),
        n::BcdStationarityState::NotStationary);
    invalid=practical; invalid.global_eta_gradient=infinity;
    EXPECT_FALSE(n::IsValidJointConvergenceCriteria(invalid));
}
TEST(JointBcdSearchTest, PracticalCriteriaDoNotQualifySweepsWithFailedBlocks)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",2));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector initial_eta=n::Vector::Constant(2,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=1; policy.maximum_sweeps=6;
    policy.convergence_criteria=n::PracticalJointConvergenceCriteria;
    policy.width_bounds.upper=std::log(2.2);
    policy.collect_diagnostics=true;
    auto context=data.context;
    context.profile_budget=0;
    const auto result=n::SearchBcdComponent(data.domain,data.layout,data.y,
        initial_eta,context,policy);
    ASSERT_FALSE(result.blocks.empty());
    ASSERT_TRUE(result.blocks.front().failure_diagnostics);
    const auto & failure=*result.blocks.front().failure_diagnostics;
    EXPECT_FALSE(failure.initial_profile_valid);
    EXPECT_FALSE(failure.initial_profile_trusted);
    EXPECT_EQ(result.total_profile_evaluations,0u);
    EXPECT_EQ(result.work.bounded_lm.failed_subproblems,0u);
    EXPECT_FALSE(result.search_converged);
    EXPECT_EQ(result.reason,"block-recovery-exhausted");
    EXPECT_EQ(result.first_order_stationarity_sweep,0u);
    EXPECT_EQ(result.confirmed_stationarity_sweep,0u);
    EXPECT_FALSE(result.certification.has_value());
}
TEST(JointBcdSearchTest, ProductionSearchDefaultsToValidatedPracticalCriteria)
{
    const auto production=n::PracticalJointConvergenceCriteria;
    EXPECT_DOUBLE_EQ(production.global_ac_kkt,n::PracticalJointConvergenceCriteria.global_ac_kkt);
    EXPECT_DOUBLE_EQ(production.global_eta_gradient,n::PracticalJointConvergenceCriteria.global_eta_gradient);
    const auto local=n::BcdSearchPolicy{}.convergence_criteria;
    EXPECT_DOUBLE_EQ(local.global_ac_kkt,n::StrictJointConvergenceCriteria.global_ac_kkt);
    EXPECT_DOUBLE_EQ(local.global_eta_gradient,n::StrictJointConvergenceCriteria.global_eta_gradient);
}

TEST(JointBcdSearchTest, KktOnlyConvergenceConfirmsAcrossCompleteSweepsAndCertifies)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",3));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector eta=n::Vector::Constant(3,std::log(.55));
    n::BcdSearchPolicy policy;
    policy.core_atoms=12;
    policy.convergence_criteria=n::PracticalJointConvergenceCriteria;
    policy.width_bounds.upper=std::log(2.2);

    const auto result=n::SearchBcdComponent(data.domain,data.layout,data.y,eta,data.context,policy);
    ASSERT_TRUE(result.search_converged)<<result.reason;
    ASSERT_TRUE(result.final_sweep);
    EXPECT_EQ(result.first_order_stationarity_sweep,3u);
    EXPECT_EQ(result.confirmed_stationarity_sweep,3u);
    EXPECT_EQ(result.certification_sweep,3u);
    EXPECT_EQ(result.sweep_count,3u);
    EXPECT_GE(result.first_order_stationarity_sweep,2u);
    EXPECT_GE(result.confirmed_stationarity_sweep,2u);
    EXPECT_LE(result.final_sweep->global_ac_kkt,policy.convergence_criteria.global_ac_kkt);
    EXPECT_LE(result.final_sweep->stationarity_eta_gradient_inf_norm,
        policy.convergence_criteria.global_eta_gradient);
    EXPECT_EQ(result.final_sweep->block_solves-result.final_sweep->accepted_blocks-
        result.final_sweep->unchanged_blocks,0u);
    ASSERT_TRUE(result.certification);
    EXPECT_TRUE(result.certification->qualified());
    EXPECT_TRUE(result.certification->assessment.independent_replay.passed);
    EXPECT_EQ(result.certification_attempts,1u);
}

TEST(JointBcdSearchTest, BudgetExhaustionPreservesCandidateWithoutInventingTrustedState)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",8));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector eta=n::Vector::Constant(8,std::log(.55));
    n::BcdSearchPolicy policy; policy.maximum_sweeps=1;
    policy.width_bounds.upper=std::log(2.2);
    const auto result=n::SearchBcdComponent(data.domain,data.layout,data.y,eta,data.context,policy);
    EXPECT_FALSE(result.search_converged);
    EXPECT_EQ(result.reason,"block-sweep-budget");
    EXPECT_EQ(result.sweep_count,1u);
    EXPECT_EQ(result.state.eta.size(),eta.size());
    EXPECT_EQ(result.state.beta.size(),2*eta.size());
    EXPECT_TRUE(result.state.eta.allFinite());
    EXPECT_TRUE(result.state.beta.allFinite());
    EXPECT_TRUE(std::isfinite(result.state.objective));
    ASSERT_TRUE(result.certification.has_value());
    EXPECT_EQ(result.certification->qualified(),
        result.certification->verified() && result.certification->assessment.numerical_qualified);
    if(result.certification->qualified())
        EXPECT_TRUE(result.certification->assessment.independent_replay.passed);
    const auto replay=b::Replay(*data.input,data.layout,data.y,
        result.state.eta,result.state.beta,data.context.scale);
    EXPECT_LE(std::abs(result.state.objective-replay.objective),
        n::BlockObjectiveReplayEnclosure(replay.objective));
}

TEST(JointBcdSearchTest, TrustedInitialProfileCannotCompleteFailedWidthRecovery)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",2));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    auto context=data.context; context.force_width_subproblem_failure_for_testing=true;
    n::BcdSearchPolicy policy; policy.core_atoms=1; policy.maximum_sweeps=6;
    policy.width_bounds.upper=std::log(2.2); policy.collect_diagnostics=true;
    const auto result=n::SearchBcdComponent(data.domain,data.layout,data.y,
        n::Vector::Constant(2,std::log(.55)),context,policy);
    EXPECT_EQ(result.reason,"block-recovery-exhausted");
    EXPECT_FALSE(result.accepted_state_integrity);
    EXPECT_GT(result.unresolved_failures,0u);
    EXPECT_GT(result.recovery_attempts,0u);
    EXPECT_EQ(result.recovery_successes,0u);
    EXPECT_GT(result.work.bounded_lm.failed_subproblems,0u);
    ASSERT_FALSE(result.blocks.empty());
    ASSERT_TRUE(result.blocks.front().failure_diagnostics);
    EXPECT_TRUE(result.blocks.front().failure_diagnostics->initial_profile_trusted);
    EXPECT_EQ(result.blocks.front().accepted_updates,0);
}

TEST(JointBcdSearchTest, WidthFailureIsScopedToOneBlockVisit)
{
    JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",2));
    const auto & data=rhbm_gem::core::JointProblemAccess::Get(problem);
    const n::Vector initial_eta=n::Vector::Constant(2,std::log(.55));
    n::BcdSearchPolicy policy; policy.core_atoms=1; policy.maximum_sweeps=2;
    policy.width_bounds.upper=std::log(2.2); policy.collect_diagnostics=true;
    std::size_t injected{},normal_retry{};
    policy.force_width_failure_for_testing=[&](std::size_t block,std::size_t sweep) {
        if(block==0 && sweep==0) {++injected; return true;}
        if(block==0 && sweep==1) ++normal_retry;
        return false;
    };
    const auto result=n::SearchBcdComponent(data.domain,data.layout,data.y,
        initial_eta,data.context,policy);
    EXPECT_EQ(injected,1u); EXPECT_EQ(normal_retry,1u);
    ASSERT_GE(result.blocks.size(),3u);
    const auto & failed=result.blocks.front();
    EXPECT_EQ(failed.status,"retry-pending");
    EXPECT_FALSE(failed.accepted);
    ASSERT_TRUE(failed.failure_diagnostics);
    EXPECT_TRUE(failed.failure_diagnostics->initial_profile_valid);
    EXPECT_TRUE(failed.failure_diagnostics->initial_profile_trusted);
    EXPECT_EQ(failed.failure_diagnostics->local_search_stop_reason,
        "bounded-subproblem:injected-width-subproblem-failure");
    const auto & retry=result.blocks[2];
    EXPECT_EQ(retry.sweep,2u); EXPECT_EQ(retry.block,1u);
    EXPECT_TRUE(retry.recovery_retry); EXPECT_TRUE(retry.recovery_success);
    EXPECT_EQ(retry.recovery_attempt,1u);
    EXPECT_TRUE(retry.accepted); EXPECT_GT(retry.accepted_updates,0);
    EXPECT_EQ(result.recovery_attempts,1u); EXPECT_EQ(result.recovery_successes,1u);
    EXPECT_EQ(result.unresolved_failures,0u); EXPECT_TRUE(result.accepted_state_integrity);
    EXPECT_EQ(result.work.bounded_lm.failed_subproblems,1u);
    EXPECT_GT(result.work.bounded_lm.subproblem_solves,1u);
    policy.maximum_sweeps=1;
    const auto prefix=n::SearchBcdComponent(data.domain,data.layout,data.y,initial_eta,data.context,policy);
    ASSERT_EQ(prefix.blocks.size(),2u);
    EXPECT_EQ(prefix.blocks.front().status,"retry-pending");
    EXPECT_TRUE(prefix.blocks.back().accepted);
    EXPECT_TRUE(BitwiseEqual(prefix.state.eta(0),initial_eta(0)));
    EXPECT_TRUE(prefix.state.beta.head<2>().isZero(0));
    const auto replay=b::Replay(*data.input,data.layout,data.y,
        prefix.state.eta,prefix.state.beta,data.context.scale);
    EXPECT_TRUE(BitwiseEqual(prefix.state.prediction,replay.prediction));
    EXPECT_TRUE(BitwiseEqual(prefix.state.residual,replay.residual));
    EXPECT_LE(std::abs(prefix.state.objective-replay.objective),
        n::BlockObjectiveReplayEnclosure(replay.objective));
}

#include <gtest/gtest.h>
#include "core/estimator/joint_component/GaussSeidelBcd.hpp"
#include "core/estimator/joint_component/LocalConditioning.hpp"
#include "core/estimator/joint_component/Problem.hpp"
#include "core/estimator/joint_component/TargetEvidence.hpp"
#include "core/estimator/joint_component/TiledDerivative.hpp"
#include "support/JointSyntheticWorkload.hpp"
#include "support/JointTestContext.hpp"
#include <cmath>
#include <limits>

namespace {
namespace c=rhbm_gem::core;
namespace n=c::joint_component;
namespace tc=joint_component_test::matched::joint_component;

n::LocalConditioningAssessment Assess(const n::Domain & domain,n::VectorRef y,const n::Vector & eta,
    const n::Vector & beta,const n::EvaluationContext & context)
{
    return n::AssessBcdLocalConditioning(domain,y,eta,beta,context,"test/block-1");
}

TEST(JointLocalConditioningTest, FullRankBlockUsesCompleteProfileDerivative)
{
    n::Domain domain(6,{{{0,0.0},{1,.25},{2,1.0},{3,2.25},{4,4.0},{5,6.25}}});
    n::Vector y(6); y<<.8,-.2,.5,1.1,-.6,.3;
    auto context=tc::MakeContext(y,1);
    n::Vector eta(1),beta(2); eta<<std::log(.8); beta<<1.2,.3;
    const auto result=Assess(domain,y,eta,beta,context);
    ASSERT_EQ(result.evidence.status,"assessed");
    EXPECT_EQ(result.evidence.free_ac_columns,2u);
    ASSERT_TRUE(result.evidence.free_ac_rank);
    EXPECT_EQ(*result.evidence.free_ac_rank,2u);
    ASSERT_TRUE(result.evidence.free_ac_condition);
    EXPECT_TRUE(std::isfinite(*result.evidence.free_ac_condition));
    EXPECT_EQ(result.evidence.free_ac_status,"full-rank");
    EXPECT_GT(*result.evidence.free_ac_rank_threshold,0.0);
    EXPECT_TRUE(result.evidence.free_ac_threshold_sensitive.has_value());
    EXPECT_TRUE(std::isfinite(*result.evidence.projected_width_sigma_min));
    EXPECT_TRUE(std::isfinite(*result.evidence.profile_sigma_max));
    EXPECT_EQ(result.evidence.conditioning_classification,"WellConditioned");
    ASSERT_TRUE(result.evidence.projected_width_rank);
    EXPECT_EQ(*result.evidence.projected_width_rank,1u);
    ASSERT_TRUE(result.evidence.projected_width_condition);
    ASSERT_TRUE(result.evidence.profile_condition);
    EXPECT_EQ(result.evidence.profile_rank,1u);

    const auto state=n::EvaluateState(domain,y,eta,beta,context);
    ASSERT_TRUE(state.valid);
    const auto width_kkt=n::ProfileGradientInfinityNorm(state,context);
    ASSERT_TRUE(result.evidence.local_ac_projected_kkt);
    ASSERT_TRUE(result.evidence.local_projected_width_kkt);
    ASSERT_TRUE(width_kkt);
    EXPECT_DOUBLE_EQ(*result.evidence.local_ac_projected_kkt,state.certificate.projected_kkt);
    EXPECT_DOUBLE_EQ(*result.evidence.local_projected_width_kkt,*width_kkt);
    const auto complete=n::PrepareDerivative(state,context.scale,&context);
    const auto projected=n::PrepareProjectedWidthDerivative(state,context.scale,&context);
    ASSERT_TRUE(complete.valid); ASSERT_TRUE(projected.valid);
    EXPECT_GT(complete.correction.norm(),1e-12);
    n::Matrix raw_tile,width_component,profile_jacobian;
    complete.Rows(0,domain.rows,raw_tile,width_component,profile_jacobian);
    EXPECT_GT((width_component-profile_jacobian).norm(),1e-12);
    EXPECT_GT(result.evidence.workspace_peak_memory_estimate_bytes.value_or(0u),0u);
}

TEST(JointLocalConditioningTest, ExactSingularityIsReportedWithoutInventingAConditionNumber)
{
    const std::vector<std::vector<n::Support>> supports{
        {{0,0.0},{1,.5},{2,1.0},{3,1.5},{4,2.0}},
        {{0,0.0},{1,.5},{2,1.0},{3,1.5},{4,2.0}}};
    n::Domain domain(5,supports);
    n::Vector y=n::Vector::Zero(5),eta=n::Vector::Constant(2,std::log(.7)),beta(4);
    beta<<1.0,.2,1.4,-.1;
    auto context=tc::MakeContext(y,2);
    const auto result=Assess(domain,y,eta,beta,context);
    ASSERT_EQ(result.evidence.status,"partial");
    ASSERT_TRUE(result.evidence.free_ac_rank);
    EXPECT_LT(*result.evidence.free_ac_rank,result.evidence.free_ac_columns);
    EXPECT_FALSE(result.evidence.free_ac_condition);
    EXPECT_EQ(result.evidence.free_ac_status,"rank-deficient");
    EXPECT_EQ(result.evidence.conditioning_classification,"Singular");
    EXPECT_NE(result.evidence.profile_status,"full-rank");

    // Projection removes the charge derivative. The remaining columns are
    // proportional up to roundoff, so the second singular value straddles the cutoff.
    const auto & e=result.evidence;
    ASSERT_TRUE(e.projected_width_sigma_min && e.projected_width_sigma_max);
    const double threshold=5*std::numeric_limits<double>::epsilon()*e.projected_width_sigma_max.value();
    EXPECT_EQ(e.projected_width_rank_threshold,threshold);
    EXPECT_TRUE(e.projected_width_threshold_sensitive.value_or(false));
    const bool full_rank=*e.projected_width_sigma_min>threshold;
    EXPECT_EQ(e.projected_width_rank,full_rank ? 2u : 1u);
    EXPECT_EQ(e.projected_width_condition.has_value(),full_rank);

    beta<<1.,.2,1.,.2;
    const auto identical=Assess(domain,y,eta,beta,context);
    EXPECT_EQ(identical.evidence.projected_width_rank,1u);
    EXPECT_FALSE(identical.evidence.projected_width_condition);
}

TEST(JointLocalConditioningTest, FullRankButIllConditionedBlockIsClassifiedSeparately)
{
    constexpr double offset=1e-8;
    n::Domain domain(5,{{{0,.1},{1,.5},{2,1.0},{3,1.5},{4,2.0}},
        {{0,.1+offset},{1,.5-offset},{2,1.0+offset},{3,1.5-offset},{4,2.0+offset}}});
    n::Vector y=n::Vector::Zero(5),eta=n::Vector::Constant(2,std::log(.7)),beta(4);
    beta<<1.0,.2,1.4,-.1;
    auto context=tc::MakeContext(y,2);
    const auto result=Assess(domain,y,eta,beta,context);
    ASSERT_TRUE(result.evidence.free_ac_rank);
    ASSERT_TRUE(result.evidence.free_ac_condition);
    EXPECT_EQ(*result.evidence.free_ac_rank,result.evidence.free_ac_columns);
    EXPECT_GT(*result.evidence.free_ac_condition,1e7);
    EXPECT_GE(*result.evidence.free_ac_condition*std::numeric_limits<double>::epsilon(),
        n::LocalConditioningRoundoffAmplificationWarning);
    EXPECT_EQ(result.evidence.free_ac_status,"full-rank");
    EXPECT_EQ(result.evidence.free_ac_conditioning,"IllConditioned");
    EXPECT_EQ(result.evidence.conditioning_classification,"IllConditioned");
}

TEST(JointLocalConditioningTest, IllConditioningWarnsOnPointQualityWithoutChangingConvergence)
{
    rhbm_gem::core::JointProblemInput input;
    input.atom_ids={"a","b"}; input.row_ids={"0","1","2","3","4"};
    input.observations.assign(5,0.0);
    input.support={{{0,.1},{1,.5},{2,1.0},{3,1.5},{4,2.0}},
        {{0,.1+1e-8},{1,.5-1e-8},{2,1.0+1e-8},{3,1.5-1e-8},{4,2.0+1e-8}}};
    input.selection_domain.emplace(); input.selection_domain->output_indices={0,1};
    const rhbm_gem::core::JointProblem problem(std::move(input));
    rhbm_gem::JointState state; state.ac={1.0,.2,1.4,-.1}; state.tau={.7,.7};
    state.log_tau={std::log(.7),std::log(.7)}; state.eta_gradient={0.,0.}; state.objective=0.;
    rhbm_gem::JointBlockConditioning conditioning; conditioning.block_id="component/block-1";
    conditioning.status="assessed"; conditioning.core_atoms={0,1};
    conditioning.conditioning_classification="IllConditioned";
    const auto evidence=n::AssessTargetPointState(problem,problem.ParameterLayout(),state,
        rhbm_gem::JointCheckStatus::Passed,{conditioning},rhbm_gem::JointEvidenceScope::AssembledGlobal,5);
    ASSERT_EQ(evidence.point_atoms.size(),2u);
    EXPECT_EQ(evidence.point_atoms[0].local_conditioning,"Warning");
    EXPECT_EQ(evidence.point_atoms[0].point_quality,"Warning");
    EXPECT_EQ(n::TargetConvergence(evidence,true),rhbm_gem::JointCheckStatus::Passed);
}

TEST(JointLocalConditioningTest, ActiveAmplitudeBoundaryIsKeptAsConditionalEvidence)
{
    n::Domain domain(5,{{{0,0.0},{1,.5},{2,1.0},{3,1.5},{4,2.0}}});
    n::Vector y=n::Vector::Zero(5),eta(1),beta(2); eta<<std::log(.7); beta<<0.,.2;
    auto context=tc::MakeContext(y,1);
    const auto result=Assess(domain,y,eta,beta,context);
    ASSERT_EQ(result.evidence.status,"assessed");
    EXPECT_EQ(result.evidence.active_amplitude_count,1u);
    EXPECT_EQ(result.evidence.free_ac_columns,1u);
    EXPECT_EQ(result.evidence.profile_status,"active-set-boundary");
    EXPECT_EQ(result.evidence.profile_reason,"profile-derivative-may-switch-active-face");
    EXPECT_EQ(result.evidence.projected_width_status,"active-face-full-rank");
    EXPECT_EQ(result.evidence.profile_conditioning,"ActiveFace");
    EXPECT_EQ(result.evidence.conditioning_classification,"ActiveFace");
}

TEST(JointLocalConditioningTest, ZeroAmplitudeWidthInformationDependsOnCharge)
{
    n::Domain domain(6,{{{0,0.0},{1,.25},{2,1.0},{3,2.25},{4,4.0},{5,6.25}}});
    const n::Vector eta=n::Vector::Constant(1,std::log(.7));
    for(double charge:{0.0,.2})
    {
        n::Vector beta(2); beta<<0.0,charge;
        n::Vector y(6);
        for(const auto & support:domain.atoms[0])
            y(support.row)=charge*n::EvaluateKernel(support.square,.7,2.5).charge;
        auto context=tc::MakeContext(y,1); context.width_bounds.upper=std::log(2.2);
        const auto state=n::EvaluateState(domain,y,eta,beta,context);
        ASSERT_TRUE(state.valid); EXPECT_TRUE(state.certificate.kkt_passed);
        EXPECT_LE(*n::ProfileGradientInfinityNorm(state,context),1e-9);
        const auto prepared=n::PrepareProjectedWidthDerivative(state,context.scale,&context);
        const auto projected=n::ReduceProjectedWidthDerivative(prepared);
        ASSERT_TRUE(prepared.valid); ASSERT_TRUE(projected.valid);
        const auto conditioning=Assess(domain,y,eta,beta,context).evidence;
        EXPECT_EQ(conditioning.active_amplitude_count,1u);
        EXPECT_EQ(conditioning.profile_status,"active-set-boundary");
        if(charge==0)
        {
            EXPECT_EQ(prepared.raw.norm(),0.0);
            EXPECT_EQ(projected.projected_norms(0),0.0);
            EXPECT_EQ(conditioning.conditioning_classification,"Singular");
        }
        else
        {
            EXPECT_GT(prepared.raw.norm(),.01);
            EXPECT_GT(projected.projected_norms(0),.001);
            EXPECT_EQ(conditioning.projected_width_rank,1u);
            EXPECT_EQ(conditioning.conditioning_classification,"ActiveFace");
        }
        auto varied=eta; varied(0)+=std::log(1.25);
        const auto profiled=n::EvaluateProfile(domain,y,varied,&context);
        ASSERT_TRUE(profiled.valid); EXPECT_TRUE(profiled.certificate.feasible);
        const n::Vector prediction=profiled.x*profiled.beta;
        if(charge==0) EXPECT_EQ(prediction.norm(),0.0);
        else EXPECT_GT((prediction-y).norm(),1e-4);
    }
}

TEST(JointLocalConditioningTest, NormalizedConditioningDoesNotMeasureAbsoluteWidthInformation)
{
    n::Domain domain(6,{{{0,0.0},{1,.25},{2,1.0},{3,2.25},{4,4.0},{5,6.25}}});
    const n::Vector eta=n::Vector::Constant(1,std::log(.8));
    double reference{};
    for(double scale:{1.0,1e-12})
    {
        n::Vector beta(2); beta<<1.2*scale,.3*scale;
        n::Vector y(6);
        for(const auto & s:domain.atoms[0])
        {
            const auto kernel=n::EvaluateKernel(s.square,.8,2.5);
            y(s.row)=beta(0)*kernel.gaussian+beta(1)*kernel.charge;
        }
        auto context=tc::MakeContext(y,1);
        const auto conditioning=Assess(domain,y,eta,beta,context).evidence;
        EXPECT_EQ(conditioning.conditioning_classification,"WellConditioned");
        ASSERT_EQ(conditioning.projected_width_column_norms.size(),1u);
        const auto norm=conditioning.projected_width_column_norms.front();
        if(scale==1) reference=norm;
        else EXPECT_LT(norm,reference*1e-10);
    }
}

TEST(JointLocalConditioningTest, ZeroSupportAndNonfiniteInputAreUnavailable)
{
    n::Vector empty_y(0); auto empty_context=tc::MakeContext(empty_y,1);
    n::Domain empty_domain(0,{{}});
    n::Vector eta(1),beta(2); eta<<0.; beta<<1.,.2;
    const auto empty=Assess(empty_domain,empty_y,eta,beta,empty_context);
    EXPECT_EQ(empty.evidence.status,"unavailable");
    EXPECT_EQ(empty.evidence.reason,"zero-support");

    n::Domain domain(5,{{{0,0.0},{1,.5},{2,1.0},{3,1.5},{4,2.0}}});
    n::Vector y=n::Vector::Zero(5); auto context=tc::MakeContext(y,1);
    eta(0)=std::numeric_limits<double>::quiet_NaN();
    const auto nonfinite=Assess(domain,y,eta,beta,context);
    EXPECT_EQ(nonfinite.evidence.status,"unavailable");
    EXPECT_EQ(nonfinite.evidence.reason,"nonfinite-local-state");

    eta(0)=0.; context.rank.rows=-1;
    const auto decomposition=Assess(domain,y,eta,beta,context);
    EXPECT_EQ(decomposition.evidence.status,"partial");
    EXPECT_EQ(decomposition.evidence.free_ac_status,"full-rank");
    EXPECT_EQ(decomposition.evidence.projected_width_status,"unavailable");
    EXPECT_EQ(decomposition.evidence.projected_width_reason,"nonfinite-derivative");
    EXPECT_EQ(decomposition.evidence.conditioning_classification,"Unavailable");
}

TEST(JointLocalConditioningTest, MultiBlockDiagnosticsLeaveTheAcceptedFitUnchanged)
{
    const c::JointProblem problem(joint_component_test::SyntheticJointWorkload("chain",2));
    const auto & data=c::JointProblemAccess::Get(problem);
    const auto run=[&](bool diagnostics) {
        n::BcdSearchPolicy policy; policy.core_atoms=1;
        policy.collect_diagnostics=diagnostics;
        policy.width_bounds.upper=std::log(2.2);
        const n::Vector eta=n::Vector::Constant(2,std::log(.55));
        return n::SearchBcdComponent(data.domain,data.layout,data.y,eta,data.context,policy);
    };
    const auto with_diagnostics=run(true),without_diagnostics=run(false);
    ASSERT_EQ(with_diagnostics.local_conditioning.size(),2u);
    EXPECT_EQ(without_diagnostics.local_conditioning.size(),2u);
    EXPECT_FALSE(with_diagnostics.blocks.empty());
    EXPECT_TRUE(without_diagnostics.blocks.empty());
    EXPECT_EQ(with_diagnostics.state.eta,without_diagnostics.state.eta);
    EXPECT_EQ(with_diagnostics.state.beta,without_diagnostics.state.beta);
    EXPECT_EQ(with_diagnostics.state.prediction,without_diagnostics.state.prediction);
    EXPECT_EQ(with_diagnostics.state.residual,without_diagnostics.state.residual);
    EXPECT_DOUBLE_EQ(with_diagnostics.state.objective,without_diagnostics.state.objective);
    EXPECT_EQ(with_diagnostics.search_converged,without_diagnostics.search_converged);
    EXPECT_EQ(with_diagnostics.reason,without_diagnostics.reason);
}
}

#pragma once

#include "core/estimator/GaussianEstimator.hpp"
#include "joint_component/JointComponentEstimator.hpp"

#include <vector>

namespace rhbm_gem::core::detail {
#ifdef RHBM_GEM_TEST_INSTRUMENTATION
inline thread_local std::size_t initial_stage_calls{};
inline thread_local std::size_t joint_solver_calls{};
#endif

// Contributors and their roles share the Joint Problem's fitting-domain order.
struct InitialStageWorkset
{
    std::vector<AtomObject *> contributors;
    std::vector<FittingRole> roles;
};

InitialStageWorkset BuildInitialStageWorkset(ModelObject &, const JointProblem &);

double EstimateInitialStageAlpha(const LocalPotentialSampleList &, const FitOptions &);
void ApplyJointSeedFallback(JointInitialization &);
LocalGaussianResult FitInitialStageAtom(const AtomObject &, const FitOptions &);
JointInitialization FitInitialStageFromPreparedSamples(
    ModelObject &, const InitialStageWorkset &, const FitOptions &);
JointInitialization RunInitialStage(
    MapObject &, ModelObject &, const InitialStageWorkset &, const FitOptions &);
}

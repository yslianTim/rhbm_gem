#pragma once

#include "core/estimator/GaussianEstimator.hpp"
#include "joint_component/PostFitPeeling.hpp"

#include <string>

namespace rhbm_gem { struct JointAnalysisResult; }

namespace rhbm_gem::core {
#ifdef RHBM_GEM_TEST_INSTRUMENTATION
void RunPotentialFittingWorkflow(MapObject &, ModelObject &, const FitOptions &);
#endif

std::string BuildJointTargetSpotSummary(const ModelObject &);
}

namespace rhbm_gem::core::detail {

#ifdef RHBM_GEM_TEST_INSTRUMENTATION
// Exercises command outcomes with a qualified or rejected postprocessing snapshot.
using JointPostprocessingSnapshotHook = void (*)(JointAnalysisResult &);
JointPostprocessingSnapshotHook & JointPostprocessingSnapshotHookForTesting();
#endif

PostJointLocalResult FitPostJointLocalTarget(
    const JointPostprocessingContext &, const ModelObject &, int, const PostFitPeelingResult &,
    const FitOptions &, JointPostprocessingMetrics &);

std::string JointSupportSha256(const JointProblem &);
JointProblem RunJointWorkflow(MapObject &, ModelObject &, const FitOptions &);
void RunRhbmWorkflow(MapObject &, ModelObject &, const JointProblem &, const FitOptions &,
    JointPostprocessingMetrics &);

#ifdef RHBM_GEM_TEST_INSTRUMENTATION
void RunPotentialFittingWorkflowForSelection(
    MapObject & map, ModelObject & model, const FitOptions & options,
    JointPostprocessingMetrics * metrics = nullptr);

// Completes JointStage publication and runs GroupingStage only when downstream inputs are ready.
void CompletePotentialFittingWorkflow(
    MapObject &, ModelObject &, const JointProblem &, JointAnalysisResult,
    const FitOptions &, JointPostprocessingMetrics &);

#endif
} // namespace rhbm_gem::core::detail

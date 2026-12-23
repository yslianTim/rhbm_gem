#pragma once

#include <vector>

#include <rhbm_gem/utils/domain/SamplingTypes.hpp>
#include <rhbm_gem/utils/hrl/GaussianEstimationTypes.hpp>
#include <rhbm_gem/utils/math/GaussianModel3D.hpp>

namespace rhbm_gem {
class ModelObject;
class AtomObject;

namespace core {

struct FitOptions
{
    int thread_size{ 1 };
    bool quiet_mode{ false };
    int joint_initialization_thread_size{ 1 };
    SphereSamplingMethod initial_stage_sampling_method{ SphereSamplingMethod::FibonacciDeterministic };
};

double TrainAlphaR(
    const LocalPotentialSampleList & sample_entries,
    const FitOptions & options);

double TrainAlphaG(
    const std::vector<std::vector<GaussianModel3D>> & model_group_list,
    const FitOptions & options);

LocalGaussianResult EstimateLocalGaussian(
    const LocalPotentialSampleList & sample_entries,
    double alpha_r,
    const FitOptions & options,
    const GaussianModel3D & offset_model = GaussianModel3D{ 0.0, 1.0, 0.0 });

// Reconstructs a Joint group member's posterior signal with its fixed Joint charge profile.
double EvaluateGroupMemberResponseAtDistance(const GroupGaussianMemberResult &, double distance);

void RunInitialStageLocalAlphaTraining(ModelObject &, const FitOptions &,
    const std::vector<AtomObject *> & atoms);
void RunInitialStageLocalFitting(ModelObject &, const FitOptions &,
    const std::vector<AtomObject *> & atoms);

} // namespace core

} // namespace rhbm_gem

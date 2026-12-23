#pragma once

#include <vector>

#include <rhbm_gem/utils/domain/SamplingTypes.hpp>
#include <rhbm_gem/utils/hrl/GaussianEstimationTypes.hpp>
#include <rhbm_gem/utils/math/GaussianModel3D.hpp>

namespace rhbm_gem::core {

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
    const GaussianModel3D & offset_model);

} // namespace rhbm_gem::core

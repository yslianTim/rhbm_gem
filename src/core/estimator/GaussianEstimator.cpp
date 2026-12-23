#include "core/estimator/GaussianEstimator.hpp"
#include "core/estimator/InitialStage.hpp"
#include "core/estimator/gaussian_fit/PreparedLocalGaussianFit.hpp"

#include <cstddef>
#include <utility>
#include <vector>

#include <rhbm_gem/utils/hrl/LinearizationService.hpp>
#include <rhbm_gem/utils/hrl/RHBMHelper.hpp>
#include <rhbm_gem/utils/hrl/RHBMTrainer.hpp>

namespace rhbm_gem::core {
namespace {
constexpr double kLocalGaussianFittingRadius{1.0};

constexpr std::size_t kMinimumAlphaRTrainingSampleCount{ 10 };
rhbm_trainer::RHBMTrainingOptions MakeTrainingOptions(const FitOptions & options)
{
    rhbm_trainer::RHBMTrainingOptions training_options;
    training_options.execution_options = RHBMExecutionOptions{
        .thread_size = options.thread_size
    };
    return training_options;
}

std::vector<double> CollectSampleResponses(const LocalPotentialSampleList & sample_entries)
{
    std::vector<double> response_list;
    response_list.reserve(sample_entries.size());
    for (const auto & sample : sample_entries)
    {
        response_list.emplace_back(sample.response);
    }
    return response_list;
}

} // namespace

double TrainAlphaR(
    const LocalPotentialSampleList & sample_entries,
    const FitOptions & options)
{
    return detail::TrainLocalGaussianAlpha(
        rhbm_helper::BuildMemberDataset(sample_entries,0.0,kLocalGaussianFittingRadius),options.thread_size);
}

double TrainAlphaG(
    const std::vector<std::vector<GaussianModel3D>> & model_group_list,
    const FitOptions & options)
{
    std::vector<std::vector<RHBMParameterVector>> beta_group_list;
    beta_group_list.reserve(model_group_list.size());
    for (const auto & model_group : model_group_list)
    {
        std::vector<RHBMParameterVector> beta_list;
        beta_list.reserve(model_group.size());
        for (const auto & model : model_group)
        {
            beta_list.emplace_back(
                linearization_service::EncodeGaussianToParameterVector(model));
        }
        beta_group_list.emplace_back(std::move(beta_list));
    }

    const auto training_options{ MakeTrainingOptions(options) };
    if (beta_group_list.empty())
    {
        return training_options.alpha_min;
    }

    return rhbm_trainer::CrossValidationAlphaG(beta_group_list, training_options).best_alpha;
}

LocalGaussianResult EstimateLocalGaussian(
    const LocalPotentialSampleList & sample_entries,
    double alpha_r,
    const FitOptions & options,
    const GaussianModel3D & offset_model)
{
    const detail::PreparedLocalGaussianDesign design{
        sample_entries,
        0.0,
        kLocalGaussianFittingRadius
    };
    const auto sample_response_list{ CollectSampleResponses(sample_entries) };
    return design.Estimate(
        sample_response_list,
        alpha_r,
        options.thread_size,
        offset_model);
}

double detail::EstimateInitialStageAlpha(
    const LocalPotentialSampleList & samples, const FitOptions & options)
{
    std::size_t count{ 0 };
    for (const auto & sample : samples)
    {
        if (sample.point.distance < 0.0 || sample.point.distance > kLocalGaussianFittingRadius) continue;
        if (++count >= kMinimumAlphaRTrainingSampleCount) return TrainAlphaR(samples, options);
    }
    return MakeTrainingOptions(options).alpha_min;
}

} // namespace rhbm_gem::core

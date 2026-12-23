#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <vector>

#include "core/estimator/gaussian_fit/PreparedLocalGaussianFit.hpp"
#include "core/estimator/GaussianEstimator.hpp"
#include <rhbm_gem/utils/hrl/RHBMHelper.hpp>

namespace {
constexpr double kExpectedLocalFittingRadius{1.0};

namespace rt = rhbm_gem::core;
namespace rt_detail = rhbm_gem::core::detail;
namespace rg = rhbm_gem;

} // namespace

TEST(GaussianEstimatorTest, PreparedLocalGaussianDatasetMatchesLegacyBuilder)
{
    LocalPotentialSampleList samples{
        { 0.6, SamplingPoint{ 0.0 } },
        { 0.8, SamplingPoint{ 0.25 } },
        { -1.0, SamplingPoint{ 0.5 } },
        { 0.7, SamplingPoint{ 1.0 } },
        { 0.9, SamplingPoint{ 1.25 } }
    };
    constexpr double range_min{ 0.25 };
    constexpr double range_max{ 1.0 };
    const rg::GaussianModel3D offset_model{ 1.0, 0.5, 0.1 };
    auto adjusted_samples{ samples };
    std::vector<double> response_list;
    response_list.reserve(samples.size());
    for (std::size_t i = 0; i < samples.size(); i++)
    {
        const auto evaluation{
            offset_model.EvaluateAtDistance(samples.at(i).point.distance)
        };
        adjusted_samples.at(i).response = samples.at(i).response -
            (evaluation.response - evaluation.signal);
        response_list.emplace_back(samples.at(i).response);
    }

    const auto legacy_dataset{
        rhbm_gem::rhbm_helper::BuildMemberDataset(
            adjusted_samples,
            range_min,
            range_max)
    };
    const rt_detail::PreparedLocalGaussianDesign design{
        samples,
        range_min,
        range_max
    };
    const auto prepared_dataset{
        design.BuildDataset(response_list, offset_model)
    };

    EXPECT_TRUE(prepared_dataset.X.isApprox(legacy_dataset.X, 0.0));
    EXPECT_TRUE(prepared_dataset.y.isApprox(legacy_dataset.y, 0.0));

    const rt_detail::PreparedLocalGaussianDesign signal_design{
        samples, 0.0, kExpectedLocalFittingRadius
    };
    const auto signal_dataset{ signal_design.BuildDataset(response_list, offset_model) };
    ASSERT_EQ(signal_dataset.X.rows(), 3);
    EXPECT_DOUBLE_EQ(signal_dataset.X(0, 1), 0.0);
    EXPECT_DOUBLE_EQ(signal_dataset.X(2, 1), -0.5);
    const rt::FitOptions options;
    const auto fitted{ rt::EstimateLocalGaussian(samples, 0.0, options, offset_model) };
    const auto expected{ signal_design.Estimate(response_list, 0.0, options.thread_size, offset_model) };
    EXPECT_DOUBLE_EQ(fitted.mdpde.GetModel().GetAmplitude(), expected.mdpde.GetModel().GetAmplitude());
    EXPECT_DOUBLE_EQ(fitted.mdpde.GetModel().GetWidth(), expected.mdpde.GetModel().GetWidth());

    std::fill(response_list.begin(), response_list.end(), -1.0);
    for (auto & sample : adjusted_samples) sample.response = -1.0;
    const auto legacy_fallback{
        rhbm_gem::rhbm_helper::BuildMemberDataset(
            adjusted_samples,
            range_min,
            range_max)
    };
    const auto prepared_fallback{
        design.BuildDataset(response_list, offset_model)
    };
    EXPECT_TRUE(prepared_fallback.X.isApprox(legacy_fallback.X, 0.0));
    EXPECT_TRUE(prepared_fallback.y.isApprox(legacy_fallback.y, 0.0));
}

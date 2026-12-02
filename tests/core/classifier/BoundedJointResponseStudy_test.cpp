#include "../../../resources/tools/developer/BoundedJointResponseStudy.hpp"

#include <gtest/gtest.h>

#include <numbers>

namespace rhbm_gem::core::classifier::study {
namespace {

AcceptedSignalPoint Point(double amplitude, double width, double charge, FittingRole role = FittingRole::OutputTarget)
{
    return {amplitude, width, charge, role, joint_component::WidthBoundaryStatus::Interior, "Adequate"};
}

TEST(BoundedJointResponseStudy, MatchesCanonicalCenterAndIntegral)
{
    const auto response = JointResponse(Point(2., 0.55, -.2));
    const auto [height, gaussian, charge] = EvaluateJointModelResponseFeatures(GaussianModel3D{2., .55, -.2});
    const double charge_height = std::sqrt(2. / std::numbers::pi) * -.2 / .55;
    ASSERT_TRUE(response.center_fraction.value && response.integral_fraction.value);
    EXPECT_DOUBLE_EQ(*response.center_fraction.value, charge_height / (height - charge_height + std::abs(charge_height)));
    EXPECT_DOUBLE_EQ(*response.integral_fraction.value, charge / (gaussian + std::abs(charge)));
    EXPECT_DOUBLE_EQ(*response.integrated_magnitude.value, gaussian + std::abs(charge));

    const auto scaled = JointResponse(Point(16., .55, -1.6));
    EXPECT_EQ(scaled.center_fraction.value, response.center_fraction.value);
    EXPECT_EQ(scaled.integral_fraction.value, response.integral_fraction.value);
    EXPECT_EQ(*scaled.integrated_magnitude.value, 8. * *response.integrated_magnitude.value);
    const auto blurred = JointResponse(Point(2., std::hypot(.55, .45), -.2));
    EXPECT_NE(blurred.integral_fraction.value, response.integral_fraction.value);
    EXPECT_NE(blurred.integrated_magnitude.value, response.integrated_magnitude.value);
}

TEST(BoundedJointResponseStudy, ZeroEndpointsAndIntermediateExtremes)
{
    using enum RatioStatus;
    for (double sign : {-1., 1.})
    {
        const auto charge_only = JointResponse(Point(0., .5, sign));
        EXPECT_EQ(charge_only.integral_fraction.value, sign);
        EXPECT_EQ(charge_only.center_fraction.value, sign);
    }
    const auto amplitude_only = JointResponse(Point(1., .5, 0.));
    EXPECT_EQ(amplitude_only.center_fraction.value, 0.);
    EXPECT_EQ(amplitude_only.integral_fraction.value, 0.);
    const auto none = JointResponse(Point(0., .5, 0.));
    EXPECT_EQ(none.center_fraction.status, ZeroDenominator);
    EXPECT_EQ(none.integral_fraction.status, ZeroDenominator);
    EXPECT_EQ(none.integrated_magnitude.value, 0.);
    EXPECT_EQ(JointResponse(Point(-1., .5, 0.)).center_fraction.status, MissingPoint);
    constexpr auto max = std::numeric_limits<double>::max();
    constexpr auto min = std::numeric_limits<double>::denorm_min();
    EXPECT_EQ(JointResponse(Point(max, max, -max)).center_fraction.value, -1.);
    EXPECT_EQ(JointResponse(Point(max, min, min)).center_fraction.status, Underflow);
    const auto large = JointResponse(Point(max, .1, max / 10));
    ASSERT_TRUE(large.integral_fraction.value);
    EXPECT_GT(*large.integral_fraction.value, 0.);
    EXPECT_LT(*large.integral_fraction.value, 1.);
    EXPECT_EQ(large.integrated_magnitude.status, Overflow);
}

TEST(BoundedJointResponseStudy, MagnitudeMedianIncludesOptimizedBufferAndZeros)
{
    JointSignalRun run;
    run.complete = true;
    run.points.emplace(10, Point(0., .5, 0.));
    run.points.emplace(11, Point(2., .5, -.3, FittingRole::BufferTarget));
    run.points.emplace(12, Point(4., .5, -.6));
    const auto scale = ExtractJointResponseScale(run);
    ASSERT_TRUE(scale.integrated_magnitude);
    EXPECT_EQ(scale.zero_magnitude, 1u);
    EXPECT_EQ(scale.integrated_magnitude, scale.responses.at(11).integrated_magnitude.value);
    EXPECT_EQ(RelativeIntegratedMagnitude(scale.responses.at(10), scale).value, 0.);
    EXPECT_EQ(RelativeIntegratedMagnitude(scale.responses.at(12), scale).value, 2.);
    run.complete = false;
    EXPECT_FALSE(ExtractJointResponseScale(run).integrated_magnitude);
}

} // namespace
} // namespace rhbm_gem::core::classifier::study

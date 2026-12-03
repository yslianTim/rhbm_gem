#include "core/classifier/JointModelResponse.hpp"

#include <rhbm_gem/utils/math/GaussianModel3D.hpp>

#include <boost/math/quadrature/gauss.hpp>
#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <utility>

namespace rhbm_gem::core::classifier {

TEST(JointModelResponseTest, MatchesCenterAndIndependentSphericalQuadrature)
{
    using Gauss = boost::math::quadrature::gauss<long double, 30>;
    constexpr auto pi{ std::numbers::pi_v<long double> };
    constexpr double amplitude{ 5.25 }, charge{ 0.625 };
    const double narrow_boundary{ 1.0 / 64.0 };
    const std::array widths{
        0.001, std::nextafter(narrow_boundary, 0.0), narrow_boundary,
        std::nextafter(narrow_boundary, 1.0), 0.1, 0.75, std::nextafter(1.0, 0.0),
        1.0, std::nextafter(1.0, 2.0), 1.25, 2.0, 100.0, 1e8
    };
    double previous_gaussian{ amplitude }, previous_charge{ 2 * std::numbers::pi * charge };
    double previous_gaussian_center{ std::numeric_limits<double>::infinity() };
    for (const double width : widths)
    {
        SCOPED_TRACE(testing::Message() << std::hexfloat << width);
        const GaussianModel3D model{ amplitude, width, charge };
        const auto positive{ EvaluateJointModelResponseFeatures(model) };
        const auto negative{ EvaluateJointModelResponseFeatures({ amplitude, width, -charge }) };
        const auto gaussian_only{ EvaluateJointModelResponseFeatures({ amplitude, width, 0.0 }) };
        const auto charge_only{ EvaluateJointModelResponseFeatures({ 0.0, width, -charge }) };
        // Gaussian uses r/tau, so the integrand remains resolved for narrow profiles.
        // The standardized tail beyond 12 is smaller than 6e-31 of the total.
        const long double gaussian_reference{ amplitude * std::sqrt(2 / pi) *
            Gauss::integrate([](long double t) { return t * t * std::exp(-t * t / 2); },
                0, std::min(12.L, 1.L / width)) };
        const auto charge_density = [width](long double r)
        {
            return r * std::erf(r / (std::numbers::sqrt2_v<long double> * width));
        };
        const long double split{ std::min(1.L, 12.L * width) };
        long double charge_reference{ Gauss::integrate(charge_density, 0, split) };
        if (split < 1) charge_reference += Gauss::integrate(charge_density, split, 1);
        charge_reference *= 4 * pi * charge;
        EXPECT_NEAR(positive.gaussian_integral / gaussian_reference, 1, 3e-15);
        EXPECT_NEAR(positive.charge_integral / charge_reference, 1, 3e-15);
        EXPECT_NEAR(positive.center_height / model.ResponseAtDistance(0.0), 1, 3e-15);
        EXPECT_NEAR(negative.center_height, GaussianModel3D(amplitude, width, -charge).ResponseAtDistance(0.0),
            3e-15 * positive.center_height);
        EXPECT_LE(positive.gaussian_integral, previous_gaussian * (1 + 3e-15));
        EXPECT_LE(positive.charge_integral, previous_charge * (1 + 3e-15));
        EXPECT_LE(gaussian_only.center_height, previous_gaussian_center);
        EXPECT_GE(positive.gaussian_integral, 0.0);
        EXPECT_LE(positive.gaussian_integral, amplitude);
        EXPECT_GT(positive.charge_integral, 0.0);
        EXPECT_LE(positive.charge_integral, 2 * std::numbers::pi * charge);
        EXPECT_EQ(negative.charge_integral, -positive.charge_integral);
        EXPECT_EQ(gaussian_only.charge_integral, 0.0);
        EXPECT_EQ(charge_only.gaussian_integral, 0.0);
        EXPECT_LT(charge_only.center_height, 0.0);
        previous_gaussian = positive.gaussian_integral;
        previous_charge = positive.charge_integral;
        previous_gaussian_center = gaussian_only.center_height;
    }
}

TEST(JointModelResponseTest, PreservesFiniteResultsAcrossBinary64Extremes)
{
    constexpr auto largest{ std::numeric_limits<double>::max() };
    constexpr auto smallest{ std::numeric_limits<double>::denorm_min() };
    const auto zero{ EvaluateJointModelResponseFeatures({ 0.0, smallest, 0.0 }) };
    EXPECT_EQ(zero.center_height, 0.0);
    EXPECT_EQ(zero.gaussian_integral, 0.0);
    EXPECT_EQ(zero.charge_integral, 0.0);
    const auto narrow{ EvaluateJointModelResponseFeatures({ smallest, smallest, -smallest }) };
    EXPECT_TRUE(std::isnan(narrow.center_height));
    EXPECT_EQ(narrow.gaussian_integral, smallest);
    EXPECT_EQ(narrow.charge_integral, -6 * smallest);
    EXPECT_DOUBLE_EQ(EvaluateJointModelResponseFeatures({ 0.0, smallest, -smallest }).center_height,
        -0.7978845608028654);
    const auto broad{ EvaluateJointModelResponseFeatures({ largest, 1e200, -largest }) };
    EXPECT_NEAR(broad.gaussian_integral / 4.7811719912264837e-293, 1.0, 3e-15);
    EXPECT_NEAR(broad.charge_integral / -6.0081979212745614e108, 1.0, 3e-15);
    const auto widest{ EvaluateJointModelResponseFeatures({ largest, largest, -largest }) };
    EXPECT_DOUBLE_EQ(widest.center_height, -0.7978845608028654);
    EXPECT_DOUBLE_EQ(widest.charge_integral, -3.342171032841334);
    EXPECT_EQ(widest.gaussian_integral, 0.0);
    EXPECT_TRUE(std::signbit(EvaluateJointModelResponseFeatures({ 0.0, largest, -smallest }).charge_integral));

    // 150-digit decimal reference from the exact binary64 inputs. The two
    // center terms have magnitudes near 1.6e323, but their difference is finite.
    constexpr double width{ 0x1p-50 };
    constexpr double amplitude{ 0x1.921fb54442d17p+927 };
    const auto cancelled{ EvaluateJointModelResponseFeatures({ amplitude, width, -largest }) };
    EXPECT_NEAR(cancelled.center_height / -1.1194319030544551e307, 1.0, 1e-15);
    EXPECT_EQ(cancelled.gaussian_integral, amplitude);
    EXPECT_TRUE(std::isnan(cancelled.charge_integral));
    const auto opposite{ EvaluateJointModelResponseFeatures({
        std::nextafter(amplitude, largest), width, -largest }) };
    EXPECT_NEAR(opposite.center_height / 1.1634095654741897e307, 1.0, 1e-15);
}

TEST(JointModelResponseTest, RejectsInvalidJointParameters)
{
    constexpr auto inf{ std::numeric_limits<double>::infinity() };
    constexpr auto nan{ std::numeric_limits<double>::quiet_NaN() };
    for (const auto & point : std::array{
        GaussianModel3D{ -1.0, 1.0, 0.0 }, GaussianModel3D{ inf, 1.0, 0.0 },
        GaussianModel3D{ nan, 1.0, 0.0 }, GaussianModel3D{ 1.0, 0.0, 0.0 },
        GaussianModel3D{ 1.0, -1.0, 0.0 }, GaussianModel3D{ 1.0, inf, 0.0 },
        GaussianModel3D{ 1.0, nan, 0.0 }, GaussianModel3D{ 1.0, 1.0, -inf },
        GaussianModel3D{ 1.0, 1.0, nan } })
    {
        const auto response{ EvaluateJointModelResponseFeatures(point) };
        EXPECT_TRUE(std::isnan(response.center_height));
        EXPECT_TRUE(std::isnan(response.gaussian_integral));
        EXPECT_TRUE(std::isnan(response.charge_integral));
    }
}

} // namespace rhbm_gem::core::classifier

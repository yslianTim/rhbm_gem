#include "core/features/JointSignalFeatures.hpp"

#include <boost/math/quadrature/gauss.hpp>
#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <limits>
#include <numbers>

namespace rhbm_gem::core::features {

TEST(JointModelResponseTest, MatchesIndependentSphericalQuadrature)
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
    for (const double width : widths)
    {
        SCOPED_TRACE(testing::Message() << std::hexfloat << width);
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
        const auto gaussian = IntegrateModelSignal(amplitude, width, 0.);
        const auto negative = IntegrateModelSignal(0., width, -charge);
        ASSERT_TRUE(gaussian.integrated_magnitude.value);
        ASSERT_TRUE(negative.integrated_magnitude.value);
        EXPECT_NEAR(*gaussian.integrated_magnitude.value / gaussian_reference, 1, 3e-15);
        EXPECT_NEAR(*negative.integrated_magnitude.value / charge_reference, 1, 3e-15);
        for (const auto sign : {-1., 1.})
        {
            const auto combined = IntegrateModelSignal(amplitude, width, sign * charge);
            const auto magnitude = gaussian_reference + charge_reference;
            ASSERT_TRUE(combined.integrated_magnitude.value);
            ASSERT_TRUE(combined.integral_fraction.value);
            EXPECT_NEAR(*combined.integrated_magnitude.value / magnitude, 1, 3e-15);
            EXPECT_NEAR(*combined.integral_fraction.value, sign * charge_reference / magnitude, 3e-15);
        }
    }
}

TEST(JointModelResponseTest, PreservesFiniteResultsAcrossBinary64Extremes)
{
    constexpr auto largest = std::numeric_limits<double>::max();
    constexpr auto smallest = std::numeric_limits<double>::denorm_min();
    const auto narrow = IntegrateModelSignal(smallest, smallest, -smallest);
    EXPECT_EQ(narrow.integrated_magnitude.value, 7 * smallest);
    EXPECT_EQ(narrow.integral_fraction.value, -6. / 7.);
    const auto broad = IntegrateModelSignal(largest, 1e200, 0.);
    ASSERT_TRUE(broad.integrated_magnitude.value);
    EXPECT_NEAR(*broad.integrated_magnitude.value / 4.7811719912264837e-293, 1., 3e-15);
    const auto wide = IntegrateModelSignal(0., largest, -largest);
    ASSERT_TRUE(wide.integrated_magnitude.value);
    EXPECT_DOUBLE_EQ(*wide.integrated_magnitude.value, 3.342171032841334);
    EXPECT_EQ(wide.integral_fraction.value, -1.);
    EXPECT_EQ(IntegrateModelSignal(largest, largest, -largest).integrated_magnitude.status, RatioStatus::Underflow);
    EXPECT_EQ(IntegrateModelSignal(0., largest, -smallest).integral_fraction.status, RatioStatus::Underflow);
    EXPECT_EQ(IntegrateModelSignal(0., smallest, largest).integrated_magnitude.status, RatioStatus::InvalidNumerator);
}

TEST(JointModelResponseTest, RejectsInvalidJointParameters)
{
    constexpr auto inf = std::numeric_limits<double>::infinity();
    constexpr auto nan = std::numeric_limits<double>::quiet_NaN();
    for (const auto & [amplitude, width, charge] : std::array{
        std::array{-1., 1., 0.}, std::array{inf, 1., 0.}, std::array{nan, 1., 0.},
        std::array{1., 0., 0.}, std::array{1., -1., 0.}, std::array{1., inf, 0.},
        std::array{1., nan, 0.}, std::array{1., 1., -inf}, std::array{1., 1., nan}})
    {
        const auto response = IntegrateModelSignal(amplitude, width, charge);
        EXPECT_FALSE(response.integrated_magnitude.value);
        EXPECT_FALSE(response.integral_fraction.value);
    }
}

} // namespace rhbm_gem::core::features

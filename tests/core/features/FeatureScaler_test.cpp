#include "core/features/FeatureScaler.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace rhbm_gem::core::features {

TEST(FeatureScalerTest, PreservesHalfUlpOffsetsAcrossAdjacentMedianEndpoints)
{
    const double upper = std::nextafter(1., 2.);
    std::array values{1., upper};
    const auto column = FitFrozenMadColumn(values);
    EXPECT_EQ(column.half_gap, 0x1p-53);
    EXPECT_EQ(TransformFrozenMadValue(1., column), -1. / kMadNormalConsistencyFactor);
    EXPECT_EQ(TransformFrozenMadValue(upper, column), 1. / kMadNormalConsistencyFactor);
}

TEST(FeatureScalerTest, DistinguishesConstantColumnsFromZeroMadFallback)
{
    std::array constant{2., 2.};
    const auto inactive = FitFrozenMadColumn(constant);
    EXPECT_FALSE(inactive.active);
    EXPECT_EQ(inactive.denominator, 1.);
    EXPECT_EQ(inactive.multiplier, 1.);
    EXPECT_EQ(TransformFrozenMadValue(4., inactive), 0.);

    std::array repeated{2., 2., 2., 4.};
    const auto column = FitFrozenMadColumn(repeated);
    EXPECT_TRUE(column.zero_mad_fallback);
    EXPECT_EQ(TransformFrozenMadValue(4., column), 1. / kMadNormalConsistencyFactor);
}

TEST(FeatureScalerTest, RejectsPrecisionLossDuringExponentScaling)
{
    std::array values{std::numeric_limits<double>::denorm_min(), std::numeric_limits<double>::max()};
    EXPECT_THROW(FitFrozenMadColumn(values), std::runtime_error);
}

} // namespace rhbm_gem::core::features

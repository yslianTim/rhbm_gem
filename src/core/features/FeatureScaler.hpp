#pragma once

#include <span>

namespace rhbm_gem::core::features {

inline constexpr double kMadNormalConsistencyFactor{1.482602218505602};

struct MadColumn
{
    bool active{}, zero_mad_fallback{};
    int exponent{};
    double lower{}, upper{}, half_gap{}, denominator{}, multiplier{};
};

MadColumn FitFrozenMadColumn(std::span<double> scratch);
double TransformFrozenMadValue(double value, const MadColumn & column);

} // namespace rhbm_gem::core::features

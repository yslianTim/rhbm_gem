#pragma once

#include <array>
#include <optional>
#include <span>

namespace rhbm_gem::core::features {

inline constexpr double kMadNormalConsistencyFactor{1.482602218505602};

struct MadColumn
{
    bool active{}, zero_mad_fallback{};
    int exponent{};
    long double lower{}, upper{}, half_gap{}, denominator{}, multiplier{};
    std::optional<long double> perturbation_scale;
    std::optional<long double> denominator_before_floor;
};

MadColumn FitFrozenMadColumn(std::span<double> scratch);
double TransformFrozenMadValue(double value, const MadColumn & column);

} // namespace rhbm_gem::core::features

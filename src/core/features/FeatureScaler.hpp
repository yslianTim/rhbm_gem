#pragma once

#include <array>
#include <optional>
#include <span>
#include <stdexcept>

namespace rhbm_gem::core::features {

inline constexpr double kMadNormalConsistencyFactor{1.482602218505602};


class MadScalingError : public std::runtime_error
{
public:
    MadScalingError(const char * reason, std::optional<std::size_t> row_index = std::nullopt)
        : std::runtime_error(reason), row{row_index} {}
    const std::optional<std::size_t> row;
};

struct MadColumn
{
    bool active{}, zero_mad_fallback{};
    int exponent{};
    long double lower{}, upper{}, half_gap{}, denominator{}, multiplier{};
    std::optional<long double> perturbation_scale;
    std::optional<long double> denominator_before_floor;
};

MadColumn FitMadColumn(std::span<long double> scratch);
MadColumn FitFrozenMadColumn(std::span<double> scratch);
double TransformMadValue(double value, const MadColumn & column);
double TransformFrozenMadValue(double value, const MadColumn & column);

} // namespace rhbm_gem::core::features

#include "core/features/FeatureScaler.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace rhbm_gem::core::features {
namespace {

auto FindMiddleValues(std::span<double> values)
{
    const auto middle = values.begin() + static_cast<std::ptrdiff_t>(values.size() / 2);
    std::nth_element(values.begin(), middle, values.end());
    const auto lower = values.size() % 2 == 0 ? *std::max_element(values.begin(), middle) : *middle;
    return std::pair{lower, *middle};
}

double ScaleExponent(double raw, const MadColumn & column)
{
    const auto scaled = column.multiplier == 0 ? std::scalbn(raw, -column.exponent) :
        raw * column.multiplier;
    if (!std::isfinite(scaled))
        throw std::runtime_error("standardized value exceeds the finite double range");
    if (raw != 0 && std::abs(scaled) < std::numeric_limits<double>::min() &&
        std::scalbn(scaled, column.exponent) != raw)
        throw std::runtime_error("column exponent scaling loses a nonzero value or its precision");
    return scaled;
}

double Center(double value, const MadColumn & column)
{
    return value <= column.lower ? (value - column.lower) - column.half_gap :
        (value - column.upper) + column.half_gap;
}

} // namespace

double TransformFrozenMadValue(double raw, const MadColumn & column)
{
    if (!std::isfinite(raw)) throw std::runtime_error("input value is not finite");
    if (!column.active) return 0;
    const auto deviation = Center(ScaleExponent(raw, column), column);
    const auto value = deviation / column.denominator;
    if (!std::isfinite(value))
        throw std::runtime_error("standardized value exceeds the finite double range");
    if (value == 0 && deviation != 0)
        throw std::runtime_error("nonzero standardized value underflows to zero");
    return value;
}

MadColumn FitFrozenMadColumn(std::span<double> scratch)
{
    if (scratch.empty()) throw std::runtime_error("empty training column");
    for (const auto value : scratch)
        if (!std::isfinite(value)) throw std::runtime_error("input value is not finite");
    MadColumn column;
    const auto [minimum, maximum] = std::minmax_element(scratch.begin(), scratch.end());
    if (*minimum == *maximum)
    {
        column.lower = column.upper = *minimum;
        column.multiplier = column.denominator = 1.;
        return column;
    }
    column.active = true;
    // Normalize the exponent before subtracting. Retain both median endpoints
    // to preserve half-ULP offsets that would round away in a single midpoint.
    column.exponent = std::ilogb(std::max(std::abs(*minimum), std::abs(*maximum)));
    column.multiplier = -column.exponent < std::numeric_limits<double>::max_exponent ?
        std::scalbn(1., -column.exponent) : 0.;
    for (auto & value : scratch) value = ScaleExponent(value, column);
    const auto [lower, upper] = FindMiddleValues(scratch);
    column.lower = lower;
    column.upper = upper;
    const auto gap = upper - lower;
    const auto half_gap = gap * 0.5;
    column.half_gap = half_gap;
    if (half_gap * 2 != gap)
        throw std::runtime_error("median midpoint underflows in scaled coordinates");
    for (auto & value : scratch) value = std::abs(Center(value, column));
    auto [mad_lower, mad_upper] = FindMiddleValues(scratch);
    column.zero_mad_fallback = mad_upper == 0;
    if (column.zero_mad_fallback)
    {
        const auto positive_end = std::remove(scratch.begin(), scratch.end(), 0.);
        std::tie(mad_lower, mad_upper) = FindMiddleValues(std::span{scratch.begin(), positive_end});
    }
    const auto mad = std::midpoint(mad_lower, mad_upper);
    if (mad < std::numeric_limits<double>::min())
        throw std::runtime_error("MAD scale underflows in scaled coordinates");
    column.denominator = kMadNormalConsistencyFactor * mad;
    if (column.exponent < -1023 || column.exponent > 1023)
        throw std::runtime_error("column exponent exceeds the binary64 artifact range");
    return column;
}

} // namespace rhbm_gem::core::features

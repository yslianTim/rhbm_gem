#include "core/features/FeatureScaler.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <tuple>
#include <vector>

namespace rhbm_gem::core::features {
namespace {

template<class Real>
auto FindMiddleValues(std::span<Real> values)
{
    const auto middle = values.begin() + static_cast<std::ptrdiff_t>(values.size() / 2);
    std::nth_element(values.begin(), middle, values.end());
    const auto lower = values.size() % 2 == 0 ? *std::max_element(values.begin(), middle) : *middle;
    return std::pair{lower, *middle};
}

template<class Real>
Real ScaleExponent(Real raw, const MadColumn & column)
{
    const auto scaled = column.multiplier == 0 ? std::scalbn(raw, -column.exponent) :
        raw * static_cast<Real>(column.multiplier);
    if (!std::isfinite(scaled))
        throw MadScalingError("standardized value exceeds the finite double range");
    if (raw != 0 && std::abs(scaled) < std::numeric_limits<Real>::min() &&
        std::scalbn(scaled, column.exponent) != raw)
        throw MadScalingError("column exponent scaling loses a nonzero value or its precision");
    return scaled;
}

template<class Real>
Real Center(Real value, const MadColumn & column)
{
    const auto lower = static_cast<Real>(column.lower);
    const auto half_gap = static_cast<Real>(column.half_gap);
    return value <= lower ? (value - lower) - half_gap :
        (value - static_cast<Real>(column.upper)) + half_gap;
}

template<class Real>
double TransformMad(double raw, const MadColumn & column)
{
    if (!std::isfinite(raw)) throw MadScalingError("input value is not finite");
    if (!column.active) return 0;
    const auto deviation = Center(ScaleExponent(static_cast<Real>(raw), column), column);
    const auto ratio = deviation / static_cast<Real>(column.denominator);
    if (!std::isfinite(ratio) || std::abs(ratio) > std::numeric_limits<double>::max())
        throw MadScalingError("standardized value exceeds the finite double range");
    const auto value = static_cast<double>(ratio);
    if (value == 0 && deviation != 0)
        throw MadScalingError("nonzero standardized value underflows to zero");
    return value;
}

template<class Real>
MadColumn FitMad(std::span<Real> scratch)
{
    if (scratch.empty()) throw MadScalingError("empty training column");
    for (std::size_t i = 0; i < scratch.size(); ++i)
        if (!std::isfinite(scratch[i])) throw MadScalingError("input value is not finite", i);
    MadColumn column;
    const auto [minimum, maximum] = std::minmax_element(scratch.begin(), scratch.end());
    if (*minimum == *maximum)
    {
        column.lower = column.upper = *minimum;
        return column;
    }
    column.active = true;
    // Normalize the exponent before subtracting. Retain both median endpoints
    // to preserve half-ULP offsets that would round away in a single midpoint.
    column.exponent = std::ilogb(std::max(std::abs(*minimum), std::abs(*maximum)));
    column.multiplier = -column.exponent < std::numeric_limits<Real>::max_exponent ?
        std::scalbn(Real{1}, -column.exponent) : Real{0};
    for (std::size_t i = 0; i < scratch.size(); ++i)
    {
        try { scratch[i] = ScaleExponent(scratch[i], column); }
        catch (const MadScalingError & error) { throw MadScalingError(error.what(), i); }
    }
    const auto [lower, upper] = FindMiddleValues(scratch);
    column.lower = lower;
    column.upper = upper;
    const auto gap = upper - lower;
    const auto half_gap = gap * Real{0.5};
    column.half_gap = half_gap;
    if (half_gap * 2 != gap)
        throw MadScalingError("median midpoint underflows in scaled coordinates");
    for (auto & value : scratch) value = std::abs(Center(value, column));
    auto [mad_lower, mad_upper] = FindMiddleValues(scratch);
    column.zero_mad_fallback = mad_upper == 0;
    if (column.zero_mad_fallback)
    {
        const auto positive_end = std::remove(scratch.begin(), scratch.end(), Real{0});
        std::tie(mad_lower, mad_upper) = FindMiddleValues(std::span{scratch.begin(), positive_end});
    }
    const auto mad = std::midpoint(mad_lower, mad_upper);
    if (mad < std::numeric_limits<Real>::min())
        throw MadScalingError("MAD scale underflows in scaled coordinates");
    column.denominator = kMadNormalConsistencyFactor * mad;
    return column;
}

} // namespace

MadColumn FitMadColumn(std::span<long double> scratch)
{
    return FitMad(scratch);
}

MadColumn FitFrozenMadColumn(std::span<double> scratch)
{
    auto column = FitMad(scratch);
    if (!column.active)
        column.multiplier = column.denominator = 1.;
    else if (column.exponent < -1023 || column.exponent > 1023)
        throw MadScalingError("column exponent exceeds the binary64 artifact range");
    return column;
}

double TransformMadValue(double raw, const MadColumn & column)
{
    return TransformMad<long double>(raw, column);
}

double TransformFrozenMadValue(double raw, const MadColumn & column)
{
    // The released fitted state was frozen with binary64 MAD arithmetic.
    return TransformMad<double>(raw, column);
}

} // namespace rhbm_gem::core::features

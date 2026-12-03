#include "core/classifier/FeatureScaler.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <tuple>
#include <vector>

namespace rhbm_gem::core::classifier {
namespace {

auto FindMiddleValues(std::span<long double> values)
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

} // namespace

MadColumn FitMadColumn(std::span<long double> scratch)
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
    column.multiplier = -column.exponent < std::numeric_limits<long double>::max_exponent ?
        std::scalbn(1.0L, -column.exponent) : 0.0L;
    for (std::size_t i = 0; i < scratch.size(); ++i)
    {
        try { scratch[i] = ScaleExponent(scratch[i], column); }
        catch (const MadScalingError & error) { throw MadScalingError(error.what(), i); }
    }
    std::tie(column.lower, column.upper) = FindMiddleValues(scratch);
    const auto gap = column.upper - column.lower;
    column.half_gap = gap * 0.5L;
    if (column.half_gap * 2 != gap)
        throw MadScalingError("median midpoint underflows in scaled coordinates");
    for (auto & value : scratch) value = std::abs(Center(value, column));
    auto [mad_lower, mad_upper] = FindMiddleValues(scratch);
    column.zero_mad_fallback = mad_upper == 0;
    if (column.zero_mad_fallback)
    {
        const auto positive_end = std::remove(scratch.begin(), scratch.end(), 0.0L);
        std::tie(mad_lower, mad_upper) = FindMiddleValues(std::span{scratch.begin(), positive_end});
    }
    const auto mad = std::midpoint(mad_lower, mad_upper);
    if (mad < std::numeric_limits<long double>::min())
        throw MadScalingError("MAD scale underflows in scaled coordinates");
    column.denominator = kMadNormalConsistencyFactor * mad;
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

FeatureScaler FitFeatureScaler(std::span<const FeatureVector> training, FeatureRepresentation representation,
    std::size_t research_columns)
{
    FeatureScaler scaler;
    scaler.representation = representation;
    scaler.research_columns = research_columns;
    std::vector<long double> scratch(training.size());
    for (const auto feature : ScalerFeatureIndices(scaler))
    {
        for (std::size_t row = 0; row < training.size(); ++row) scratch[row] = training[row][feature];
        auto & column = scaler.columns[feature];
        column = FitMadColumn(scratch);
        scaler.dimensions += column.active;
    }
    if (!scaler.dimensions) throw MadScalingError("all training features are constant");
    return scaler;
}

FeatureVector TransformFeatures(const FeatureVector & raw, const FeatureScaler & scaler)
{
    FeatureVector result{};
    std::size_t dimension{};
    for (const auto feature : ScalerFeatureIndices(scaler))
    {
        const auto & column = scaler.columns[feature];
        const auto value = TransformMadValue(raw[feature], column);
        if (column.active) result[dimension++] = value;
    }
    return result;
}

} // namespace rhbm_gem::core::classifier

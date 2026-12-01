#include "core/classifier/FeatureTransformation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace rhbm_gem::core::classifier {
namespace {

NonlinearFunction FunctionAt(TransformationPolicy policy, std::size_t index)
{
    using Function = NonlinearFunction;
    if (policy == TransformationPolicy::T0 || index < 4) return Function::Identity;
    if (policy == TransformationPolicy::T2) return Function::Asinh;
    if (policy == TransformationPolicy::T3) return index == 4 || index == 7 ? Function::Asinh : Function::Identity;
    constexpr std::array own_signal{Function::Log1p, Function::Log, Function::Asinh,
        Function::Asinh, Function::Log1p, Function::Asinh};
    return own_signal.at(index - 4);
}

void Validate(double value, NonlinearFunction function)
{
    if (!std::isfinite(value)) throw FeatureTransformationError("nonlinear-input-not-finite");
    if (function == NonlinearFunction::Log1p && value < 0)
        throw FeatureTransformationError("nonlinear-log1p-requires-nonnegative-value");
    if (function == NonlinearFunction::Log && value <= 0)
        throw FeatureTransformationError("nonlinear-log-requires-positive-width");
}

} // namespace

std::string_view NonlinearFunctionName(NonlinearFunction function)
{
    constexpr std::array<std::string_view, 4> names{"identity", "log1p", "log", "asinh"};
    return names.at(static_cast<std::size_t>(function));
}

std::optional<double> TransformNonlinearValue(double raw, const NonlinearColumn & column)
{
    Validate(raw, column.function);
    if (column.function == NonlinearFunction::Identity) return raw;
    if (column.all_zero) return std::nullopt;
    if (!column.scale || !std::isfinite(*column.scale) || *column.scale <= 0)
        throw FeatureTransformationError("nonlinear-scale-unavailable");
    const double scale = *column.scale;
    if (raw == 0) return raw;
    constexpr auto limit = std::numeric_limits<double>::max();
    if (column.function == NonlinearFunction::Log)
    {
        const auto nearby = [&](double value) { return std::log1p((value - scale) / scale); };
        const auto lower = scale * .5;
        if (raw < lower) return nearby(lower) + (std::log(raw) - std::log(lower));
        if (scale <= limit * .5)
        {
            const auto upper = scale * 2;
            if (raw > upper) return nearby(upper) + (std::log(raw) - std::log(upper));
        }
        // Resolve adjacent widths without rounding the ratio to one.
        return nearby(raw);
    }
    const auto magnitude = std::abs(raw);
    const auto apply = [&](double ratio) {
        return column.function == NonlinearFunction::Log1p ? std::log1p(ratio) : std::asinh(ratio);
    };
    constexpr double anchor_ratio = 0x1p512;
    double output{};
    if (scale <= limit / anchor_ratio && magnitude > scale * anchor_ratio)
    {
        // The tail is logarithmic at binary64 precision. Anchor it at the
        // last direct ratio to preserve nondecreasing output across the join.
        output = apply(anchor_ratio) + (std::log(magnitude) - std::log(scale * anchor_ratio));
    }
    else
    {
        const double ratio = magnitude / scale;
        if (ratio == 0) throw FeatureTransformationError("nonlinear-nonzero-ratio-underflows-to-zero");
        output = apply(ratio);
    }
    return std::copysign(output, raw);
}

namespace {
void FitNonlinearColumns(std::span<const FeatureVector> training, FittedFeatureTransformation & result)
{
    if (training.empty()) throw FeatureTransformationError("nonlinear-training-empty");
    std::vector<double> absolute;
    absolute.reserve(training.size());
    for (const auto index : kCanonicalFeatureIndices)
    {
        auto & column = result.columns[index];
        if (column.function == NonlinearFunction::Identity) continue;
        absolute.clear();
        auto minimum = training.front()[index], maximum = minimum;
        for (const auto & row : training)
        {
            const double value = row[index];
            Validate(value, column.function);
            minimum = std::min(minimum, value);
            maximum = std::max(maximum, value);
            if (value != 0) absolute.push_back(std::abs(value));
        }
        column.training_constant = minimum == maximum;
        column.all_zero = absolute.empty();
        if (column.all_zero) continue;
        const auto middle = absolute.begin() + static_cast<std::ptrdiff_t>(absolute.size() / 2);
        std::nth_element(absolute.begin(), middle, absolute.end());
        column.scale = absolute.size() % 2 ? *middle : std::midpoint(*std::max_element(absolute.begin(), middle), *middle);
        if (!column.training_constant && TransformNonlinearValue(minimum, column) == TransformNonlinearValue(maximum, column))
            throw FeatureTransformationError("nonlinear-distinct-training-range-collapsed");
    }
}
} // namespace

FittedFeatureTransformation FitFeatureTransformation(std::span<const FeatureVector> training,
    FeatureRepresentation representation, TransformationPolicy policy)
{
    FittedFeatureTransformation result;
    result.policy = policy;
    result.representation = representation;
    if (policy == TransformationPolicy::T0) return result;
    for (const auto index : FeatureIndices(representation))
        result.columns[index].function = FunctionAt(policy, index);
    FitNonlinearColumns(training, result);
    return result;
}

FittedFeatureTransformation FitResearchFeatureTransformation(std::span<const FeatureVector> training,
    const std::bitset<kLocalFittingFeatureCount> & asinh_columns)
{
    FittedFeatureTransformation result;
    result.research = true;
    for (const auto index : kCanonicalFeatureIndices)
        if (asinh_columns.test(index)) result.columns[index].function = NonlinearFunction::Asinh;
    if (asinh_columns.any()) FitNonlinearColumns(training, result);
    return result;
}

FeatureVector TransformRawFeatures(const FeatureVector & raw, const FittedFeatureTransformation & fitted)
{
    if (fitted.policy == TransformationPolicy::T0 && !fitted.research) return raw;
    auto result = raw;
    const auto indices = fitted.research ? std::span<const std::size_t>{kCanonicalFeatureIndices} :
        FeatureIndices(fitted.representation);
    for (const auto index : indices)
    {
        const auto & column = fitted.columns[index];
        if (column.function == NonlinearFunction::Identity) continue;
        // The all-zero placeholder is only used to convey an inactive column to MAD.
        result[index] = TransformNonlinearValue(raw[index], column).value_or(0);
    }
    return result;
}

} // namespace rhbm_gem::core::classifier

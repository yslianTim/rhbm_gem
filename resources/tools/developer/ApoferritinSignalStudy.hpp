#pragma once

#include "DerivedSignalStudy.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>

namespace rhbm_gem::core::classifier::study {

using WideSignal = boost::multiprecision::cpp_bin_float_quad;

inline Ratio NarrowSignal(const WideSignal & value)
{
    if (abs(value) > std::numeric_limits<double>::max()) return {{}, RatioStatus::Overflow};
    const auto narrowed = static_cast<double>(value);
    if (narrowed == 0. && value != 0.) return {{}, RatioStatus::Underflow};
    return {narrowed, RatioStatus::Available};
}

inline bool ValidSignalPoint(const AcceptedSignalPoint & point)
{
    return std::isfinite(point.amplitude) && point.amplitude >= 0. &&
        std::isfinite(point.width) && point.width > 0. && std::isfinite(point.charge);
}

// As with the accepted width median, average the two middle values for even
// populations without overflowing. Zero is a legitimate amplitude.
inline std::optional<double> NonnegativeSignalMedian(std::vector<double> values)
{
    if (values.empty()) return {};
    const auto middle = values.begin() + static_cast<std::ptrdiff_t>(values.size() / 2);
    std::nth_element(values.begin(), middle, values.end());
    if (values.size() % 2) return *middle;
    return std::midpoint(*std::max_element(values.begin(), middle), *middle);
}

struct JointParameterScale
{
    std::optional<double> amplitude;
    std::size_t zero_amplitude{}, invalid{};
};

inline JointParameterScale ExtractJointParameterScale(const JointSignalRun & run)
{
    JointParameterScale result;
    std::vector<double> amplitudes;
    amplitudes.reserve(run.points.size());
    for (const auto & [serial, point] : run.points)
    {
        if (!ValidSignalPoint(point) || !IsFittingTarget(point.role))
        {
            ++result.invalid;
            continue;
        }
        amplitudes.push_back(point.amplitude);
        result.zero_amplitude += point.amplitude == 0.;
    }
    if (run.complete && !result.invalid)
        result.amplitude = NonnegativeSignalMedian(std::move(amplitudes));
    return result;
}

inline Ratio GlobalChargeRatio(double charge, double width_median, double amplitude_median)
{
    if (!std::isfinite(charge)) return {{}, RatioStatus::InvalidNumerator};
    if (!std::isfinite(amplitude_median) || amplitude_median < 0. ||
        !std::isfinite(width_median) || width_median <= 0.)
        return {{}, RatioStatus::InvalidDenominator};
    if (amplitude_median == 0.) return {{}, RatioStatus::ZeroDenominator};
    return NarrowSignal(WideSignal{charge} * width_median * width_median / amplitude_median);
}

struct RelativeParameters
{
    Ratio amplitude, width, charge;
};

inline RelativeParameters RelativeJointParameters(const JointSignalRun & run, const JointParameterScale & scale,
    const DerivedSignalRecord & record)
{
    if (!record.point || !ValidSignalPoint(*record.point)) return {};
    const auto & point = *record.point;
    return {
        scale.amplitude ? SignalRatio(point.amplitude, *scale.amplitude) : Ratio{},
        record.relative_width,
        scale.amplitude && run.median ? GlobalChargeRatio(point.charge, *run.median, *scale.amplitude) : Ratio{}
    };
}

} // namespace rhbm_gem::core::classifier::study

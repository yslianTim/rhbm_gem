#pragma once

#include "DerivedSignalStudy.hpp"

#include "core/classifier/ClassificationSignal.hpp"

namespace rhbm_gem::core::classifier::study {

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

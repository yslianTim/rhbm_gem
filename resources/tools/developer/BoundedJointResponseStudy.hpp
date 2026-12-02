#pragma once

#include "ApoferritinSignalStudy.hpp"

#include <rhbm_gem/utils/math/GaussianModel3D.hpp>

#include <boost/math/constants/constants.hpp>

namespace rhbm_gem::core::classifier::study {

inline Ratio BoundedSignedFraction(const WideSignal & gaussian, const WideSignal & charge)
{
    const WideSignal magnitude = gaussian + abs(charge);
    if (magnitude == 0.) return {{}, RatioStatus::ZeroDenominator};
    return NarrowSignal(charge / magnitude);
}

struct BoundedJointResponse
{
    Ratio center_fraction, integral_fraction, integrated_magnitude;
};

inline BoundedJointResponse JointResponse(const AcceptedSignalPoint & point)
{
    if (!ValidSignalPoint(point)) return {};
    static const WideSignal four_pi = 4 * boost::math::constants::pi<WideSignal>();
    BoundedJointResponse result;
    result.center_fraction = BoundedSignedFraction(WideSignal{point.amplitude},
        four_pi * point.charge * point.width * point.width);
    const auto [center, gaussian, charge] = EvaluateJointModelResponseFeatures(
        GaussianModel3D{point.amplitude, point.width, point.charge});
    if (!std::isfinite(gaussian) || !std::isfinite(charge) || gaussian < 0.)
    {
        result.integral_fraction.status = result.integrated_magnitude.status = RatioStatus::InvalidNumerator;
        return result;
    }
    if ((gaussian == 0. && point.amplitude != 0.) || (charge == 0. && point.charge != 0.))
    {
        result.integral_fraction.status = result.integrated_magnitude.status = RatioStatus::Underflow;
        return result;
    }
    result.integral_fraction = BoundedSignedFraction(WideSignal{gaussian}, WideSignal{charge});
    result.integrated_magnitude = NarrowSignal(WideSignal{gaussian} + std::abs(charge));
    return result;
}

struct JointResponseScale
{
    std::map<int, BoundedJointResponse> responses;
    std::optional<double> integrated_magnitude;
    std::size_t zero_magnitude{}, unavailable_magnitude{};
};

inline JointResponseScale ExtractJointResponseScale(const JointSignalRun & run)
{
    JointResponseScale result;
    std::vector<double> magnitudes;
    magnitudes.reserve(run.points.size());
    for (const auto & [serial, point] : run.points)
    {
        const auto & response = result.responses.emplace(serial,
            IsFittingTarget(point.role) ? JointResponse(point) : BoundedJointResponse{}).first->second;
        if (const auto magnitude = response.integrated_magnitude.value)
        {
            magnitudes.push_back(*magnitude);
            result.zero_magnitude += *magnitude == 0.;
        }
        else ++result.unavailable_magnitude;
    }
    if (run.complete && !result.unavailable_magnitude)
        result.integrated_magnitude = NonnegativeSignalMedian(std::move(magnitudes));
    return result;
}

inline Ratio RelativeIntegratedMagnitude(const BoundedJointResponse & response, const JointResponseScale & scale)
{
    if (!response.integrated_magnitude.value) return response.integrated_magnitude;
    if (!scale.integrated_magnitude) return {};
    return SignalRatio(*response.integrated_magnitude.value, *scale.integrated_magnitude);
}

} // namespace rhbm_gem::core::classifier::study

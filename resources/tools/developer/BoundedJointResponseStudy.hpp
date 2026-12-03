#pragma once

#include "ApoferritinSignalStudy.hpp"

#include <rhbm_gem/utils/math/GaussianModel3D.hpp>

#include <boost/math/constants/constants.hpp>

namespace rhbm_gem::core::classifier::study {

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
    const auto integrated = IntegrateAcceptedJointSignal(point);
    result.integral_fraction = integrated.integral_fraction;
    result.integrated_magnitude = integrated.integrated_magnitude;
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

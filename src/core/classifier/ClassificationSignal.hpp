#pragma once

#include "core/estimator/joint_component/WidthBounds.hpp"

#include <rhbm_gem/data/object/JointAnalysisResult.hpp>

#include <boost/multiprecision/cpp_bin_float.hpp>

#include <map>

namespace rhbm_gem::core::classifier {

enum class RatioStatus { Available, MissingPoint, InvalidNumerator, InvalidDenominator, ZeroDenominator, Overflow, Underflow };

struct Ratio
{
    std::optional<double> value;
    RatioStatus status{RatioStatus::MissingPoint};
};

struct AcceptedSignalPoint
{
    double amplitude, width, charge;
    FittingRole role;
    joint_component::WidthBoundaryStatus boundary;
    std::string conditioning;
};

struct AcceptedJointSignal
{
    std::string run_id;
    std::size_t outputs{}, buffers{}, fixed_halos{};
    bool complete{};
    std::map<int, AcceptedSignalPoint> points;
    std::optional<double> median;
};

using WideSignal = boost::multiprecision::cpp_bin_float_quad;

struct IntegratedJointSignal
{
    Ratio integral_fraction, integrated_magnitude;
};

std::string_view RatioStatusName(RatioStatus);
Ratio SignalRatio(double numerator, double denominator);
Ratio NarrowSignal(const WideSignal & value);
Ratio BoundedSignedFraction(const WideSignal & gaussian, const WideSignal & charge);
bool ValidSignalPoint(const AcceptedSignalPoint & point);
std::optional<double> NonnegativeSignalMedian(std::vector<double> values);
AcceptedJointSignal ExtractAcceptedJointSignal(const JointAnalysisResult & joint);
IntegratedJointSignal IntegrateAcceptedJointSignal(const AcceptedSignalPoint & point);

} // namespace rhbm_gem::core::classifier

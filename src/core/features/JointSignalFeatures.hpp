#pragma once

#include "core/estimator/joint_component/WidthBounds.hpp"

#include <rhbm_gem/data/object/JointAnalysisResult.hpp>

#include <map>

namespace rhbm_gem { struct LocalStageEstimate; }

namespace rhbm_gem::core::features {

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
};

struct AcceptedJointSignal
{
    std::string run_id;
    std::size_t fixed_halos{};
    bool complete{}, structurally_valid{};
    std::map<int, AcceptedSignalPoint> points;
};

struct IntegratedJointSignal
{
    Ratio integral_fraction, integrated_magnitude;
};

struct JointSignalStatistics
{
    std::optional<double> median_amplitude, median_width, median_magnitude;
    std::size_t accepted_output{}, accepted_buffer{}, lower_bound{}, upper_bound{};
};

struct PreparedJointSignal
{
    JointSignalStatistics statistics;
    std::map<int, IntegratedJointSignal> responses;
};

struct NormalizedJointSignal
{
    Ratio amplitude, width, charge, magnitude, integral_fraction;
};

std::string_view RatioStatusName(RatioStatus);
Ratio SignalRatio(double numerator, double denominator);
Ratio GlobalChargeRatio(double charge, double width_median, double amplitude_median);
std::optional<double> NonnegativeSignalMedian(std::vector<double> values);
AcceptedJointSignal ExtractAcceptedJointSignal(const JointAnalysisResult & joint);
bool MatchesAcceptedOutputPoint(const LocalStageEstimate & stage, const AcceptedSignalPoint & point);
IntegratedJointSignal IntegrateModelSignal(double amplitude, double width, double charge);
IntegratedJointSignal IntegrateAcceptedJointSignal(const AcceptedSignalPoint & point);
PreparedJointSignal PrepareJointSignalStatistics(const AcceptedJointSignal & run);
NormalizedJointSignal NormalizeModelSignal(double amplitude, double width, double charge,
    const IntegratedJointSignal & response, const JointSignalStatistics & statistics);
NormalizedJointSignal NormalizeJointSignal(int serial, const AcceptedJointSignal & run,
    const PreparedJointSignal & prepared);

} // namespace rhbm_gem::core::features

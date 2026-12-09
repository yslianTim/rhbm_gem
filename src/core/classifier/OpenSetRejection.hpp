#pragma once

#include "core/classifier/ClassificationFeatures.hpp"

#include <span>
#include <vector>

namespace rhbm_gem::core::classifier {

inline constexpr std::array<std::string_view, 3> kClassificationClasses{"C", "N", "O"};
inline constexpr std::size_t kIntegratedRejectionNeighbors = 1, kGeometryRejectionNeighbors = 15;
inline constexpr double kLegacyIntegratedRejectionAlpha = .035, kLegacyGeometryRejectionAlpha = .01;
inline constexpr std::string_view kLegacyRejectionMethod = "class-conditional-empirical-quantile-intersection";
inline constexpr std::string_view kIntegratedRejectionMethod = "integrated-class-conditional-empirical-quantile";

using ClassValues = std::array<double, kClassificationClasses.size()>;
using ClassSupport = std::array<std::size_t, kClassificationClasses.size()>;

enum class PredictionStatus { Predicted, Unknown, Ambiguous, Unavailable };

struct RejectionCalibration
{
    ClassValues cutoffs{};
    ClassSupport support{};
};

struct RejectionScores
{
    ClassValues integrated{}, geometry{};
};

struct RejectionDecision
{
    ClassValues compatibility{};
    std::array<bool, kClassificationClasses.size()> compatible{};
    PredictionStatus status{PredictionStatus::Unknown};
};

ClassValues ScoreIntegratedRejection(const FeatureVector & query, std::span<const FeatureVector> references,
    std::span<const std::size_t> labels);
RejectionScores ScoreLegacyDualView(const FeatureVector & query, std::span<const FeatureVector> references,
    std::span<const std::size_t> labels);
std::size_t EmpiricalQuantileRank(double alpha, std::size_t support);
RejectionCalibration FitRejectionCalibration(
    std::array<std::vector<double>, kClassificationClasses.size()> samples, double alpha);
RejectionDecision DecideIntegratedRejection(const ClassValues & scores, std::size_t candidate,
    const RejectionCalibration & calibration);
RejectionDecision DecideLegacyDualView(const RejectionScores & scores, std::size_t candidate,
    const RejectionCalibration & integrated, const RejectionCalibration & geometry);

} // namespace rhbm_gem::core::classifier

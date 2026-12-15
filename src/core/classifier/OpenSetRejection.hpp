#pragma once

#include "core/classifier/ClassificationFeatures.hpp"

#include <span>
#include <vector>

namespace rhbm_gem::core::classifier {

inline constexpr std::array<std::string_view, 3> kClassificationClasses{"C", "N", "O"};
inline constexpr std::size_t kIntegratedRejectionNeighbors = 1;
inline constexpr std::string_view kFamilyBalancedRejectionMethod = "integrated-class-conditional-weighted-empirical-quantile";
inline constexpr std::string_view kFamilyBalancedWeighting = "protein-family-balanced";
inline constexpr std::string_view kLoroCalibrationMethod = "leave-one-reconstruction-out";
inline constexpr double kFamilyBalancedAlpha = .05;

using ClassValues = std::array<double, kClassificationClasses.size()>;
using ClassSupport = std::array<std::size_t, kClassificationClasses.size()>;
using ReconstructionReferences = std::array<std::vector<FeatureVector>, kClassificationClasses.size()>;
using CalibrationClassScores = std::array<std::vector<double>, kClassificationClasses.size()>;

enum class PredictionStatus { Predicted, Unknown, Ambiguous, Unavailable };

struct RejectionCalibration
{
    ClassValues cutoffs{};
    ClassSupport support{};
};

struct RejectionDecision
{
    ClassValues compatibility{};
    std::array<bool, kClassificationClasses.size()> compatible{};
    PredictionStatus status{PredictionStatus::Unknown};
};

ClassValues ScoreIntegratedRejection(const FeatureVector & query, std::span<const FeatureVector> references,
    std::span<const std::size_t> labels);
double ScoreTrainingNonconformity(const FeatureVector & query, std::span<const ReconstructionReferences> sources,
    std::size_t held_out, std::size_t label);
std::vector<std::size_t> FamilyWeightDenominators(std::span<const std::string> families);
RejectionCalibration FitFamilyBalancedRejectionCalibration(std::span<const CalibrationClassScores> sources,
    std::span<const std::size_t> weight_denominators);
RejectionDecision DecideIntegratedRejection(const ClassValues & scores, std::size_t candidate,
    const RejectionCalibration & calibration);

} // namespace rhbm_gem::core::classifier

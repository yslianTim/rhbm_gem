#pragma once

#include "core/classifier/ClassificationMetrics.hpp"
#include "core/classifier/GroupedValidation.hpp"

namespace rhbm_gem::core::classifier {

inline constexpr std::array<std::size_t, 7> kKnnCandidates{51, 25, 15, 9, 5, 3, 1};
inline constexpr std::size_t kKnnFallback{15};

enum class Classifier { Majority, Knn };

struct CandidateResult
{
    Classifier method{};
    std::size_t outer{}, inner{}, k{};
    std::optional<double> balanced_accuracy;
    std::string failure;
};

struct FoldEvaluation
{
    Classifier method{};
    std::size_t group{}, k{};
    std::vector<std::size_t> training_counts;
    FeatureScaler scaler;
    std::string tuning_status, failure;
    ClassificationMetrics metrics;
    std::vector<ClassificationPrediction> predictions;
};

struct EvaluationTimings
{
    double scaling_seconds{}, knn_fit_seconds{}, knn_prediction_seconds{}, total_seconds{};
};

struct ClassificationEvaluation
{
    std::vector<Element> classes;
    std::vector<IndependentGroup> groups;
    std::vector<NestedGroupedFold> folds;
    std::vector<CandidateResult> candidates;
    std::vector<FoldEvaluation> results;
    EvaluationTimings timings;
};

ClassificationEvaluation EvaluateClassification(const ClassificationDataset & dataset,
    std::vector<Element> classes, int jobs);

std::vector<MetricObservation> EvaluationObservations(const ClassificationDataset & dataset,
    std::span<const Element> classes, std::span<const std::size_t> samples,
    std::span<const ClassificationPrediction> predictions);

} // namespace rhbm_gem::core::classifier

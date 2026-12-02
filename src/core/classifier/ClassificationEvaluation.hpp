#pragma once

#include "core/classifier/ClassificationMetrics.hpp"
#include "core/classifier/GroupedValidation.hpp"
#include "core/classifier/KnnClassifier.hpp"
#include "core/classifier/RegularizedDiscriminantClassifier.hpp"

#include <map>

namespace rhbm_gem::core::classifier {

inline constexpr std::array<std::size_t, 7> kKnnCandidates{51, 25, 15, 9, 5, 3, 1};
inline constexpr std::size_t kKnnFallback{15};

enum class Classifier { Majority, Knn, Lda, Qda, Rda };
inline constexpr std::array kDiscriminantAlphas{0., .25, .5, .75, 1.};
inline constexpr std::array kDiscriminantLambdas{.5, .25, .1, .05, .01, .001};

std::string_view ClassifierName(Classifier method);
std::string_view PriorName(Classifier method, std::optional<PriorPolicy> prior);

struct CandidateResult
{
    Classifier method{};
    std::size_t outer{}, inner{}, k{};
    std::optional<double> balanced_accuracy;
    std::optional<double> alpha, lambda;
    std::optional<PriorPolicy> prior;
    std::string failure;
    std::optional<double> macro_f1;
    std::vector<std::optional<double>> recall;
};

struct FoldEvaluation
{
    Classifier method{};
    std::size_t group{}, k{};
    std::optional<double> alpha, lambda;
    std::optional<PriorPolicy> prior;
    std::vector<CovarianceDiagnostics> covariance;
    std::vector<std::size_t> training_counts;
    FeatureScaler scaler;
    std::string tuning_status, failure;
    ClassificationMetrics metrics;
    std::vector<ClassificationPrediction> predictions;
};

struct EvaluationTimings
{
    double scaling_seconds{}, knn_fit_seconds{}, knn_prediction_seconds{};
    double transformation_fit_seconds{}, transformation_application_seconds{};
    double class_statistics_seconds{}, discriminant_fit_seconds{}, discriminant_prediction_seconds{};
    double total_seconds{};
};

struct FoldDiagnostics
{
    FoldTraining training;
    std::vector<FoldQuery> queries;
    std::vector<KnnNeighbors> neighbors;
    DiscriminantStatistics statistics;
    std::map<std::pair<double, double>, RegularizedDiscriminantClassifier> models;
};

struct FoldPreprocessing
{
    std::size_t outer{};
    std::optional<std::size_t> inner;
    FeatureScaler scaler;
    FittedFeatureTransformation transformation;
    std::size_t training_rows{};
    std::string failure;
};

struct ClassificationDesign
{
    std::vector<IndependentGroup> groups;
    std::vector<NestedGroupedFold> folds;
    bool end_to_end_selection{};
};

struct ClassificationEvaluation
{
    std::vector<Element> classes;
    std::vector<IndependentGroup> groups;
    std::vector<NestedGroupedFold> folds;
    std::vector<CandidateResult> candidates;
    std::vector<FoldEvaluation> results;
    EvaluationTimings timings;
    std::vector<FoldDiagnostics> diagnostics;
    std::vector<FoldPreprocessing> preprocessing;
};

ClassificationEvaluation EvaluateClassification(const ClassificationDataset & dataset,
    std::vector<Element> classes, int jobs, bool diagnostics = false,
    FeatureRepresentation representation = FeatureRepresentation::F6, const ClassificationDesign * design = nullptr,
    TransformationPolicy policy = TransformationPolicy::T0);

std::vector<MetricObservation> EvaluationObservations(const ClassificationDataset & dataset,
    std::span<const Element> classes, std::span<const std::size_t> samples,
    std::span<const ClassificationPrediction> predictions);

} // namespace rhbm_gem::core::classifier

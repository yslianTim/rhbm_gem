#pragma once

#include <optional>
#include <span>
#include <string>
#include <vector>

namespace rhbm_gem::core::classifier {

struct ClassificationPrediction
{
    std::optional<std::size_t> predicted_class;
    std::vector<double> probabilities;
    std::vector<long double> log_probabilities;
    bool tie{};
    std::string failure;
};

struct MetricObservation
{
    std::optional<std::size_t> truth;
    bool complete_features{};
    bool classifier_eligible{};
    const ClassificationPrediction * prediction{};
};

struct ElementMetrics
{
    std::size_t support{}, complete{}, eligible{}, predicted{}, true_positive{}, assigned{};
    std::optional<double> precision, recall, f1, coverage, end_to_end_recall;
};

struct ClassificationMetrics
{
    std::size_t inventory{}, target{}, complete{}, eligible{}, predicted{}, failed{};
    std::size_t zero_true_probability{};
    std::vector<std::vector<std::size_t>> confusion;
    std::vector<ElementMetrics> elements;
    std::optional<double> accuracy, balanced_accuracy, macro_f1, brier;
    std::optional<long double> log_loss;
    bool infinite_log_loss{};
    std::optional<double> all_output_coverage, target_element_coverage, complete_case_coverage;
    std::optional<double> successful_prediction_coverage, end_to_end_accuracy, end_to_end_balanced_accuracy;
};

ClassificationMetrics ComputeClassificationMetrics(std::span<const MetricObservation> rows, std::size_t classes);

struct GroupMetricSummary
{
    std::size_t valid{}, unavailable{};
    std::optional<double> mean, median, standard_deviation;
};
GroupMetricSummary SummarizeGroups(std::span<const std::optional<double>> groups);

} // namespace rhbm_gem::core::classifier

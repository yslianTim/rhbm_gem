#pragma once

#include "core/classifier/FittedClassificationModel.hpp"

namespace rhbm_gem::core::classifier {

struct ClassificationOutcome
{
    std::optional<std::size_t> label, prediction;
};

struct ElementClassificationMetrics
{
    std::size_t support{};
    std::size_t true_positive{}, true_negative{}, false_positive{}, false_negative{};
    std::optional<double> recall, precision, balanced_accuracy, accuracy;
};

struct ClassificationEvaluationResult
{
    std::array<std::array<std::size_t, kClassificationClasses.size()>, kClassificationClasses.size()> confusion{};
    std::array<ElementClassificationMetrics, kClassificationClasses.size()> per_element{};
    std::optional<double> accuracy, balanced_accuracy, coverage, effective_accuracy;
    std::size_t requested_count{}, labeled_count{}, evaluated_count{}, correct_count{};
    std::size_t unavailable_count{}, excluded_label_count{};
};

ClassificationEvaluationResult EvaluateClassification(std::span<const ClassificationOutcome> outcomes);

} // namespace rhbm_gem::core::classifier

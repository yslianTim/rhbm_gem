#include "core/classifier/ClassificationEvaluation.hpp"

#include <numeric>

namespace rhbm_gem::core::classifier {
namespace {

std::optional<double> Ratio(std::size_t numerator, std::size_t denominator)
{
    if (!denominator) return {};
    return static_cast<double>(numerator) / static_cast<double>(denominator);
}

} // namespace

ClassificationEvaluationResult EvaluateClassification(std::span<const ClassificationOutcome> outcomes)
{
    ClassificationEvaluationResult result;
    result.requested_count = outcomes.size();
    for (const auto & [label, prediction] : outcomes)
    {
        if (!label || *label >= result.confusion.size()) continue;
        ++result.labeled_count;
        if (!prediction || *prediction >= result.confusion.size()) continue;
        ++result.evaluated_count;
        ++result.confusion[*label][*prediction];
        result.correct_count += *label == *prediction;
    }
    result.excluded_label_count = result.requested_count - result.labeled_count;
    result.unavailable_count = result.labeled_count - result.evaluated_count;
    result.coverage = Ratio(result.evaluated_count, result.labeled_count);
    result.effective_accuracy = Ratio(result.correct_count, result.labeled_count);
    result.accuracy = Ratio(result.correct_count, result.evaluated_count);

    double recall_sum{};
    std::size_t defined_recalls{};
    for (std::size_t i = 0; i < result.confusion.size(); ++i)
    {
        auto & metrics = result.per_element[i];
        const auto & row = result.confusion[i];
        metrics.support = std::accumulate(row.begin(), row.end(), std::size_t{});
        std::size_t predicted_count{};
        for (const auto & actual : result.confusion) predicted_count += actual[i];
        metrics.true_positive = row[i];
        metrics.false_positive = predicted_count - row[i];
        metrics.false_negative = metrics.support - row[i];
        metrics.true_negative = result.evaluated_count - metrics.support - metrics.false_positive;
        metrics.recall = Ratio(row[i], metrics.support);
        metrics.precision = Ratio(row[i], predicted_count);
        metrics.accuracy = Ratio(row[i] + metrics.true_negative, result.evaluated_count);
        const auto specificity = Ratio(metrics.true_negative, result.evaluated_count - metrics.support);
        if (metrics.recall)
        {
            recall_sum += *metrics.recall;
            ++defined_recalls;
            if (specificity) metrics.balanced_accuracy = (*metrics.recall + *specificity) / 2.;
        }
    }
    if (defined_recalls == result.confusion.size())
        result.balanced_accuracy = recall_sum / static_cast<double>(defined_recalls);
    return result;
}

} // namespace rhbm_gem::core::classifier

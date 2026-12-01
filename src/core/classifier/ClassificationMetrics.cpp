#include "core/classifier/ClassificationMetrics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace rhbm_gem::core::classifier {
namespace {

std::optional<double> Divide(std::size_t n, std::size_t d)
{
    return d ? std::optional{static_cast<double>(n) / static_cast<double>(d)} : std::nullopt;
}

bool ValidProbabilities(const ClassificationPrediction & prediction, std::size_t classes)
{
    if (prediction.probabilities.size() != classes ||
        (!prediction.log_probabilities.empty() && prediction.log_probabilities.size() != classes) ||
        !std::ranges::all_of(prediction.probabilities, [](double p) {
            return std::isfinite(p) && p >= 0 && p <= 1;
        })) return false;
    const auto sum = std::accumulate(prediction.probabilities.begin(), prediction.probabilities.end(), 0.0L);
    return std::abs(sum - 1) <= 16 * std::numeric_limits<double>::epsilon();
}

} // namespace

ClassificationMetrics ComputeClassificationMetrics(std::span<const MetricObservation> rows, std::size_t classes)
{
    ClassificationMetrics result;
    result.inventory = rows.size();
    result.confusion.assign(classes, std::vector<std::size_t>(classes));
    result.elements.resize(classes);
    long double brier{}, loss{};
    for (const auto & row : rows)
    {
        if (!row.truth) continue;
        const auto truth = *row.truth;
        auto & element = result.elements.at(truth);
        ++element.support;
        ++result.target;
        element.complete += row.complete_features;
        result.complete += row.complete_features;
        if (!row.classifier_eligible) continue;
        ++element.eligible;
        ++result.eligible;
        const auto * prediction = row.prediction;
        if (!prediction || !prediction->predicted_class || *prediction->predicted_class >= classes ||
            !ValidProbabilities(*prediction, classes))
        {
            ++result.failed;
            continue;
        }
        const auto decision = *prediction->predicted_class;
        const auto p = prediction->probabilities[truth];
        const auto log_p = prediction->log_probabilities.empty() ?
            (p > 0 ? std::log(static_cast<long double>(p)) : -std::numeric_limits<long double>::infinity()) :
            prediction->log_probabilities[truth];
        if (std::isnan(log_p) || log_p > 0)
        {
            ++result.failed;
            continue;
        }
        ++result.predicted;
        ++element.predicted;
        ++result.elements[decision].assigned;
        ++result.confusion[truth][decision];
        element.true_positive += decision == truth;
        result.zero_true_probability += p == 0;
        if (std::isfinite(log_p)) loss -= log_p;
        else result.infinite_log_loss = true;
        for (std::size_t i = 0; i < classes; ++i)
        {
            const long double error = static_cast<long double>(prediction->probabilities[i]) - (truth == i);
            brier += error * error;
        }
    }

    std::size_t correct{}, observed_classes{}, end_to_end_classes{};
    double recall{}, f1{}, end_to_end_recall{};
    for (auto & element : result.elements)
    {
        correct += element.true_positive;
        element.precision = Divide(element.true_positive, element.assigned);
        element.recall = Divide(element.true_positive, element.predicted);
        if (element.recall)
        {
            ++observed_classes;
            recall += *element.recall;
            element.f1 = Divide(2 * element.true_positive, element.assigned + element.predicted);
            f1 += *element.f1;
        }
        element.coverage = Divide(element.predicted, element.support);
        element.end_to_end_recall = Divide(element.true_positive, element.support);
        if (element.end_to_end_recall)
        {
            ++end_to_end_classes;
            end_to_end_recall += *element.end_to_end_recall;
        }
    }
    result.accuracy = Divide(correct, result.predicted);
    result.end_to_end_accuracy = Divide(correct, result.target);
    if (observed_classes)
    {
        result.balanced_accuracy = recall / static_cast<double>(observed_classes);
        result.macro_f1 = f1 / static_cast<double>(observed_classes);
    }
    if (end_to_end_classes)
        result.end_to_end_balanced_accuracy = end_to_end_recall / static_cast<double>(end_to_end_classes);
    if (result.predicted)
    {
        const auto count = static_cast<long double>(result.predicted);
        result.brier = static_cast<double>(brier / count);
        if (!result.infinite_log_loss)
        {
            if (std::isfinite(loss)) result.log_loss = loss / count;
            else result.infinite_log_loss = true;
        }
    }
    result.all_output_coverage = Divide(result.predicted, result.inventory);
    result.target_element_coverage = Divide(result.target, result.inventory);
    result.complete_case_coverage = Divide(result.complete, result.target);
    result.successful_prediction_coverage = Divide(result.predicted, result.eligible);
    return result;
}

GroupMetricSummary SummarizeGroups(std::span<const std::optional<double>> groups)
{
    GroupMetricSummary summary;
    std::vector<double> values;
    for (const auto & group : groups)
        if (group && std::isfinite(*group)) values.push_back(*group);
    summary.valid = values.size();
    summary.unavailable = groups.size() - values.size();
    if (values.empty()) return summary;
    std::ranges::sort(values);
    const auto count = static_cast<double>(values.size());
    summary.mean = std::accumulate(values.begin(), values.end(), 0.0) / count;
    summary.median = std::midpoint(values[(values.size() - 1) / 2], values[values.size() / 2]);
    double squares{};
    for (const auto value : values)
    {
        const auto delta = value - *summary.mean;
        squares += delta * delta;
    }
    summary.standard_deviation = std::sqrt(squares / count);
    return summary;
}

} // namespace rhbm_gem::core::classifier

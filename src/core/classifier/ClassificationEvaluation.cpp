#include "core/classifier/ClassificationEvaluation.hpp"
#include "core/classifier/ElementClassifier.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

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
    constexpr auto known = kClassificationClasses.size();
    std::size_t sulfur{}, sulfur_rejected{};
    for (const auto & [truth, prediction, status, candidate] : outcomes)
    {
        if (!IsUsableClassificationLabel(truth)) continue;
        const auto actual = ClassificationLabel(truth).value_or(known);
        const auto column = status == PredictionStatus::Predicted ? prediction.value() :
            (status == PredictionStatus::Unknown ? known : status == PredictionStatus::Ambiguous ? known + 1 : known + 2);
        ++result.confusion.at(actual).at(column);
        ++result.labeled_count;
        result.closed_correct += actual < known && candidate == actual;
        if (truth == Element::SULFUR)
        {
            ++sulfur;
            sulfur_rejected += status == PredictionStatus::Unknown;
        }
    }
    result.excluded_label_count = outcomes.size() - result.labeled_count;

    std::size_t known_support{}, known_predicted{}, known_correct{}, known_rejected{};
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
        metrics.true_negative = result.labeled_count - metrics.support - metrics.false_positive;
        if (metrics.support)
        {
            metrics.recall = Ratio(row[i], metrics.support);
            metrics.precision = Ratio(row[i], predicted_count);
            metrics.accuracy = Ratio(row[i] + metrics.true_negative, result.labeled_count);
            const auto specificity = Ratio(metrics.true_negative, result.labeled_count - metrics.support);
            if (specificity) metrics.balanced_accuracy = (*metrics.recall + *specificity) / 2.;
        }
        if (i < known)
        {
            known_support += metrics.support;
            known_predicted += std::accumulate(row.begin(), row.begin() + known, std::size_t{});
            known_correct += row[i];
            known_rejected += row[known];
        }
        result.ambiguous_count += row[known + 1];
        result.unavailable_count += row[known + 2];
    }
    const auto & other = result.confusion[known];
    const auto & other_metrics = result.per_element[known];
    result.closed_accuracy = Ratio(result.closed_correct, known_support);
    result.known_coverage = Ratio(known_predicted, known_support);
    result.known_effective_accuracy = Ratio(known_correct, known_support);
    result.known_false_rejection = Ratio(known_rejected, known_support);
    result.known_abstention = Ratio(known_support - known_predicted, known_support);
    result.unknown_recall = other_metrics.recall;
    result.unknown_precision = Ratio(other[known], known_rejected + other[known]);
    result.unknown_false_acceptance = Ratio(std::accumulate(other.begin(), other.begin() + known, std::size_t{}),
        other_metrics.support);
    result.sulfur_unknown_recall = Ratio(sulfur_rejected, sulfur);
    return result;
}

StratifiedClassificationEvaluation EvaluateClassificationByChain(const ModelObject & model,
    std::span<const ElementPrediction> predictions)
{
    std::vector<ClassificationOutcome> all, main_chain, side_chain;
    all.reserve(predictions.size());
    for (const auto & prediction : predictions)
    {
        const auto & atom = *model.FindAtomPtr(prediction.serial);
        const ClassificationOutcome outcome{atom.GetElement(), prediction.element, prediction.status, prediction.candidate};
        all.push_back(outcome);
        auto & stratum = atom.IsMainChainAtom() ? main_chain : side_chain;
        stratum.push_back(outcome);
    }
    return {EvaluateClassification(all), EvaluateClassification(main_chain), EvaluateClassification(side_chain)};
}

} // namespace rhbm_gem::core::classifier

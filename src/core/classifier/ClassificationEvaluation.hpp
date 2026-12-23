#pragma once

#include "core/classifier/ClassificationFeatures.hpp"
#include "core/classifier/OpenSetRejection.hpp"

namespace rhbm_gem::core::classifier {

struct ElementPrediction;

struct ClassificationOutcome
{
    Element truth;
    std::optional<std::size_t> prediction;
    PredictionStatus status;
    std::optional<std::size_t> candidate{};
};

struct ElementClassificationMetrics
{
    std::size_t support{};
    std::size_t true_positive{}, true_negative{}, false_positive{}, false_negative{};
    std::optional<double> recall, precision, balanced_accuracy, accuracy;
};

struct ClassificationEvaluationResult
{
    std::array<std::array<std::size_t, 6>, 4> confusion{};
    std::array<ElementClassificationMetrics, 4> per_element{};
    std::optional<double> known_coverage, known_effective_accuracy, known_false_rejection, known_abstention;
    std::optional<double> unknown_recall, unknown_precision, unknown_false_acceptance, sulfur_unknown_recall;
    std::optional<double> closed_accuracy;
    std::size_t closed_correct{};
    std::size_t labeled_count{}, excluded_label_count{}, ambiguous_count{}, unavailable_count{};
};

struct StratifiedClassificationEvaluation
{
    ClassificationEvaluationResult all, main_chain, side_chain;
};

inline bool IsUsableClassificationLabel(Element element)
{
    return element >= Element::HELIUM && element <= Element::THORIUM;
}

ClassificationEvaluationResult EvaluateClassification(std::span<const ClassificationOutcome> outcomes);
StratifiedClassificationEvaluation EvaluateClassificationByChain(const ModelObject & model,
    std::span<const ElementPrediction> predictions);

} // namespace rhbm_gem::core::classifier

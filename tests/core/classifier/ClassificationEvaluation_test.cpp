#include "core/classifier/ClassificationEvaluation.hpp"

#include <gtest/gtest.h>

namespace rhbm_gem::core::classifier {
namespace {

TEST(ClassificationEvaluation, SeparatesOtherGroundTruthAndThreeAbstentionStatuses)
{
    using enum PredictionStatus;
    const ClassificationOutcome outcomes[]{
        {Element::CARBON, 0, Predicted}, {Element::CARBON, {}, Unknown},
        {Element::NITROGEN, {}, Ambiguous}, {Element::OXYGEN, {}, Unavailable},
        {Element::SULFUR, {}, Unknown}, {Element::PHOSPHORUS, 0, Predicted},
        {Element::UNK, 0, Predicted}};
    const auto result = EvaluateClassification(outcomes);
    EXPECT_EQ(result.confusion[0], (std::array<std::size_t, 6>{1, 0, 0, 1, 0, 0}));
    EXPECT_EQ(result.confusion[3], (std::array<std::size_t, 6>{1, 0, 0, 1, 0, 0}));
    EXPECT_EQ(result.labeled_count, 6u);
    EXPECT_EQ(result.ambiguous_count, 1u);
    EXPECT_EQ(result.unavailable_count, 1u);
    EXPECT_EQ(result.excluded_label_count, 1u);
    EXPECT_EQ(result.known_coverage, .25);
    EXPECT_EQ(result.known_effective_accuracy, .25);
    EXPECT_EQ(result.known_false_rejection, .25);
    EXPECT_EQ(result.known_abstention, .75);
    EXPECT_EQ(result.unknown_recall, .5);
    EXPECT_EQ(result.unknown_precision, .5);
    EXPECT_EQ(result.unknown_false_acceptance, .5);
    EXPECT_EQ(result.sulfur_unknown_recall, 1.);

    const auto & carbon = result.per_element[0];
    EXPECT_EQ(carbon.support, 2u);
    EXPECT_EQ(carbon.true_positive, 1u);
    EXPECT_EQ(carbon.true_negative, 3u);
    EXPECT_EQ(carbon.false_positive, 1u);
    EXPECT_EQ(carbon.false_negative, 1u);
    EXPECT_EQ(carbon.recall, .5);
    EXPECT_EQ(carbon.precision, .5);
    EXPECT_EQ(carbon.balanced_accuracy, .625);
    EXPECT_EQ(carbon.accuracy, 4. / 6.);
}

TEST(ClassificationEvaluation, KeepsZeroDenominatorsUndefined)
{
    const ClassificationOutcome outcomes[]{{Element::CARBON, {}, PredictionStatus::Unavailable}};
    const auto result = EvaluateClassification(outcomes);
    EXPECT_EQ(result.per_element[0].recall, 0.);
    EXPECT_FALSE(result.per_element[0].balanced_accuracy);
    EXPECT_FALSE(result.per_element[1].recall);
    EXPECT_FALSE(result.per_element[1].precision);
    EXPECT_FALSE(result.per_element[1].accuracy);
    EXPECT_FALSE(result.unknown_recall);
    EXPECT_FALSE(result.unknown_precision);
    EXPECT_FALSE(result.sulfur_unknown_recall);
    EXPECT_EQ(result.known_coverage, 0.);
    EXPECT_EQ(result.known_effective_accuracy, 0.);
    EXPECT_FALSE(EvaluateClassification({}).known_coverage);
}

} // namespace
} // namespace rhbm_gem::core::classifier

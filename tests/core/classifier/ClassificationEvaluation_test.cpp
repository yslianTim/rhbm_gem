#include "core/classifier/ClassificationEvaluation.hpp"

#include <gtest/gtest.h>

namespace rhbm_gem::core::classifier {
namespace {

TEST(ClassificationEvaluation, SeparatesMulticlassOneVsRestAndAvailability)
{
    const ClassificationOutcome outcomes[]{{0,0}, {0,1}, {0,2}, {1,0}, {1,1}, {2,2}, {3,3}, {3,{}}, {{},0}};
    const auto result = EvaluateClassification(outcomes);
    EXPECT_EQ(result.confusion[0], (std::array<std::size_t, 4>{1, 1, 1, 0}));
    EXPECT_EQ(result.requested_count, 9u);
    EXPECT_EQ(result.labeled_count, 8u);
    EXPECT_EQ(result.evaluated_count, 7u);
    EXPECT_EQ(result.unavailable_count, 1u);
    EXPECT_EQ(result.excluded_label_count, 1u);
    EXPECT_EQ(result.correct_count, 4u);
    EXPECT_EQ(result.accuracy, 4. / 7.);
    EXPECT_EQ(result.balanced_accuracy, (1. / 3. + .5 + 1. + 1.) / 4.);
    EXPECT_EQ(result.coverage, 7. / 8.);
    EXPECT_EQ(result.effective_accuracy, .5);

    const auto & carbon = result.per_element[0];
    EXPECT_EQ(carbon.support, 3u);
    EXPECT_EQ(carbon.true_positive, 1u);
    EXPECT_EQ(carbon.true_negative, 3u);
    EXPECT_EQ(carbon.false_positive, 1u);
    EXPECT_EQ(carbon.false_negative, 2u);
    EXPECT_EQ(carbon.recall, 1. / 3.);
    EXPECT_EQ(carbon.precision, .5);
    EXPECT_EQ(carbon.balanced_accuracy, (1. / 3. + .75) / 2.);
    EXPECT_EQ(carbon.accuracy, 4. / 7.);
}

TEST(ClassificationEvaluation, KeepsZeroDenominatorsUndefined)
{
    const ClassificationOutcome outcomes[]{{0,0}, {1,{}}, {4,0}, {0,4}};
    const auto result = EvaluateClassification(outcomes);
    EXPECT_EQ(result.per_element[0].recall, 1.);
    EXPECT_FALSE(result.per_element[0].balanced_accuracy);
    EXPECT_FALSE(result.per_element[1].recall);
    EXPECT_FALSE(result.per_element[1].precision);
    EXPECT_FALSE(result.balanced_accuracy);
    EXPECT_EQ(result.per_element[1].accuracy, 1.);

    const ClassificationOutcome unavailable[]{{0,{}}};
    const auto no_predictions = EvaluateClassification(unavailable);
    EXPECT_FALSE(no_predictions.accuracy);
    EXPECT_EQ(no_predictions.coverage, 0.);
    EXPECT_EQ(no_predictions.effective_accuracy, 0.);
    const auto empty = EvaluateClassification({});
    EXPECT_FALSE(empty.coverage);
    EXPECT_FALSE(empty.effective_accuracy);
}

} // namespace
} // namespace rhbm_gem::core::classifier

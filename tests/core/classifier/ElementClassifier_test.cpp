#include "core/classifier/ElementClassifier.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>

namespace rhbm_gem::core::classifier {
namespace {

ClassificationFeatures FrozenQuery()
{
    return {.serial = 1, .geometry = std::array{1.4872477937452058, 1.4872477937452058},
        .own_signal = std::array{0.64341026692534786, 1.0071813368848008, -0.38759531490198401}};
}

TEST(ElementClassifier, PreservesTheFrozenCandidateAndRequiresBothFeatureViews)
{
    const ElementClassifier classifier(FittedClassificationModel::LoadBundled());
    auto features = FrozenQuery();
    const auto prediction = classifier.Predict(features);
    EXPECT_EQ(prediction.candidate, 1u);
    EXPECT_EQ(prediction.raw_votes, (ClassValues{8. / 15., 7. / 15., 0.}));
    EXPECT_DOUBLE_EQ(prediction.adjusted_scores[1], 0.62314995637636517);
    EXPECT_DOUBLE_EQ(prediction.nonconformity.geometry[1], 1.7779096626180246e-05);
    EXPECT_DOUBLE_EQ(prediction.nonconformity.integrated[1], 1.0143516195468854);

    features.own_signal.reset();
    const auto unavailable = classifier.Predict(features);
    EXPECT_EQ(unavailable.status, PredictionStatus::Unavailable);
    EXPECT_EQ(unavailable.failure_reason, "query-signal-unavailable");
    EXPECT_FALSE(unavailable.element);
    EXPECT_FALSE(unavailable.candidate);
}

TEST(ElementClassifier, SeparatesAvailabilityFromNumericalErrors)
{
    const ElementClassifier classifier(FittedClassificationModel::LoadBundled());
    const auto unavailable = classifier.Predict(ClassificationFeatures{.serial = 2});
    EXPECT_EQ(unavailable.status, PredictionStatus::Unavailable);
    EXPECT_FALSE(unavailable.element);
    EXPECT_EQ(unavailable.failure_reason, "query-geometry-unavailable");
    auto invalid = FrozenQuery();
    invalid.geometry->front() = std::numeric_limits<double>::infinity();
    EXPECT_THROW(classifier.Predict(invalid), std::runtime_error);
}

TEST(ElementClassifier, ReproducesFrozenDecimalFeatureBoundary)
{
    const std::array geometry{4.0928179957585975, 1.2265276189307805};
    const std::array signal{0.4301278736790587, 1.0726611183595278, -0.05139071765723284};
    auto expected = DecodeClassificationFeatures(geometry, signal);
    expected[0] /= 2.;
    EXPECT_EQ(DecodeElementFeatures(geometry, signal), expected);
}

TEST(ElementClassifier, KeepsScientificFieldsAndInputOrderAcrossWorkerCounts)
{
    const ElementClassifier classifier(FittedClassificationModel::LoadBundled());
    std::array queries{FrozenQuery(), FrozenQuery(), ClassificationFeatures{.serial = 3}};
    queries[1].serial = 2;
    queries[1].own_signal.reset();
    const auto reference = classifier.Predict(queries, 1);
    for (const int jobs : {2, 4})
    {
        const auto actual = classifier.Predict(queries, jobs);
        ASSERT_EQ(reference.size(), actual.size());
        for (std::size_t i = 0; i < actual.size(); ++i)
        {
            EXPECT_EQ(actual[i].serial, reference[i].serial);
            EXPECT_EQ(actual[i].element, reference[i].element);
            EXPECT_EQ(actual[i].status, reference[i].status);
            EXPECT_EQ(actual[i].candidate, reference[i].candidate);
            EXPECT_EQ(actual[i].rejection.compatibility, reference[i].rejection.compatibility);
            EXPECT_EQ(actual[i].nonconformity.geometry, reference[i].nonconformity.geometry);
            EXPECT_EQ(actual[i].nonconformity.integrated, reference[i].nonconformity.integrated);
            EXPECT_EQ(actual[i].failure_reason, reference[i].failure_reason);
            EXPECT_EQ(actual[i].raw_votes, reference[i].raw_votes);
            EXPECT_EQ(actual[i].adjusted_scores, reference[i].adjusted_scores);
        }
    }
}

TEST(OpenSetRejection, UsesTheCompleteClassPopulationAndKeepsExactCutoffTies)
{
    std::vector<FeatureVector> references;
    std::vector<std::size_t> labels;
    for (std::size_t label = 0; label < 3; ++label)
        for (std::size_t i = 0; i < 15; ++i)
        {
            references.push_back({static_cast<double>(label), 0., static_cast<double>(i), 0., 0.});
            labels.push_back(label);
        }
    const auto scores = ScoreOpenSet({}, references, labels);
    EXPECT_EQ(scores.integrated, (ClassValues{0., 1., 4.}));
    EXPECT_EQ(scores.geometry, scores.integrated);
    const RejectionCalibration cutoffs{.cutoffs = {0., .5, 3.}};
    const auto accepted = DecideOpenSet(scores, 0, cutoffs, cutoffs);
    EXPECT_EQ(accepted.status, PredictionStatus::Predicted);
    EXPECT_EQ(accepted.compatibility[0], .5);
    EXPECT_EQ(DecideOpenSet(scores, 1, cutoffs, cutoffs).status, PredictionStatus::Ambiguous);
    auto outside = scores;
    outside.geometry[0] = std::nextafter(0., 1.);
    EXPECT_EQ(DecideOpenSet(outside, 0, cutoffs, cutoffs).status, PredictionStatus::Unknown);
    EXPECT_THROW(ScoreOpenSet({1.e200}, references, labels), std::runtime_error);
    EXPECT_THROW(ScoreOpenSet({1.e-200}, references, labels), std::runtime_error);
    EXPECT_THROW(ScoreOpenSet({}, std::span(references).first(44), std::span(labels).first(44)), std::invalid_argument);
}

TEST(OpenSetRejection, FitsTheEmpiricalOrderStatisticAndValidatesClassCalibration)
{
    std::array<std::vector<double>, 3> samples;
    for (auto & group : samples)
    {
        group.resize(100, 4.);
        group[0] = 8.;
        group[1] = 7.;
    }
    EXPECT_EQ(FitRejectionCalibration(samples, RejectionView::Integrated).cutoffs, (ClassValues{4., 4., 4.}));
    EXPECT_EQ(FitRejectionCalibration(samples, RejectionView::Geometry).cutoffs, (ClassValues{7., 7., 7.}));
    samples[0].clear();
    EXPECT_THROW(FitRejectionCalibration(samples, RejectionView::Geometry), std::invalid_argument);
    samples[0].push_back(std::numeric_limits<double>::infinity());
    EXPECT_THROW(FitRejectionCalibration(samples, RejectionView::Geometry), std::invalid_argument);
}

} // namespace
} // namespace rhbm_gem::core::classifier

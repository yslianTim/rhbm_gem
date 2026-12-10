#include "core/classifier/ElementClassifier.hpp"
#include "support/CommandTestHelpers.hpp"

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

TEST(ElementClassifier, PreservesFrozenLegacyCandidateAndBothRejectionScores)
{
    const ElementClassifier classifier(FittedClassificationModel::Load(
        command_test::ProjectRootPath() / "resources/models/element_prediction_v4.json"));
    auto features = FrozenQuery();
    const auto prediction = classifier.Predict(features);
    EXPECT_EQ(prediction.candidate, 1u);
    EXPECT_EQ(prediction.raw_votes, (ClassValues{8. / 15., 7. / 15., 0.}));
    EXPECT_DOUBLE_EQ(prediction.adjusted_scores[1], 0.62314995637636517);
    EXPECT_DOUBLE_EQ(prediction.legacy_geometry_nonconformity.value()[1], 1.7779096626180246e-05);
    EXPECT_DOUBLE_EQ(prediction.integrated_nonconformity[1], 1.0143516195468854);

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
            EXPECT_FALSE(actual[i].legacy_geometry_nonconformity);
            EXPECT_EQ(actual[i].integrated_nonconformity, reference[i].integrated_nonconformity);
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
    // The nearest reference in the five-dimensional view can be outside the Geometry candidates.
    references.insert(references.begin(), 30, FeatureVector{0., 0., 10., 0., 0.});
    labels.insert(labels.begin(), 30, 0);
    const auto scores = ScoreIntegratedRejection({}, references, labels);
    EXPECT_EQ(scores, (ClassValues{0., 1., 4.}));
    const RejectionCalibration cutoffs{.cutoffs = {0., .5, 3.}};
    const auto accepted = DecideIntegratedRejection(scores, 0, cutoffs);
    EXPECT_EQ(accepted.status, PredictionStatus::Predicted);
    EXPECT_EQ(accepted.compatibility[0], .5);
    EXPECT_EQ(DecideIntegratedRejection(scores, 1, cutoffs).status, PredictionStatus::Ambiguous);
    EXPECT_EQ(DecideIntegratedRejection(scores, 2, RejectionCalibration{.cutoffs = {0., 1., 4.}}).compatible,
        (std::array{true, true, true}));
    auto outside = scores;
    outside[0] = std::nextafter(0., 1.);
    EXPECT_EQ(DecideIntegratedRejection(outside, 0, cutoffs).status, PredictionStatus::Unknown);
    EXPECT_THROW(ScoreIntegratedRejection({1.e200}, references, labels), std::runtime_error);
    EXPECT_THROW(ScoreIntegratedRejection({1.e-200}, references, labels), std::runtime_error);
    EXPECT_THROW(ScoreIntegratedRejection({std::numeric_limits<double>::quiet_NaN()}, references, labels), std::runtime_error);
    EXPECT_THROW(ScoreIntegratedRejection({}, std::span(references).first(60), std::span(labels).first(60)), std::invalid_argument);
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
    EXPECT_EQ(FitRejectionCalibration(samples, .035).cutoffs, (ClassValues{4., 4., 4.}));
    EXPECT_EQ(FitRejectionCalibration(samples, .01).cutoffs, (ClassValues{7., 7., 7.}));
    EXPECT_EQ(EmpiricalQuantileRank(0., 100), 100u);
    EXPECT_EQ(EmpiricalQuantileRank(std::nextafter(1., 0.), 100), 1u);
    EXPECT_EQ(EmpiricalQuantileRank(.25, 4), 3u);
    EXPECT_EQ(EmpiricalQuantileRank(std::nextafter(.25, 0.), 4), 3u);
    EXPECT_EQ(EmpiricalQuantileRank(.25 - 0x1p-52, 4), 4u);
    EXPECT_THROW(EmpiricalQuantileRank(1., 100), std::invalid_argument);
    EXPECT_THROW(EmpiricalQuantileRank(-.1, 100), std::invalid_argument);
    EXPECT_THROW(EmpiricalQuantileRank(std::numeric_limits<double>::quiet_NaN(), 100), std::invalid_argument);
    EXPECT_THROW(EmpiricalQuantileRank(.035, 0), std::invalid_argument);
    samples[0].clear();
    EXPECT_THROW(FitRejectionCalibration(samples, .01), std::invalid_argument);
    samples[0].push_back(std::numeric_limits<double>::infinity());
    EXPECT_THROW(FitRejectionCalibration(samples, .01), std::invalid_argument);
}

TEST(OpenSetRejection, UsesEqualFamilyMassAtAnExactCdfBoundary)
{
    const std::array<std::string, 3> families{"lacZ", "huc", "lacZ"};
    const auto weights = FamilyWeightDenominators(families);
    ASSERT_EQ(weights, (std::vector<std::size_t>{4, 2, 4}));
    std::array<CalibrationClassScores, 3> sources;
    for (std::size_t label = 0; label < 3; ++label)
    {
        sources[0][label].assign(100, 1.);
        sources[1][label] = {8., 2., 2., 2., 2., 2., 2., 2., 2., 2.};
        sources[2][label] = {1., 2., 2.};
    }
    // The mass at score 2 is exactly 0.95. The larger source cannot pull it down to 1.
    const auto boundary = FitFamilyBalancedRejectionCalibration(sources, weights);
    EXPECT_EQ(boundary.cutoffs, (ClassValues{2., 2., 2.}));
    EXPECT_EQ(boundary.support, (ClassSupport{113, 113, 113}));
    sources[1][0].pop_back();
    EXPECT_EQ(FitFamilyBalancedRejectionCalibration(sources, weights).cutoffs, (ClassValues{8., 2., 2.}));
    std::swap(sources[0], sources[2]);
    EXPECT_EQ(FitFamilyBalancedRejectionCalibration(sources, weights).cutoffs, (ClassValues{8., 2., 2.}));
    EXPECT_THROW(FitFamilyBalancedRejectionCalibration(sources, std::array<std::size_t, 3>{4, 4, 4}), std::invalid_argument);
    sources[0][0].clear();
    EXPECT_THROW(FitFamilyBalancedRejectionCalibration(sources, weights), std::invalid_argument);
    sources[0][0].push_back(std::numeric_limits<double>::quiet_NaN());
    EXPECT_THROW(FitFamilyBalancedRejectionCalibration(sources, weights), std::invalid_argument);
}

TEST(OpenSetRejection, MatchesTheUnweightedQuantileForOneSource)
{
    const std::array<double, 20> scores{20., 19., 18., 17., 16., 15., 14., 13., 12., 11.,
        10., 9., 8., 7., 6., 5., 4., 3., 2., 1.};
    const std::vector<double> samples(scores.begin(), scores.end());
    const std::array<CalibrationClassScores, 1> sources{CalibrationClassScores{samples, samples, samples}};
    const auto weighted = FitFamilyBalancedRejectionCalibration(sources, std::array<std::size_t, 1>{1});
    EXPECT_EQ(weighted.cutoffs, FitRejectionCalibration(sources.front(), .05).cutoffs);
    EXPECT_EQ(weighted.cutoffs, (ClassValues{19., 19., 19.}));
}

} // namespace
} // namespace rhbm_gem::core::classifier

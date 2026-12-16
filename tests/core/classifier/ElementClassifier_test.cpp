#include "core/classifier/ElementClassifier.hpp"
#include "support/CommandTestHelpers.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>

namespace rhbm_gem::core::classifier {
namespace {

ClassificationFeatures FrozenQuery()
{
    return {.serial = 1, .geometry = std::array{1.4872477937452058, 1.4872477937452058},
        .own_signal = std::array{0.64341026692534786, 1.0071813368848008, -0.38759531490198401}};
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

TEST(ElementClassifier, UniformVotesMatchGlobalFiveDimensionalFullSort)
{
    const ElementClassifier classifier(FittedClassificationModel::LoadBundled());
    const auto & model = classifier.Model();
    const auto & state = model.Integrated();
    const auto query = FrozenQuery();
    const auto x = state.Transform(*query.geometry, *query.own_signal);
    std::vector<std::pair<double, std::size_t>> distances;
    for (const auto & point : state.references)
    {
        double squared{};
        for (std::size_t i = 0; i < x.size(); ++i)
        {
            const auto delta = x[i] - point[i];
            squared += delta * delta;
        }
        distances.emplace_back(squared, distances.size());
    }
    std::ranges::sort(distances);
    ClassValues votes{};
    for (std::size_t i = 0; i < 15; ++i)
        ++votes[model.Identities()[distances[i].second].label];
    for (auto & vote : votes) vote /= 15.;
    EXPECT_EQ(classifier.Predict(query).raw_votes, votes);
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
    // Matching both geometry coordinates does not imply a small integrated distance.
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

TEST(OpenSetRejection, ExcludesTheEntireReconstructionAndOtherClassesDuringTraining)
{
    std::array<ReconstructionReferences, 3> sources;
    sources[0][0] = {{}, {.1}};
    sources[1][0] = {{2.}};
    sources[1][1] = {{}};
    sources[2][0] = {{0., 0., 0., 0., 1.}};
    EXPECT_EQ(ScoreTrainingNonconformity({}, sources, 0, 0), 1.);
    EXPECT_THROW(ScoreTrainingNonconformity({}, sources, 1, 1), std::invalid_argument);
    EXPECT_THROW(ScoreTrainingNonconformity({1.e200}, sources, 0, 0), std::runtime_error);
    EXPECT_THROW(ScoreTrainingNonconformity({1.e-200}, sources, 0, 0), std::runtime_error);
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
    EXPECT_EQ(weighted.cutoffs, (ClassValues{19., 19., 19.}));
    EXPECT_EQ(weighted.support, (ClassSupport{20, 20, 20}));
}

} // namespace
} // namespace rhbm_gem::core::classifier

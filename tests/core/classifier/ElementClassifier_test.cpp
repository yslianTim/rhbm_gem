#include "core/classifier/ElementClassifier.hpp"

#include <gtest/gtest.h>

#include <bit>
#include <cstdint>
#include <limits>

namespace rhbm_gem::core::classifier {
namespace {

ClassificationFeatures FrozenQuery()
{
    return {.serial = 1, .geometry = std::array{1.457175692907336, 1.457175692907336},
        .own_signal = std::array{0.22146439756221714, 1.001938950761154, 1.0}};
}

TEST(ElementClassifier, PreservesFrozenIntegratedAndFullGeometryDecisions)
{
    const ElementClassifier classifier(FittedClassificationModel::LoadBundled());
    const auto check_first = [&](const KnnNeighbor & neighbor, int serial, double distance) {
        const auto & reference = classifier.Model().Identities()[neighbor.sample_index];
        EXPECT_EQ(reference.accession, "6Z9E");
        EXPECT_EQ(reference.serial, serial);
        EXPECT_DOUBLE_EQ(neighbor.squared_distance, distance);
    };
    auto features = FrozenQuery();
    ClassificationTrace trace;
    const auto integrated = classifier.Predict(features, &trace);
    EXPECT_EQ(integrated.branch, ClassificationBranch::Integrated);
    EXPECT_EQ(integrated.element, 1u);
    EXPECT_EQ(integrated.raw_votes, (std::array{1. / 15., 13. / 15., 1. / 15., 0.}));
    EXPECT_DOUBLE_EQ(integrated.adjusted_scores[1], 0.9087376783601756);
    ASSERT_EQ(trace.candidates.size(), 51u);
    ASSERT_EQ(trace.neighbors.size(), 15u);
    check_first(trace.candidates.front(), 1257, 4.833044391376157e-05);
    check_first(trace.neighbors.front(), 939, 6.451629516637361);

    features.own_signal.reset();
    const auto fallback = classifier.Predict(features, &trace);
    EXPECT_EQ(fallback.branch, ClassificationBranch::GeometryFallback);
    EXPECT_EQ(fallback.failure_reason, "query-signal-unavailable");
    EXPECT_EQ(fallback.element, 1u);
    EXPECT_EQ(fallback.raw_votes, (std::array{7. / 15., 8. / 15., 0., 0.}));
    EXPECT_DOUBLE_EQ(fallback.adjusted_scores[1], 0.6834869497619324);
    ASSERT_EQ(trace.neighbors.size(), 15u);
    check_first(trace.neighbors.front(), 1257, 4.833044391376157e-05);
}

TEST(ElementClassifier, SeparatesAvailabilityFromNumericalErrors)
{
    const ElementClassifier classifier(FittedClassificationModel::LoadBundled());
    const auto unavailable = classifier.Predict(ClassificationFeatures{.serial = 2});
    EXPECT_EQ(unavailable.branch, ClassificationBranch::Unavailable);
    EXPECT_FALSE(unavailable.element);
    EXPECT_EQ(unavailable.failure_reason, "query-geometry-unavailable");
    auto invalid = FrozenQuery();
    invalid.geometry->front() = std::numeric_limits<double>::infinity();
    EXPECT_THROW(classifier.Predict(invalid), std::runtime_error);
    EXPECT_TRUE(AllowsGeometryFallback("missing-geometry-candidate"));
    EXPECT_TRUE(AllowsGeometryFallback("insufficient-eligible-geometry-candidates"));
    EXPECT_TRUE(AllowsGeometryFallback("missing-training-class"));
    EXPECT_FALSE(AllowsGeometryFallback("nonfinite-query-coordinate"));
    EXPECT_FALSE(AllowsGeometryFallback("squared-distance-bound-overflow"));
}

TEST(ElementClassifier, ReproducesFrozenDecimalFeatureBoundary)
{
    const auto model = FittedClassificationModel::LoadBundled();
    const auto features = model.Integrated().Transform(
        {4.0928179957585975, 1.2265276189307805},
        std::array{0.4301278736790587, 1.0726611183595278, -0.05139071765723284});
    const std::array<std::uint64_t, 5> frozen{
        0x3fe59d6b1996329aULL, 0xbfe7e6f494a352d6ULL, 0xc0033baca0f2ea91ULL,
        0x3fed82f31175d289ULL, 0x3fefc286f4db180eULL};
    for (std::size_t i = 0; i < frozen.size(); ++i)
        EXPECT_EQ(std::bit_cast<std::uint64_t>(features[i]), frozen[i]);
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
            EXPECT_EQ(actual[i].branch, reference[i].branch);
            EXPECT_EQ(actual[i].failure_reason, reference[i].failure_reason);
            EXPECT_EQ(actual[i].raw_votes, reference[i].raw_votes);
            EXPECT_EQ(actual[i].adjusted_scores, reference[i].adjusted_scores);
        }
    }
}

} // namespace
} // namespace rhbm_gem::core::classifier

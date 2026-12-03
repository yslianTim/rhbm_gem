#include "core/classifier/KnnClassifier.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <tuple>

namespace rhbm_gem::core::classifier {
namespace {

std::vector<KnnNeighbor> FullSort(std::span<const FeatureVector> points, std::span<const std::size_t> labels,
    std::span<const std::size_t> ids, const FeatureVector & query, std::size_t dimensions, std::size_t k)
{
    std::vector<KnnNeighbor> rows;
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        const auto distance = std::inner_product(query.begin(), query.begin() + static_cast<std::ptrdiff_t>(dimensions),
            points[i].begin(), 0.0, std::plus<>(), [](double a, double b) {
                const auto d = a - b;
                return d * d;
            });
        rows.push_back({distance, ids[i], labels[i]});
    }
    std::ranges::sort(rows, [](const auto & a, const auto & b) {
        return std::pair{a.squared_distance, a.sample_index} < std::pair{b.squared_distance, b.sample_index};
    });
    rows.resize(k);
    return rows;
}

auto VoteFor(const KnnClassifier & model, const FeatureVector & features, std::size_t k)
{
    return model.Vote(model.Nearest(features, k), k);
}

} // namespace

TEST(KnnClassifierTest, CanonicalBoundaryTiesAndUniformVoting)
{
    const std::array<FeatureVector, 4> points{{{-1, 0}, {1, 0}, {1, 0}, {0, 3}}};
    const std::array<std::size_t, 4> labels{1, 0, 1, 0}, ids{7, 8, 2, 3};
    const auto model = KnnClassifier::Fit(points, labels, ids, 2, 2);
    const FeatureVector query{};
    const auto nearest = model.Nearest(query, 4);
    ASSERT_EQ(nearest.rows, FullSort(points, labels, ids, query, 2, 4));
    EXPECT_EQ(nearest.rows[0].sample_index, 2u);
    EXPECT_EQ(nearest.rows[1].sample_index, 7u);
    EXPECT_EQ(VoteFor(model, query, 1).proportions, (std::vector<double>{0, 1}));
    const auto all = VoteFor(model, query, 4);
    EXPECT_EQ(all.predicted_class, 0u);
    EXPECT_TRUE(all.tie);
    EXPECT_EQ(all.proportions, (std::vector<double>{.5, .5}));
    EXPECT_EQ(VoteFor(model, query, 0).failure, "k-out-of-range");
    EXPECT_EQ(VoteFor(model, query, 5).failure, "k-out-of-range");
    const auto tied = VoteFor(model, FeatureVector{1, 0}, 1);
    EXPECT_EQ(tied.predicted_class, 1u);
}

TEST(KnnClassifierTest, FiveDimensionsMatchFullSortAcrossSizesAndReversedTrainingOrder)
{
    std::vector<FeatureVector> points(151);
    std::mt19937 engine{42};
    std::uniform_int_distribution<int> draw(-3, 3);
    for (auto & point : points) for (auto & value : point) value = draw(engine);
    std::vector<std::size_t> labels(points.size()), ids(points.size());
    std::iota(ids.begin(), ids.end(), 1100);
    for (std::size_t i = 0; i < points.size(); ++i) labels[i] = i % 5 == 0 ? 1 : 0;
    const auto model = KnnClassifier::Fit(points, labels, ids, 5, 2);
    std::ranges::reverse(points);
    std::ranges::reverse(labels);
    std::ranges::reverse(ids);
    const auto reordered = KnnClassifier::Fit(points, labels, ids, 5, 2);
    for (int i = 0; i < 20; ++i)
    {
        FeatureVector query;
        for (auto & coordinate : query) coordinate = draw(engine);
        for (const auto k : {std::size_t{1}, std::size_t{15}, points.size()})
        {
            const auto oracle = FullSort(points, labels, ids, query, 5, k);
            EXPECT_EQ(model.Nearest(query, k).rows, oracle);
            EXPECT_EQ(reordered.Nearest(query, k).rows, oracle);
        }
    }
}

TEST(KnnClassifierTest, ReportsUnsafeDistancesAndMasksInactiveCoordinates)
{
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    const auto largest = std::numeric_limits<double>::max();
    const auto tiny = std::numeric_limits<double>::denorm_min();
    const std::array<std::size_t, 2> labels{0, 1}, ids{7, 3};
    const std::array<FeatureVector, 2> points{{{0, nan}, {1, largest}}};
    const auto model = KnnClassifier::Fit(points, labels, ids, 1, 2);
    EXPECT_EQ(VoteFor(model, FeatureVector{0, largest}, 1).predicted_class, 0u);
    EXPECT_EQ(VoteFor(model, FeatureVector{nan}, 1).failure, "nonfinite-query-coordinate");
    EXPECT_EQ(VoteFor(model, FeatureVector{largest}, 1).failure, "squared-distance-bound-overflow");
    EXPECT_EQ(VoteFor(model, FeatureVector{tiny}, 1).failure, "nonzero-coordinate-gap-squares-below-normal-range");
    EXPECT_THROW(KnnClassifier::Fit(points, labels, labels, 2, 2), std::invalid_argument);
}

TEST(KnnClassifierTest, WeightedRerankingMatchesAnalyticOracleAndChecksRange)
{
    const std::array<FeatureVector, 4> points{{{1., 4.}, {-1., 4.}, {2., 0.}, {-2., 0.}}};
    const std::array<KnnNeighbor, 4> candidates{{{1., 0, 1}, {1., 1, 0}, {4., 2, 0}, {4., 3, 1}}};
    const std::array scales{1., .5};
    const auto rank = [&](const FeatureVector & query) {
        return RerankKnnCandidates(candidates, 3, query, points, scales);
    };
    EXPECT_EQ(rank({}).rows, (std::vector<KnnNeighbor>{{4., 2, 0}, {4., 3, 1}, {5., 0, 1}}));
    EXPECT_EQ(rank({std::numeric_limits<double>::max()}).failure, "squared-distance-bound-overflow");
    EXPECT_EQ(rank({0., std::numeric_limits<double>::min()}).failure,
        "nonzero-coordinate-gap-squares-below-normal-range");
    EXPECT_EQ(RerankKnnCandidates(candidates, 3, {}, std::span(points).first(3), scales).failure,
        "missing-geometry-candidate");
    EXPECT_EQ(RerankKnnCandidates(std::span(candidates).first(2), 3, {}, points, scales).failure,
        "insufficient-eligible-geometry-candidates");
}

} // namespace rhbm_gem::core::classifier

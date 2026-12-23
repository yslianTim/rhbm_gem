#include "core/classifier/KnnClassifier.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <limits>
#include <numeric>

namespace rhbm_gem::core::classifier {
namespace {

TEST(KnnClassifierTest, OneGlobalScanMatchesFullSortAndFindsCompatibleNitrogenAtRankFifty)
{
    const auto model = FittedClassificationModel::LoadBundled();
    const auto ids = model.Identities();
    const auto & points = model.Integrated().references;
    ASSERT_EQ(ids[2].accession, "22FX");
    ASSERT_EQ(ids[2].serial, 3);
    const auto & query = points[2];
    const auto nearest = KnnClassifier(points).Nearest(query, points, ids);
    EXPECT_EQ(nearest.visited, 94045u);

    std::vector<std::pair<double, std::size_t>> sorted;
    for (const auto & point : points)
    {
        const auto distance = std::inner_product(query.begin(), query.end(), point.begin(), 0., std::plus<>(),
            [](double a, double b) { return (a - b) * (a - b); });
        sorted.emplace_back(distance, sorted.size());
    }
    std::ranges::sort(sorted);
    for (std::size_t i = 0; i < nearest.rows.size(); ++i)
    {
        EXPECT_EQ(nearest.rows[i].sample_index, sorted[i].second);
        EXPECT_DOUBLE_EQ(nearest.rows[i].squared_distance, sorted[i].first);
    }
    const std::array<std::size_t, 3> ranks{1, 50, 25704};
    for (std::size_t label = 0; label < ranks.size(); ++label)
    {
        const auto first = std::ranges::find_if(sorted, [&](const auto & row) { return ids[row.second].label == label; });
        ASSERT_NE(first, sorted.end());
        EXPECT_EQ(static_cast<std::size_t>(first - sorted.begin()) + 1, ranks[label]);
        EXPECT_EQ(nearest.minimum_squared[label], first->first);
    }
    EXPECT_EQ(ids[sorted[49].second].accession, "6Z6U");
    EXPECT_EQ(ids[sorted[49].second].serial, 2684);
    EXPECT_EQ(nearest.minimum_squared[1], 1.1393024313453328);
    EXPECT_EQ(nearest.Vote(), (ClassValues{1., 0., 0.}));
    const auto decision = DecideIntegratedRejection(nearest.minimum_squared, 0, model.IntegratedCalibration());
    EXPECT_EQ(decision.status, PredictionStatus::Predicted);
    EXPECT_EQ(decision.compatible, (std::array{true, true, false}));
}

TEST(KnnClassifierTest, BreaksBoundaryTiesByCanonicalRowAndReversesEightToSevenVoteWithFrozenPriors)
{
    std::array<FeatureVector, 16> points{};
    std::array<ClassificationReferenceIdentity, 16> ids;
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        points[i].front() = .1;
        points[i].back() = i % 2 ? -.3 : .3;
        ids[i] = {"A", static_cast<int>(i + 1), i < 8 ? 0u : (i < 15 ? 1u : 2u)};
    }
    const auto nearest = KnnClassifier(points).Nearest({}, points, ids);
    for (std::size_t i = 0; i < nearest.rows.size(); ++i) EXPECT_EQ(nearest.rows[i].sample_index, i);
    // Fusing the final multiplication and addition would lower the score by one ULP.
    EXPECT_EQ(nearest.minimum_squared, (ClassValues{.1, .1, .1}));
    auto scores = nearest.Vote();
    EXPECT_EQ(scores, (ClassValues{8. / 15., 7. / 15., 0.}));
    AdjustKnnPriors(scores, {55734. / 94045., 15574. / 94045., 22737. / 94045.});
    EXPECT_GT(scores[1], scores[0]);
    EXPECT_DOUBLE_EQ(scores[0] + scores[1], 1.);
    EXPECT_EQ(scores[2], 0.);
}

TEST(KnnClassifierTest, RejectsNonfiniteCoordinatesOverflowAndSubnormalSquaredGaps)
{
    std::array<FeatureVector, 15> points{};
    std::array<ClassificationReferenceIdentity, 15> ids{};
    const KnnClassifier search(points);
    for (const FeatureVector & query : {FeatureVector{std::numeric_limits<double>::quiet_NaN()},
        FeatureVector{1.e200}, FeatureVector{1.e154, 1.e154}, FeatureVector{1.e-200}})
        EXPECT_THROW(search.Nearest(query, points, ids), std::runtime_error);
}

} // namespace
} // namespace rhbm_gem::core::classifier

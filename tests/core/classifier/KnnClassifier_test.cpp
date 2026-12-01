#include "core/classifier/ClassificationEvaluation.hpp"
#include "core/classifier/KnnClassifier.hpp"
#include "../../../resources/tools/developer/KnnNeighborhoodStudy.hpp"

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

ClassificationDataset MakeEvaluationFixture(std::size_t groups)
{
    ClassificationDataset dataset;
    for (std::size_t g = 0; g < groups; ++g)
    {
        dataset.sources.emplace_back().validation_group = "g" + std::to_string(g);
        for (std::size_t i = 0; i < 8; ++i)
        {
            auto & sample = dataset.samples.emplace_back();
            sample.source_index = g;
            sample.element = i < 4 ? Element::CARBON : Element::OXYGEN;
            sample.joint_run_id = "known-run";
            auto & quality = sample.quality;
            quality.role = FittingRole::OutputTarget;
            quality.joint_qualification = quality.local_convergence = quality.parameter_validity =
                quality.reconstruction = JointCheckStatus::Passed;
            sample.local_features.features[0] = static_cast<double>(i * 4 + g);
        }
    }
    return dataset;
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
    EXPECT_EQ(model.Predict(query, 1).probabilities, (std::vector<double>{0, 1}));
    const auto all = model.Predict(query, 4);
    EXPECT_EQ(all.predicted_class, 0u);
    EXPECT_TRUE(all.tie);
    EXPECT_EQ(all.probabilities, (std::vector<double>{.5, .5}));
    EXPECT_EQ(model.Predict(query, 0).failure, "k-out-of-range");
    EXPECT_EQ(model.Predict(query, 5).failure, "k-out-of-range");
    const auto tied = model.Predict(FeatureVector{1, 0}, 1);
    EXPECT_EQ(tied.predicted_class, 1u);
}

TEST(KnnClassifierTest, TenDimensionsMatchFullSortAcrossSizesAndReversedTrainingOrder)
{
    std::vector<FeatureVector> points(151);
    std::mt19937 engine{42};
    std::uniform_int_distribution<int> draw(-3, 3);
    for (auto & point : points) for (auto & value : point) value = draw(engine);
    std::vector<std::size_t> labels(points.size()), ids(points.size());
    std::iota(ids.begin(), ids.end(), 1100);
    for (std::size_t i = 0; i < points.size(); ++i) labels[i] = i % 5 == 0 ? 1 : 0;
    const auto model = KnnClassifier::Fit(points, labels, ids, 10, 2);
    std::ranges::reverse(points);
    std::ranges::reverse(labels);
    std::ranges::reverse(ids);
    const auto reordered = KnnClassifier::Fit(points, labels, ids, 10, 2);
    for (int i = 0; i < 20; ++i)
    {
        FeatureVector query;
        for (auto & coordinate : query) coordinate = draw(engine);
        for (const auto k : {std::size_t{1}, std::size_t{15}, points.size()})
        {
            const auto oracle = FullSort(points, labels, ids, query, 10, k);
            EXPECT_EQ(model.Nearest(query, k).rows, oracle);
            EXPECT_EQ(reordered.Nearest(query, k).rows, oracle);
        }
    }
}

TEST(KnnClassifierTest, DiagnosticLabelFindsBothCategoriesWithoutAffectingVotes)
{
    const std::array<FeatureVector, 4> points{{{0}, {1}, {3}, {4}}};
    const std::array<std::size_t, 4> labels{0, 0, 1, 1}, ids{1, 2, 3, 4};
    const auto model = KnnClassifier::Fit(points, labels, ids, 1, 2);
    const FeatureVector query{};
    const auto before = model.Nearest(query, 1);
    const auto audit = model.Nearest(query, 1, 1);
    ASSERT_EQ(audit.rows, before.rows);
    EXPECT_EQ(audit.nearest_same, (KnnNeighbor{9., 3, 1}));
    EXPECT_EQ(audit.nearest_different, (KnnNeighbor{0., 1, 0}));
    EXPECT_EQ(model.Vote(audit, 1).probabilities, model.Vote(before, 1).probabilities);
}

TEST(KnnClassifierTest, ReportsUnsafeDistancesAndMasksInactiveCoordinates)
{
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    const auto largest = std::numeric_limits<double>::max();
    const auto tiny = std::numeric_limits<double>::denorm_min();
    const std::array<std::size_t, 2> labels{0, 1}, ids{7, 3};
    const std::array<FeatureVector, 2> points{{{0, nan}, {1, largest}}};
    const auto model = KnnClassifier::Fit(points, labels, ids, 1, 2);
    EXPECT_EQ(model.Predict(FeatureVector{0, largest}, 1).predicted_class, 0u);
    EXPECT_EQ(model.Predict(FeatureVector{nan}, 1).failure, "nonfinite-query-coordinate");
    EXPECT_EQ(model.Predict(FeatureVector{largest}, 1).failure, "squared-distance-bound-overflow");
    EXPECT_EQ(model.Predict(FeatureVector{tiny}, 1).failure, "nonzero-coordinate-gap-squares-below-normal-range");
    EXPECT_THROW(KnnClassifier::Fit(points, labels, labels, 2, 2), std::invalid_argument);
}

TEST(KnnClassifierTest, WeightedGapDistanceMatchesAnalyticOracleAndChecksRange)
{
    const std::array<FeatureVector,4> points{{{1.,4.},{-1.,4.},{2.,0.},{-2.,0.}}};
    const std::array<std::size_t,4> labels{1,0,0,1}, ids{7,2,9,1};
    const std::array scales{1.,.5};
    const auto model = KnnClassifier::Fit(points,labels,ids,2,2,scales);
    const auto predicted = model.Nearest({},4);
    const std::vector<KnnNeighbor> expected{{4.,1,1},{4.,9,0},{5.,2,0},{5.,7,1}};
    EXPECT_EQ(predicted.rows, expected);
    EXPECT_EQ(model.Nearest({},1).rows.front(), expected.front());
    EXPECT_EQ(model.Nearest({std::numeric_limits<double>::max()},1).failure, "squared-distance-bound-overflow");
    EXPECT_EQ(model.Nearest({0.,std::numeric_limits<double>::min()},1).failure,
        "nonzero-coordinate-gap-squares-below-normal-range");
    EXPECT_THROW(KnnClassifier::Fit(points,labels,ids,2,2,std::array{1.,0.}), std::invalid_argument);
}

TEST(KnnClassifierTest, BlockEndpointStatePreservesNeighborsAndRawVotingAcrossThreads)
{
    auto data = MakeEvaluationFixture(4);
    for (std::size_t i = 0; i < data.samples.size(); ++i)
    {
        auto & f = data.samples[i].local_features.features;
        f[2] = static_cast<double>(i % 7);
        f[4] = static_cast<double>(i % 3);
        f[7] = static_cast<double>(i % 11);
    }
    const std::array classes{Element::CARBON,Element::OXYGEN};
    const auto groups = BuildIndependentGroups(data);
    const auto folds = BuildGroupedFolds(groups);
    const auto & fold = folds[0].outer;
    const auto prepared = study::PrepareBlockFolds(data, study::WithoutPeeling(data), fold, classes, TransformationPolicy::T0);
    for (const auto weights : {study::BlockWeights{0.,0.}, study::BlockWeights{1.,0.}, study::BlockWeights{1.,1.},
                               study::BlockWeights{.5,.1}})
    {
        const auto & state = prepared[study::BlockMask(weights)];
        const auto metric = study::PackedMetric(state.training.scaler, weights);
        const auto model = study::FitBlockKnn(state.training, metric);
        ASSERT_TRUE(model);
        const auto reference = study::SearchBlockKnn(*model, metric, state.queries, 5, 1);
        const auto direct = KnnClassifier::Fit(state.training.features, state.training.labels,
            state.training.sample_indices, state.training.scaler.dimensions, classes.size());
        for (int threads : {1,2,4})
        {
            const auto actual = study::SearchBlockKnn(*model, metric, state.queries, 5, threads);
            for (std::size_t i = 0; i < actual.size(); ++i)
            {
                EXPECT_EQ(actual[i].rows, reference[i].rows);
                for (const auto k : {1u,3u,5u})
                {
                    const auto first = model->Vote(actual[i], k);
                    const auto second = model->Vote(reference[i], k);
                    EXPECT_EQ(first.predicted_class, second.predicted_class);
                    EXPECT_EQ(first.probabilities, second.probabilities);
                    if (weights.peeling == 1. || weights == study::BlockWeights{})
                    {
                        const auto old = direct.Nearest(*state.queries[i].features, 5);
                        EXPECT_EQ(old.rows, actual[i].rows);
                        EXPECT_EQ(direct.Vote(old,k).probabilities, first.probabilities);
                    }
                }
            }
        }
    }
    const auto & scaler = prepared[3].training.scaler;
    const auto geometry = study::PackedMetric(scaler, {});
    EXPECT_EQ(geometry.dimensions, 1u);
    FeatureVector query;
    query.fill(std::numeric_limits<double>::infinity());
    query[0] = 2.;
    EXPECT_EQ(geometry.Pack(query)[0], 2.);
    EXPECT_EQ(geometry.Pack(query)[1], 0.);
}

TEST(KnnClassifierTest, HeldOutRowsDoNotChangeInnerWeightedPreprocessing)
{
    auto data = MakeEvaluationFixture(4);
    const std::array classes{Element::CARBON,Element::OXYGEN};
    const auto groups = BuildIndependentGroups(data);
    const auto fold = BuildGroupedFolds(groups).front();
    const auto inner = fold.inner.front();
    const auto before = study::PrepareBlockFolds(data, study::WithoutPeeling(data), inner, classes, TransformationPolicy::T2);
    for (const auto i : fold.outer.test)
    {
        data.samples[i].element = Element::SULFUR;
        data.samples[i].local_features.features.fill(std::numeric_limits<double>::max());
    }
    const auto after = study::PrepareBlockFolds(data, study::WithoutPeeling(data), inner, classes, TransformationPolicy::T2);
    for (std::size_t mask = 0; mask < before.size(); ++mask)
    {
        EXPECT_EQ(before[mask].training.features, after[mask].training.features);
        EXPECT_EQ(before[mask].training.labels, after[mask].training.labels);
        for (std::size_t i = 0; i < before[mask].queries.size(); ++i)
            EXPECT_EQ(before[mask].queries[i].features, after[mask].queries[i].features);
    }
    const auto grid = study::BlockGrid();
    ASSERT_EQ(grid.size(), 25u);
    EXPECT_EQ(grid.front(), study::BlockWeights{});
    EXPECT_EQ(grid[1], (study::BlockWeights{.01,0.}));
}

TEST(KnnClassifierTest, OuterTestLabelsCannotChangeTuningAndJobsProduceIdenticalPredictions)
{
    auto data = MakeEvaluationFixture(4);
    const std::vector classes{Element::CARBON, Element::OXYGEN};
    const auto reference = EvaluateClassification(data, classes, 1);
    ASSERT_EQ(reference.results.size(), 32u);
    ASSERT_EQ(reference.results[1].tuning_status, "selected-by-inner-groups");
    const auto expected = reference.results[1];
    ASSERT_EQ(expected.metrics.predicted, 8u);
    for (const int jobs : {2, 4})
    {
        const auto compared = EvaluateClassification(data, classes, jobs);
        ASSERT_EQ(compared.results.size(), reference.results.size());
        for (std::size_t r = 0; r < reference.results.size(); ++r)
        {
            const auto & actual = compared.results[r];
            ASSERT_EQ(actual.predictions.size(), reference.results[r].predictions.size());
            EXPECT_EQ(actual.k, reference.results[r].k);
            for (std::size_t i = 0; i < actual.predictions.size(); ++i)
            {
                EXPECT_EQ(actual.predictions[i].predicted_class, reference.results[r].predictions[i].predicted_class);
                EXPECT_EQ(actual.predictions[i].probabilities, reference.results[r].predictions[i].probabilities);
            }
        }
    }
    for (const auto i : reference.folds[0].outer.test)
        data.samples[i].element = data.samples[i].element == Element::CARBON ? Element::OXYGEN : Element::CARBON;
    const auto mutated = EvaluateClassification(data, classes, 1);
    EXPECT_EQ(mutated.results[1].k, expected.k);
    EXPECT_EQ(mutated.results[1].scaler.columns[0].denominator, expected.scaler.columns[0].denominator);
    for (std::size_t i = 0; i < expected.predictions.size(); ++i)
        EXPECT_EQ(mutated.results[1].predictions[i].probabilities, expected.predictions[i].probabilities);
    ASSERT_EQ(mutated.candidates.size(), reference.candidates.size());
    for (std::size_t i = 0; i < reference.candidates.size() && reference.candidates[i].outer == 0; ++i)
        EXPECT_EQ(mutated.candidates[i].balanced_accuracy, reference.candidates[i].balanced_accuracy);
}

TEST(KnnClassifierTest, FixedFallbackCapsKAndReportsMissingOuterTrainingClasses)
{
    auto data = MakeEvaluationFixture(2);
    const std::vector classes{Element::CARBON, Element::OXYGEN};
    auto result = EvaluateClassification(data, classes, 1);
    ASSERT_EQ(result.results[1].method, Classifier::Knn);
    EXPECT_EQ(result.results[1].k, 8u);
    EXPECT_EQ(result.results[1].tuning_status, "fallback-insufficient-independent-groups");
    EXPECT_TRUE(result.candidates.empty());
    for (std::size_t i = 8; i < data.samples.size(); ++i) data.samples[i].element = Element::CARBON;
    result = EvaluateClassification(data, classes, 1);
    EXPECT_EQ(result.results[1].failure, "missing-training-class");
    EXPECT_EQ(result.results[1].metrics.failed, 8u);
}

} // namespace rhbm_gem::core::classifier

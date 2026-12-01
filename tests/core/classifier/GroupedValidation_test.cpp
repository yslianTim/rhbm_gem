#include "core/classifier/ClassificationEvaluation.hpp"
#include "core/classifier/GroupedValidation.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>

namespace rhbm_gem::core::classifier {
namespace {

const std::array classes{Element::CARBON, Element::OXYGEN};

ClassificationDataset Fixture()
{
    ClassificationDataset data;
    for (std::size_t group = 0; group < 4; ++group)
    {
        auto & source = data.sources.emplace_back();
        source.validation_group = "structure-" + std::to_string(group);
        source.metadata.emplace();
        source.metadata->model_sha256 = "model-" + std::to_string(group);
        source.metadata->map_sha256 = "map-" + std::to_string(group);
        for (std::size_t element = 0; element < classes.size(); ++element)
        {
            auto & sample = data.samples.emplace_back();
            sample.element = classes[element];
            sample.source_index = group;
            sample.joint_run_id = "joint";
            sample.quality.role = FittingRole::OutputTarget;
            sample.quality.joint_qualification = sample.quality.local_convergence =
                sample.quality.parameter_validity = sample.quality.reconstruction = JointCheckStatus::Passed;
            sample.local_features.features[0] = static_cast<double>(group * 3 + element);
        }
    }
    return data;
}

} // namespace

TEST(GroupedValidationTest, UnionOfFingerprintsFamiliesAndDeclaredGroupsIsTransitive)
{
    auto data = Fixture();
    data.sources[0].metadata->map_sha256 = data.sources[1].metadata->map_sha256;
    data.sources[1].map_family = data.sources[2].map_family = "canonical-map";
    data.sources[2].metadata->model_sha256 = data.sources[3].metadata->model_sha256;
    data.sources.push_back(data.sources[3]);
    data.sources.back().metadata.reset();
    auto groups = BuildIndependentGroups(data);
    ASSERT_EQ(groups.size(), 1u);
    EXPECT_EQ(groups[0].sources, (std::vector<std::size_t>{0, 1, 2, 3, 4}));
    EXPECT_EQ(groups[0].samples.size(), 8u);
    EXPECT_TRUE(BuildGroupedFolds(groups)[0].outer.training.empty());
}

TEST(GroupedValidationTest, EachGroupIsHeldOutOnceAndOuterTestIsAbsentFromInnerFolds)
{
    const auto groups = BuildIndependentGroups(Fixture());
    const auto folds = BuildGroupedFolds(groups);
    ASSERT_EQ(folds.size(), 4u);
    for (std::size_t i = 0; i < folds.size(); ++i)
    {
        const auto & fold = folds[i];
        ASSERT_EQ(fold.outer.held_out_group, i);
        EXPECT_EQ(fold.outer.test, groups[i].samples);
        EXPECT_EQ(fold.outer.training.size(), 6u);
        ASSERT_EQ(fold.inner.size(), 3u);
        for (const auto & inner : fold.inner)
        {
            EXPECT_NE(inner.held_out_group, i);
            EXPECT_EQ(inner.test, groups[inner.held_out_group].samples);
            EXPECT_EQ(inner.training.size(), 4u);
            for (const auto test : fold.outer.test)
            {
                EXPECT_TRUE(std::ranges::find(inner.training, test) == inner.training.end());
                EXPECT_TRUE(std::ranges::find(inner.test, test) == inner.test.end());
                EXPECT_TRUE(std::ranges::find(fold.outer.training, test) == fold.outer.training.end());
            }
        }
    }
}

TEST(GroupedValidationTest, HeldOutLabelsAndFeaturesCannotFitAScaler)
{
    auto data = Fixture();
    const auto fold = BuildGroupedFolds(BuildIndependentGroups(data)).front();
    const auto & inner = fold.inner.front();
    const auto outer_before = PrepareFoldTraining(data, fold.outer.training, classes);
    const auto inner_before = PrepareFoldTraining(data, inner.training, classes);
    ASSERT_TRUE(outer_before.failure.empty());
    ASSERT_TRUE(inner_before.failure.empty());
    ASSERT_EQ(outer_before.scaler.dimensions, 1u);

    for (const auto test : fold.outer.test)
    {
        data.samples[test].local_features.features[0] = 1000;
        data.samples[test].local_features.features[1] = 700;
        data.samples[test].element = Element::NITROGEN;
    }
    const auto outer_after = PrepareFoldTraining(data, fold.outer.training, classes);
    EXPECT_EQ(outer_before.features, outer_after.features);
    EXPECT_EQ(outer_before.labels, outer_after.labels);
    const auto held_out = PrepareFoldQueries(data, fold.outer.test, outer_after.scaler);
    ASSERT_TRUE(held_out.front().features);
    EXPECT_EQ(held_out.front().features->at(1), 0.0);

    for (const auto test : inner.test)
        data.samples[test].local_features.features[0] = -1000;
    const auto inner_after = PrepareFoldTraining(data, inner.training, classes);
    EXPECT_EQ(inner_before.features, inner_after.features);
    EXPECT_EQ(inner_before.labels, inner_after.labels);
    data.samples[inner.training.front()].element = Element::NITROGEN;
    data.samples[inner.training.back() - 1].element = Element::NITROGEN;
    EXPECT_EQ(PrepareFoldTraining(data, inner.training, classes).failure, "missing-training-class");
}

TEST(GroupedValidationTest, ScalerHandlesZeroMadHalfUlpAndExtremeHeldOutValues)
{
    FeatureVector zero{}, one{}, two{};
    one[0] = 1;
    two[0] = 2;
    const auto scaler = FitFeatureScaler(std::array{zero, zero, zero, one, two});
    EXPECT_TRUE(scaler.columns[0].zero_mad_fallback);
    EXPECT_DOUBLE_EQ(TransformFeatures(two, scaler)[0], 2 / (1.5 * kMadNormalConsistencyFactor));
    EXPECT_THROW(FitFeatureScaler(std::array{zero, zero}), MadScalingError);

    const auto max = std::numeric_limits<double>::max();
    const auto min = std::numeric_limits<double>::denorm_min();
    FeatureVector low{}, high{}, extreme{};
    low[0] = std::nextafter(max, 0.0);
    high[0] = max;
    auto extreme_scaler = FitFeatureScaler(std::array{low, high});
    EXPECT_DOUBLE_EQ(TransformFeatures(low, extreme_scaler)[0], -1 / kMadNormalConsistencyFactor);
    EXPECT_DOUBLE_EQ(TransformFeatures(high, extreme_scaler)[0], 1 / kMadNormalConsistencyFactor);

    low[0] = min;
    high[0] = 2 * min;
    extreme[0] = max;
    extreme_scaler = FitFeatureScaler(std::array{low, high});
    EXPECT_THROW(TransformFeatures(extreme, extreme_scaler), MadScalingError);
}

TEST(GroupedValidationTest, CandidateNeedsCompleteInnerScoresAndTiesUseDeclaredOrder)
{
    const std::vector<std::vector<std::optional<double>>> scores{
        {0.5, 0.75}, {0.75, 0.5}, {1, std::nullopt}, {1}};
    EXPECT_EQ(SelectGroupedCandidate(scores, 2), 0u);
    EXPECT_FALSE(SelectGroupedCandidate(scores, 1));
    EXPECT_FALSE(SelectGroupedCandidate(scores, 3));
}

TEST(GroupedValidationTest, CanonicalRepresentationsSelectAndPackOnlyTheirActiveColumns)
{
    const std::array<std::vector<std::size_t>, 6> expected{{
        {0, 1}, {0, 1, 2, 3}, {4, 5, 6}, {7, 8, 9}, {4, 5, 6, 7, 8, 9}, {0, 1, 2, 3, 4, 5, 6, 7, 8, 9}}};
    FeatureVector low{}, high{}, held_out{};
    for (std::size_t j = 0; j < high.size(); ++j)
        low[j] = high[j] = held_out[j] = static_cast<double>(j + 1);
    for (std::size_t j = 0; j < high.size(); ++j)
        if (j != 1) high[j] += 2;
    for (std::size_t i = 0; i < expected.size(); ++i)
    {
        const auto r = kFeatureRepresentations[i];
        EXPECT_TRUE(std::ranges::equal(FeatureIndices(r), expected[i]));
        const auto scaler = FitFeatureScaler(std::array{low, high}, r);
        EXPECT_EQ(scaler.dimensions, expected[i].size() - static_cast<std::size_t>(std::ranges::count(expected[i], 1u)));
        for (std::size_t j = 0; j < high.size(); ++j)
            if (std::ranges::find(expected[i], j) == expected[i].end())
                held_out[j] = std::numeric_limits<double>::quiet_NaN();
        held_out[1] = 100;
        EXPECT_EQ(TransformFeatures(held_out, scaler), TransformFeatures(low, scaler));
        held_out = low;
    }
    EXPECT_EQ(TransformFeatures(high, FitFeatureScaler(std::array{low, high})),
        TransformFeatures(high, FitFeatureScaler(std::array{low, high}, FeatureRepresentation::F6)));
}

TEST(GroupedValidationTest, RepresentationStudyKeepsF6EligibilityAndCommonNestedFolds)
{
    auto data = Fixture();
    for (std::size_t i = 0; i < data.samples.size(); ++i)
        for (std::size_t j = 1; j < kLocalFittingFeatureCount; ++j)
            data.samples[i].local_features.features[j] = static_cast<double>((i + 1) * (j + 1));
    data.samples.front().missing.set(9);
    ClassificationDesign design;
    design.groups = BuildIndependentGroups(data);
    design.folds = BuildGroupedFolds(design.groups);
    for (const auto representation : kFeatureRepresentations)
    {
        const auto run = EvaluateClassification(data, {classes.begin(), classes.end()}, 1, true, representation, &design);
        ASSERT_EQ(run.preprocessing.size(), 16u);
        EXPECT_EQ(run.folds[0].outer.test, design.folds[0].outer.test);
        EXPECT_EQ(run.folds[0].inner[0].training, design.folds[0].inner[0].training);
        EXPECT_EQ(run.results[1].metrics.eligible, 1u);
        EXPECT_EQ(run.results[1].metrics.predicted, 1u);
        EXPECT_EQ(run.results[1].scaler.dimensions, FeatureIndices(representation).size());
        EXPECT_EQ(run.results[1].predictions[0].failure, "feature-or-source-ineligible");
    }
}

TEST(ClassificationMetricsTest, FailureAndMissingLabelsRemainInTheCoverageDenominators)
{
    const ClassificationPrediction correct{0, {.75, .25, 0.}, {}, false, {}};
    const ClassificationPrediction wrong{0, {1., 0., 0.}, {}, false, {}};
    const std::array rows{
        MetricObservation{0, true, true, &correct}, MetricObservation{1, true, true, &wrong},
        MetricObservation{1, true, true, nullptr}, MetricObservation{std::nullopt, true, false, nullptr},
        MetricObservation{0, false, false, nullptr}};
    const auto metrics = ComputeClassificationMetrics(rows, 3);
    EXPECT_EQ(metrics.confusion, (std::vector<std::vector<std::size_t>>{{1, 0, 0}, {1, 0, 0}, {0, 0, 0}}));
    EXPECT_EQ(metrics.inventory, 5u);
    EXPECT_EQ(metrics.target, 4u);
    EXPECT_EQ(metrics.eligible, 3u);
    EXPECT_EQ(metrics.failed, 1u);
    EXPECT_EQ(metrics.predicted, 2u);
    EXPECT_EQ(metrics.accuracy, .5);
    EXPECT_EQ(metrics.balanced_accuracy, .5);
    ASSERT_TRUE(metrics.macro_f1);
    EXPECT_DOUBLE_EQ(*metrics.macro_f1, 1. / 3);
    EXPECT_EQ(metrics.brier, 1.0625);
    EXPECT_EQ(metrics.zero_true_probability, 1u);
    EXPECT_TRUE(metrics.infinite_log_loss);
    EXPECT_FALSE(metrics.log_loss);
    EXPECT_EQ(metrics.all_output_coverage, .4);
    EXPECT_EQ(metrics.target_element_coverage, .8);
    EXPECT_EQ(metrics.complete_case_coverage, .75);
    EXPECT_EQ(metrics.successful_prediction_coverage, 2. / 3);
    EXPECT_EQ(metrics.end_to_end_accuracy, .25);
    EXPECT_EQ(metrics.end_to_end_balanced_accuracy, .25);
    EXPECT_FALSE(metrics.elements[1].precision);
    EXPECT_EQ(metrics.elements[1].recall, 0);
    EXPECT_FALSE(metrics.elements[2].recall);
}

TEST(ClassificationMetricsTest, ReportsFiniteLossAndSummarizesGroupsEqually)
{
    const ClassificationPrediction prediction{0, {.75, .25}, {}, false, {}};
    const auto metric = ComputeClassificationMetrics(std::array{MetricObservation{0, true, true, &prediction}}, 2);
    ASSERT_TRUE(metric.log_loss);
    EXPECT_NEAR(*metric.log_loss, -std::log(.75L), 1e-15);
    const auto summary = SummarizeGroups(std::array<std::optional<double>, 3>{.25, .75, std::nullopt});
    EXPECT_EQ(summary.valid, 2u);
    EXPECT_EQ(summary.unavailable, 1u);
    EXPECT_EQ(summary.mean, .5);
    EXPECT_EQ(summary.median, .5);
    EXPECT_EQ(summary.standard_deviation, .25);
}

} // namespace rhbm_gem::core::classifier

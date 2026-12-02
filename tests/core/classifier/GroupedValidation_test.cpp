#include "core/classifier/ClassificationEvaluation.hpp"
#include "core/classifier/GroupedValidation.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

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

TEST(GroupedValidationTest, PerturbationFloorUsesTrainingRowsAndFittedUnits)
{
    auto data = Fixture();
    auto & research = data.research.emplace();
    research.names = {"near-constant", "constant"};
    for (std::size_t i = 0; i < data.samples.size(); ++i)
        research.rows.emplace_back(FeatureVector{1. + static_cast<double>(i) * 1e-9, 3.});
    const auto folds = BuildGroupedFolds(BuildIndependentGroups(data));
    const auto & fold = folds.front().outer;
    const auto s0 = PrepareFoldTraining(data, fold.training, classes);
    ASSERT_TRUE(s0.failure.empty()) << s0.failure;
    ASSERT_EQ(s0.scaler.dimensions, 1u);

    research.perturbations.resize(data.samples.size());
    for (std::size_t i : fold.test)
        research.perturbations[i] = FeatureVector{1e10, 1e10};
    const auto missing = PrepareFoldTraining(data, fold.training, classes);
    EXPECT_EQ(missing.features, s0.features);
    EXPECT_FALSE(missing.scaler.columns[0].perturbation_scale);

    for (std::size_t i : fold.training)
        research.perturbations[i] = FeatureVector{research.rows[i]->at(0) + 0.125, 1e10};
    const auto s1 = PrepareFoldTraining(data, fold.training, classes);
    ASSERT_TRUE(s1.failure.empty()) << s1.failure;
    EXPECT_DOUBLE_EQ(static_cast<double>(s1.scaler.columns[0].denominator), 1.4826 * 0.125);
    EXPECT_EQ(s1.scaler.columns[0].denominator_before_floor, s0.scaler.columns[0].denominator);
    EXPECT_FALSE(s1.scaler.columns[1].active);
    EXPECT_FALSE(s1.scaler.columns[1].perturbation_scale);
    EXPECT_LT(std::abs(s1.features.front()[0]), std::abs(s0.features.front()[0]));

    research.asinh_columns.set(0);
    const auto robust = PrepareFoldTraining(data, fold.training, classes);
    ASSERT_TRUE(robust.failure.empty()) << robust.failure;
    ASSERT_TRUE(robust.scaler.columns[0].perturbation_scale);
    const auto floor = std::scalbn(*robust.scaler.columns[0].perturbation_scale, robust.scaler.columns[0].exponent);
    std::vector<double> deviations;
    for (const auto i : fold.training)
    {
        const auto before = TransformRawFeatures(*research.rows[i], robust.transformation)[0];
        const auto after = TransformRawFeatures(*research.perturbations[i], robust.transformation)[0];
        deviations.push_back(std::abs(after - before));
    }
    std::ranges::sort(deviations);
    const auto middle = deviations.size() / 2;
    EXPECT_DOUBLE_EQ(static_cast<double>(floor), 1.4826 * std::midpoint(deviations[middle - 1], deviations[middle]));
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

TEST(FeatureTransformationTest, ExactPoliciesAndTrainingMedianOfNonzeroMagnitudes)
{
    const FeatureVector a{1, 2, .2, .5, 0, 1, -4, -10, 4, -2};
    const FeatureVector b{2, 3, .3, .7, 2, 2, -2, 0, 6, 4};
    const FeatureVector c{3, 4, .4, .6, 8, 3, 10, 2, 8, -6};
    const auto rows = std::array{a, b, c};
    using enum NonlinearFunction;
    constexpr std::array<std::array<NonlinearFunction, 6>, 4> expected{{
        {Identity, Identity, Identity, Identity, Identity, Identity}, {Log1p, Log, Asinh, Asinh, Log1p, Asinh},
        {Asinh, Asinh, Asinh, Asinh, Asinh, Asinh}, {Asinh, Identity, Identity, Asinh, Identity, Identity}}};
    const std::array<double, 6> expected_scales{5, 2, 4, 6, 6, 4};
    for (std::size_t i = 0; i < expected.size(); ++i)
    {
        const auto fitted = FitFeatureTransformation(rows, FeatureRepresentation::F6, kTransformationPolicies[i]);
        const auto value = TransformRawFeatures(a, fitted);
        for (std::size_t j = 0; j < 4; ++j) EXPECT_EQ(value[j], a[j]);
        for (std::size_t j = 0; j < expected[i].size(); ++j)
        {
            const auto & column = fitted.columns[j + 4];
            EXPECT_EQ(column.function, expected[i][j]);
            if (column.function == Identity)
            {
                EXPECT_FALSE(column.scale);
                EXPECT_EQ(value[j + 4], a[j + 4]);
                continue;
            }
            ASSERT_EQ(column.scale, expected_scales[j]);
            const auto ratio = a[j + 4] / *column.scale;
            const auto reference = column.function == Log1p ? std::log1p(ratio) :
                column.function == Log ? std::log(ratio) : std::asinh(ratio);
            EXPECT_NEAR(value[j + 4], reference, 1e-15);
        }
        for (const auto rep : {FeatureRepresentation::F1, FeatureRepresentation::F2})
            EXPECT_EQ(TransformRawFeatures(a, FitFeatureTransformation(rows, rep, kTransformationPolicies[i])), a);
    }
}

TEST(FeatureTransformationTest, ExtremeFiniteValuesAndInvalidDomains)
{
    using enum NonlinearFunction;
    const auto tiny = std::numeric_limits<double>::denorm_min();
    const auto maximum = std::numeric_limits<double>::max();
    const NonlinearColumn asinh{Asinh, tiny}, log1p{Log1p, tiny}, log{Log, tiny};
    const auto log_ratio = std::log(maximum) - std::log(tiny);
    EXPECT_NEAR(*TransformNonlinearValue(maximum, log1p), log_ratio, 4e-13);
    EXPECT_NEAR(*TransformNonlinearValue(maximum, log), log_ratio, 4e-13);
    EXPECT_NEAR(*TransformNonlinearValue(-maximum, asinh), -log_ratio - std::numbers::ln2, 4e-13);
    EXPECT_NEAR(*TransformNonlinearValue(tiny, {Log, maximum}), -log_ratio, 4e-13);
    EXPECT_EQ(TransformNonlinearValue(tiny, {Asinh, 1.}), tiny);
    EXPECT_EQ(TransformNonlinearValue(-tiny, {Asinh, 1.}), -tiny);
    EXPECT_TRUE(std::signbit(*TransformNonlinearValue(-0., asinh)));
    EXPECT_TRUE(std::signbit(*TransformNonlinearValue(-0., log1p)));
    EXPECT_THROW(TransformNonlinearValue(tiny, {Asinh, maximum}), FeatureTransformationError);
    EXPECT_THROW(TransformNonlinearValue(tiny, {Log1p, maximum}), FeatureTransformationError);
    EXPECT_THROW(TransformNonlinearValue(0., log), FeatureTransformationError);
    EXPECT_THROW(TransformNonlinearValue(-1., log), FeatureTransformationError);
    EXPECT_THROW(TransformNonlinearValue(-1., log1p), FeatureTransformationError);
    EXPECT_THROW(TransformNonlinearValue(std::numeric_limits<double>::quiet_NaN(), asinh), FeatureTransformationError);
    EXPECT_THROW(TransformNonlinearValue(1., {Asinh, std::nullopt}), FeatureTransformationError);
    EXPECT_GT(*TransformNonlinearValue(std::nextafter(1., 2.), {Log, 1.}), 0.);
    for (const auto scale : {.537, .999, 1., 1.106, 1.41, 2.})
        for (const auto function : {Asinh, Log1p, Log})
            for (const auto anchor_ratio : {.5, 2., 0x1p512})
            {
                const NonlinearColumn column{function, scale};
                const auto anchor = scale * anchor_ratio;
                EXPECT_LE(TransformNonlinearValue(std::nextafter(anchor, 0.), column), TransformNonlinearValue(anchor, column));
                EXPECT_LE(TransformNonlinearValue(anchor, column), TransformNonlinearValue(std::nextafter(anchor, maximum), column));
            }
    for (const auto column : {asinh, log1p, log})
    {
        auto previous = TransformNonlinearValue(tiny, column);
        for (const auto value : {2 * tiny, 1e-200, 1., 1e200, maximum})
        {
            const auto transformed = TransformNonlinearValue(value, column);
            ASSERT_TRUE(transformed);
            EXPECT_TRUE(std::isfinite(*transformed));
            EXPECT_GE(*transformed, *previous);
            previous = transformed;
        }
        EXPECT_EQ(TransformNonlinearValue(maximum, column),
            TransformNonlinearValue(std::nextafter(maximum, 0.), column));
    }
}

TEST(FeatureTransformationTest, ZeroAndNonzeroConstantsAreTrainingLocal)
{
    const FeatureVector a{1, 0, 0, 0, 0, 2, -4, 0};
    const FeatureVector b{2, 0, 0, 0, 0, 2, -4, 0};
    const auto transformation = FitFeatureTransformation(std::array{a, b}, FeatureRepresentation::F6, TransformationPolicy::T2);
    EXPECT_TRUE(transformation.columns[4].all_zero);
    EXPECT_TRUE(transformation.columns[4].training_constant);
    EXPECT_FALSE(transformation.columns[4].scale);
    EXPECT_FALSE(TransformNonlinearValue(30, transformation.columns[4]));
    EXPECT_TRUE(transformation.columns[6].training_constant);
    EXPECT_EQ(transformation.columns[6].scale, 4.);
    const auto scaler = FitFeatureScaler(std::array{TransformRawFeatures(a, transformation),
        TransformRawFeatures(b, transformation)});
    EXPECT_EQ(scaler.dimensions, 1u);
    EXPECT_FALSE(scaler.columns[4].active);
    EXPECT_FALSE(scaler.columns[6].active);
}

TEST(GroupedValidationTest, NonlinearFoldsPreventLeakageAndRetainFailedQueryCoverage)
{
    auto data = Fixture();
    for (std::size_t i = 0; i < data.samples.size(); ++i)
        for (std::size_t j = 1; j < kLocalFittingFeatureCount; ++j)
            data.samples[i].local_features.features[j] = static_cast<double>((i + 1) * (j + 1));
    const std::vector<Element> targets(classes.begin(), classes.end());
    const auto evaluate = [&](int jobs) { return EvaluateClassification(data, targets, jobs, true,
        FeatureRepresentation::F6, nullptr, TransformationPolicy::T1); };
    const auto before = evaluate(1);
    ASSERT_EQ(before.preprocessing.size(), 16u);
    ASSERT_EQ(before.results[1].metrics.predicted, 2u);
    for (const int jobs : {2, 4})
    {
        const auto run = evaluate(jobs);
        ASSERT_EQ(run.results.size(), before.results.size());
        for (std::size_t r = 0; r < run.results.size(); ++r)
        {
            EXPECT_EQ(run.results[r].k, before.results[r].k);
            EXPECT_EQ(run.results[r].alpha, before.results[r].alpha);
            EXPECT_EQ(run.results[r].lambda, before.results[r].lambda);
            for (std::size_t i = 0; i < run.results[r].predictions.size(); ++i)
            {
                EXPECT_EQ(run.results[r].predictions[i].probabilities, before.results[r].predictions[i].probabilities);
                EXPECT_EQ(run.results[r].predictions[i].log_probabilities, before.results[r].predictions[i].log_probabilities);
            }
        }
    }
    data.samples[before.folds[0].outer.test.front()].local_features.features[5] = 0;
    data.samples[before.folds[0].outer.test.back()].element = Element::CARBON;
    const auto changed = evaluate(1);
    EXPECT_EQ(changed.results[1].k, before.results[1].k);
    EXPECT_EQ(changed.results[1].metrics.eligible, 2u);
    EXPECT_EQ(changed.results[1].metrics.failed, 1u);
    EXPECT_EQ(changed.results[1].predictions[0].failure, "nonlinear-log-requires-positive-width");
    for (std::size_t i = 0; i < 4; ++i)
        EXPECT_EQ(changed.preprocessing[i].transformation.columns[5].scale, before.preprocessing[i].transformation.columns[5].scale);
    const auto & inner = before.folds[0].inner[0];
    const auto inner_before = PrepareFoldTraining(data, inner.training, targets, FeatureRepresentation::F6, TransformationPolicy::T1);
    data.samples[inner.test.front()].local_features.features[4] = 1e20;
    const auto inner_after = PrepareFoldTraining(data, inner.training, targets, FeatureRepresentation::F6, TransformationPolicy::T1);
    EXPECT_EQ(inner_before.features, inner_after.features);
    EXPECT_EQ(inner_before.transformation.columns[4].scale, inner_after.transformation.columns[4].scale);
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

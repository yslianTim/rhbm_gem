#include "core/classifier/ClassificationEvaluation.hpp"
#include "core/classifier/RegularizedDiscriminantClassifier.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <numeric>

namespace rhbm_gem::core::classifier {
namespace {

constexpr std::array<std::size_t, 8> labels{0, 0, 0, 0, 1, 1, 1, 1};
const std::array<FeatureVector, 8> rectangles{{
    {-1, -2}, {1, -2}, {-1, 2}, {1, 2},
    {0, 3}, {6, 3}, {0, 5}, {6, 5}
}};

double AnalyticProbability(const FeatureVector & query, double alpha, double lambda)
{
    constexpr double pooled_x = 20. / 3, pooled_y = 10. / 3;
    constexpr std::array<double, 2> class_x{4. / 3, 12}, class_y{16. / 3, 4. / 3};
    constexpr std::array<double, 2> mean_x{0, 3}, mean_y{0, 4};
    std::array<double, 2> scores;
    for (std::size_t i = 0; i < 2; ++i)
    {
        const auto x = (1 - alpha) * pooled_x + alpha * class_x[i];
        const auto y = (1 - alpha) * pooled_y + alpha * class_y[i];
        const auto average = (x + y) / 2;
        const auto vx = (1 - lambda) * x + lambda * average;
        const auto vy = (1 - lambda) * y + lambda * average;
        const auto dx = query[0] - mean_x[i];
        const auto dy = query[1] - mean_y[i];
        scores[i] = -.5 * (std::log(vx * vy) + dx * dx / vx + dy * dy / vy);
    }
    return 1 / (1 + std::exp(scores[1] - scores[0]));
}

} // namespace

TEST(DiscriminantClassifierTest, CenteredStatisticsAndPooledDegreesOfFreedomMatchAnalyticValues)
{
    const auto stats = ComputeDiscriminantStatistics(rectangles, labels, 2, 2);
    ASSERT_TRUE(stats.failure.empty()) << stats.failure;
    EXPECT_EQ(stats.count, 8u);
    EXPECT_EQ(stats.classes[0].count, 4u);
    EXPECT_NEAR(stats.classes[0].mean[0], 0, 1e-15);
    EXPECT_NEAR(stats.classes[0].mean[1], 0, 1e-15);
    EXPECT_NEAR(stats.classes[1].mean[0], 3, 1e-15);
    EXPECT_NEAR(stats.classes[1].mean[1], 4, 1e-15);
    EXPECT_NEAR(stats.classes[0].scatter(0, 0), 4, 1e-14);
    EXPECT_NEAR(stats.classes[0].scatter(1, 1), 16, 1e-14);
    EXPECT_NEAR(stats.classes[1].scatter(0, 0), 36, 1e-14);
    EXPECT_NEAR(stats.classes[1].scatter(1, 1), 4, 1e-14);
    EXPECT_NEAR(stats.pooled_covariance(0, 0), 20. / 3, 1e-14);
    EXPECT_NEAR(stats.pooled_covariance(1, 1), 10. / 3, 1e-14);
    EXPECT_NEAR(stats.pooled_covariance(1, 0), 0, 1e-14);
    EXPECT_EQ(stats.pooled_covariance(1, 0), stats.pooled_covariance(0, 1));
}

TEST(DiscriminantClassifierTest, EndpointsAndIntermediateShrinkageAgreeWithIndependentReference)
{
    const auto stats = ComputeDiscriminantStatistics(rectangles, labels, 2, 2);
    const FeatureVector query{1, 2};
    for (const auto & [alpha, lambda] : {std::pair{0., 0.}, {1., 0.}, {0., .1}, {1., .25}, {.5, .25}, {.75, 1.}})
    {
        const auto model = RegularizedDiscriminantClassifier::Fit(stats, alpha, lambda);
        ASSERT_TRUE(model.Failure().empty()) << model.Failure();
        const auto prediction = model.Predict(query, PriorPolicy::Uniform);
        ASSERT_TRUE(prediction.predicted_class);
        ASSERT_EQ(prediction.probabilities.size(), 2u);
        EXPECT_NEAR(prediction.probabilities[0], AnalyticProbability(query, alpha, lambda), 1e-14);
        EXPECT_NEAR(std::accumulate(prediction.probabilities.begin(), prediction.probabilities.end(), 0.), 1, 1e-15);
        EXPECT_EQ(model.Diagnostics().size(), alpha == 0 ? 1u : 2u);
    }
    const auto lda = RegularizedDiscriminantClassifier::Fit(stats, 0, 0);
    EXPECT_NEAR(lda.Diagnostics().front().log_determinant, std::log(200. / 9), 1e-14);
}

TEST(DiscriminantClassifierTest, PriorsComeFromTrainingAndSoftmaxRetainsUnderflowedLogProbability)
{
    const std::array<FeatureVector, 5> points{{{-1}, {1}, {2}, {4}, {6}}};
    const std::array<std::size_t, 5> elements{0, 0, 1, 1, 1};
    const auto stats = ComputeDiscriminantStatistics(points, elements, 1, 2);
    const auto lda = RegularizedDiscriminantClassifier::Fit(stats, 0, 0);
    ASSERT_TRUE(lda.Failure().empty());
    const auto priors = lda.PredictPriors(FeatureVector{1});
    EXPECT_NEAR(priors[0].probabilities[0], 1 / (1 + std::exp(-1.2)), 1e-14);
    EXPECT_NEAR(priors[1].probabilities[0], 1 / (1 + 1.5 * std::exp(-1.2)), 1e-14);

    const auto qda = RegularizedDiscriminantClassifier::Fit(stats, 1, 0);
    const auto distant = qda.Predict(FeatureVector{1000}, PriorPolicy::Uniform);
    ASSERT_TRUE(distant.predicted_class);
    EXPECT_EQ(distant.probabilities[0], 0);
    EXPECT_TRUE(std::isfinite(distant.log_probabilities[0]));
    const auto metrics = ComputeClassificationMetrics(std::array{MetricObservation{0, true, true, &distant}}, 2);
    EXPECT_FALSE(metrics.infinite_log_loss);
    EXPECT_EQ(metrics.zero_true_probability, 1u);
    ASSERT_TRUE(metrics.log_loss);
    EXPECT_EQ(*metrics.log_loss, -distant.log_probabilities[0]);

    const std::array<FeatureVector, 4> narrow{{{-1e-100}, {1e-100}, {3e-100}, {5e-100}}};
    const auto tiny = RegularizedDiscriminantClassifier::Fit(
        ComputeDiscriminantStatistics(narrow, std::array<std::size_t, 4>{0, 0, 1, 1}, 1, 2), 1, .1);
    ASSERT_TRUE(tiny.Failure().empty());
    const auto invalid = tiny.Predict(FeatureVector{std::numeric_limits<double>::max()}, PriorPolicy::Uniform);
    EXPECT_FALSE(invalid.predicted_class);
    EXPECT_FALSE(invalid.failure.empty());
}

TEST(DiscriminantClassifierTest, RegularizationRepairsCorrelatedAxesAndReportsZeroTrace)
{
    auto correlated = rectangles;
    for (auto & row : correlated) row[1] = row[0];
    auto stats = ComputeDiscriminantStatistics(correlated, labels, 2, 2);
    for (const auto alpha : {0., .5, 1.})
    {
        EXPECT_FALSE(RegularizedDiscriminantClassifier::Fit(stats, alpha, 0).Failure().empty());
        const auto regularized = RegularizedDiscriminantClassifier::Fit(stats, alpha, .05);
        EXPECT_TRUE(regularized.Failure().empty()) << regularized.Failure();
        ASSERT_FALSE(regularized.Diagnostics().empty());
        EXPECT_GT(regularized.Diagnostics().front().reciprocal_condition, 0);
    }
    for (std::size_t i = 0; i < correlated.size(); ++i)
        correlated[i][0] = correlated[i][1] = static_cast<double>(labels[i]);
    stats = ComputeDiscriminantStatistics(correlated, labels, 2, 2);
    EXPECT_NE(RegularizedDiscriminantClassifier::Fit(stats, .5, 1).Failure().find("covariance-trace"), std::string::npos);
}

TEST(DiscriminantClassifierTest, SingletonClassAllowsPooledFitAndInvalidOptionsFail)
{
    const std::array<FeatureVector, 3> features{{{-1}, {1}, {4}}};
    const auto stats = ComputeDiscriminantStatistics(features, std::array<std::size_t, 3>{0, 0, 1}, 1, 2);
    EXPECT_TRUE(RegularizedDiscriminantClassifier::Fit(stats, 0, .1).Failure().empty());
    EXPECT_NE(RegularizedDiscriminantClassifier::Fit(stats, 1, .1).Failure().find("class-degrees-of-freedom"), std::string::npos);
    EXPECT_EQ(ComputeDiscriminantStatistics(features, std::array<std::size_t, 3>{0, 0, 0}, 1, 2).failure,
        "missing-training-class");
    EXPECT_EQ(ComputeDiscriminantStatistics(std::span(features).first(2), std::array<std::size_t, 2>{0, 1}, 1, 2).failure,
        "insufficient-pooled-degrees-of-freedom");
    EXPECT_THROW(RegularizedDiscriminantClassifier::Fit(stats, -.1, .1), std::invalid_argument);
    EXPECT_THROW(RegularizedDiscriminantClassifier::Fit(stats, .1, 1.01), std::invalid_argument);
}

TEST(DiscriminantClassifierTest, AllMethodsUseSameOuterPopulationAndOnlyTrainingCanSelectParameters)
{
    ClassificationDataset data;
    for (std::size_t group = 0; group < 4; ++group)
    {
        data.sources.emplace_back().validation_group = std::to_string(group);
        for (std::size_t i = 0; i < rectangles.size(); ++i)
        {
            auto & row = data.samples.emplace_back();
            row.source_index = group;
            row.element = labels[i] == 0 ? Element::CARBON : Element::OXYGEN;
            row.local_features.features = rectangles[i];
            row.local_features.features[0] += .15 * static_cast<double>(group);
            row.joint_run_id = "known-run";
            row.quality.role = FittingRole::OutputTarget;
            row.quality.joint_qualification = row.quality.local_convergence =
                row.quality.parameter_validity = row.quality.reconstruction = JointCheckStatus::Passed;
        }
    }
    const std::vector classes{Element::CARBON, Element::OXYGEN};
    const auto initial = EvaluateClassification(data, classes, 1);
    ASSERT_EQ(initial.groups.size(), 4u);
    ASSERT_EQ(initial.results.size(), 32u);
    EXPECT_EQ(initial.candidates.size(), 4u * 3u * (7u + 2u * 30u));
    for (const auto & result : initial.results)
    {
        EXPECT_EQ(result.metrics.eligible, 8u);
        EXPECT_EQ(result.metrics.predicted, 8u);
        if (result.alpha) EXPECT_EQ(result.tuning_status, "selected-by-inner-groups");
    }
    for (const int jobs : {2, 4})
    {
        const auto run = EvaluateClassification(data, classes, jobs);
        for (std::size_t r = 0; r < run.results.size(); ++r)
        {
            EXPECT_EQ(run.results[r].alpha, initial.results[r].alpha);
            EXPECT_EQ(run.results[r].lambda, initial.results[r].lambda);
            for (std::size_t p = 0; p < run.results[r].predictions.size(); ++p)
            {
                EXPECT_EQ(run.results[r].predictions[p].probabilities, initial.results[r].predictions[p].probabilities);
                EXPECT_EQ(run.results[r].predictions[p].log_probabilities, initial.results[r].predictions[p].log_probabilities);
            }
        }
    }
    for (const auto row : initial.folds[0].outer.test)
        data.samples[row].element = data.samples[row].element == Element::CARBON ? Element::OXYGEN : Element::CARBON;
    const auto mutated = EvaluateClassification(data, classes, 1);
    for (std::size_t r = 0; r < initial.results.size() && initial.results[r].group == 0; ++r)
    {
        EXPECT_EQ(mutated.results[r].alpha, initial.results[r].alpha);
        EXPECT_EQ(mutated.results[r].lambda, initial.results[r].lambda);
        for (std::size_t p = 0; p < initial.results[r].predictions.size(); ++p)
            EXPECT_EQ(mutated.results[r].predictions[p].probabilities, initial.results[r].predictions[p].probabilities);
    }
    for (std::size_t c = 0; c < initial.candidates.size() && initial.candidates[c].outer == 0; ++c)
        EXPECT_EQ(mutated.candidates[c].balanced_accuracy, initial.candidates[c].balanced_accuracy);
}

} // namespace rhbm_gem::core::classifier

#include "../../../resources/tools/developer/BalancedSignalStudy.hpp"

#include <gtest/gtest.h>

namespace rhbm_gem::core::classifier::study {

TEST(BalancedSignalStudy, PriorAndGroupVoting)
{
    const std::array features{FeatureVector{1}, FeatureVector{2}, FeatureVector{3}, FeatureVector{4}};
    const std::array<std::size_t, 4> labels{0,0,1,2}, indices{0,1,2,3};
    const auto model = KnnClassifier::Fit(features, labels, indices, 1, 3);
    const auto neighbors = model.Nearest(FeatureVector{1}, 4);
    const VoteMeasure measure{{.9,.05,.05},{1.,1.,1.,1.},{}};
    const auto raw = model.Vote(neighbors, 3);
    const auto unchanged = AdjustedDecision(BalanceVotes(model, neighbors, 3, measure, false, 0.));
    EXPECT_EQ(unchanged.predicted_class, raw.predicted_class);
    EXPECT_EQ(unchanged.probabilities, raw.probabilities);
    EXPECT_EQ(unchanged.tie, raw.tie);
    const auto adjusted = BalanceVotes(model, neighbors, 3, measure, false, 1.);
    EXPECT_EQ(AdjustedDecision(adjusted).predicted_class, 1);
    ASSERT_EQ(adjusted.scores.size(), 3);
    EXPECT_EQ(adjusted.scores[2], 0.);
    EXPECT_EQ(adjusted.scores, BalanceVotes(model, neighbors, 3, measure, true, 1.).scores);
    EXPECT_TRUE(AdjustedDecision(BalanceVotes(model, neighbors, 4, measure, false, 1.)).tie);
    EXPECT_THROW(BalanceVotes(model, neighbors, 3, measure, false, -.5), std::invalid_argument);
    const VoteMeasure missing{{.9,.1,0.},{1.,1.,1.,1.},{}};
    EXPECT_FALSE(AdjustedDecision(BalanceVotes(model, neighbors, 3, missing, false, 1.)).predicted_class);
    const VoteMeasure extreme{{.5,.25,.25},{1e-300,1e-300,1.,1e-300},{}};
    EXPECT_EQ(AdjustedDecision(BalanceVotes(model, neighbors, 3, extreme, true, 0.)).predicted_class, 1);
}

TEST(BalancedSignalStudy, StratifiedSampleAndWeightedPriors)
{
    ClassificationDataset data;
    data.sources.resize(2);
    data.sources[0].validation_group = "A";
    data.sources[1].validation_group = "B";
    data.samples.resize(7);
    for (std::size_t row = 0; row < data.samples.size(); ++row) data.samples[row].source_index = row >= 4;
    FoldTraining fit;
    fit.sample_indices = {0,1,2,3,4,5,6};
    fit.labels = {0,0,0,1,0,1,1};
    fit.class_counts = {4,3};
    const auto weighted = FitVoteMeasure(data, fit, true);
    EXPECT_DOUBLE_EQ(weighted.class_prior[0], .375 + 1. / 6.);
    EXPECT_DOUBLE_EQ(weighted.class_prior[1], .125 + 1. / 3.);
    EXPECT_DOUBLE_EQ(4 * weighted.row_weight[0], 3 * weighted.row_weight[4]);
    const auto selected = EqualGroupSample(data, fit, 20261201);
    EXPECT_EQ(selected, EqualGroupSample(data, fit, 20261201));
    EXPECT_EQ(selected.size(), 6);
    EXPECT_EQ(std::ranges::count_if(selected, [](auto row) { return row < 4; }), 3);
    EXPECT_TRUE(std::ranges::find(selected, 3) != selected.end());
}

} // namespace rhbm_gem::core::classifier::study

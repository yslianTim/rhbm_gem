#include "../../../resources/tools/developer/ConditionalKnnStudy.hpp"
#include "../../../resources/tools/developer/MissingnessStudy.hpp"

#include <gtest/gtest.h>

namespace rhbm_gem::core::classifier {
namespace {
using namespace study;
constexpr std::array<std::size_t,4> kLabels{0,1,0,1}, kIds{0,1,2,3};
constexpr std::array<FeatureVector,4> kPoints{{{0.,4.},{.1,0.},{-.1,1.},{3.,0.}}};

TEST(ConditionalKnnStudyTest, CandidateBoundaryUsesCanonicalGeometryAndRejectsInvalidCounts)
{
    const auto geometry = KnnClassifier::Fit(kPoints,kLabels,kIds,1,2);
    const auto candidates = geometry.Nearest({},3);
    ASSERT_EQ(candidates.rows.size(),3u);
    EXPECT_EQ(candidates.rows[1].sample_index,1u);
    EXPECT_EQ(candidates.rows[2].sample_index,2u);
    const auto b0 = Rerank(candidates,2,2,nullptr,{}, {},{},{});
    ASSERT_EQ(b0.rows.size(),2u);
    EXPECT_EQ(b0.rows,(std::vector{candidates.rows[0],candidates.rows[1]}));
    EXPECT_EQ(geometry.Vote(b0,2).probabilities,geometry.Predict({},2).probabilities);
    EXPECT_EQ(Rerank(candidates,2,3,nullptr,{}, {},{},{}).failure,"candidate-count-out-of-range");
    EXPECT_EQ(Rerank(candidates,4,1,nullptr,{}, {},{},{}).failure,"candidate-count-out-of-range");
}

TEST(ConditionalKnnStudyTest, SignalRerankingMatchesRestrictedReferenceAndCanChangeCorrectness)
{
    const auto geometry = KnnClassifier::Fit(kPoints,kLabels,kIds,1,2);
    const auto candidates = geometry.Nearest({},3);
    const auto metric = PackedBlockMetric{{0,1},{1.,.5},2};
    const FoldQuery query{9,FeatureVector{},{}};
    const auto ranked = Rerank(candidates,3,3,&query,kPoints,kIds,metric,{0.,.25});
    ASSERT_EQ(ranked.rows.size(),3u);
    EXPECT_EQ(ranked.rows[0].sample_index,1u);
    EXPECT_EQ(ranked.rows[1].sample_index,2u);
    EXPECT_EQ(ranked.rows[2].sample_index,0u);
    EXPECT_DOUBLE_EQ(ranked.rows[0].squared_distance,.01);
    EXPECT_DOUBLE_EQ(ranked.rows[1].squared_distance,.26);
    EXPECT_DOUBLE_EQ(ranked.rows[2].squared_distance,4.);
    const auto before = geometry.Vote(candidates,1).predicted_class;
    const auto after = geometry.Vote(ranked,1).predicted_class;
    EXPECT_EQ(before,0u);
    EXPECT_EQ(after,1u);
    CorrectionCounts counts;
    counts.Add(1,before,after);
    counts.Add(0,before,after);
    counts.Add(0,before,before);
    counts.Add(1,before,before);
    counts.Add(0,before,std::nullopt);
    EXPECT_EQ(counts.target,5u);
    EXPECT_EQ(counts.corrected,1u);
    EXPECT_EQ(counts.introduced,2u);
    EXPECT_EQ(counts.both_correct,1u);
    EXPECT_EQ(counts.both_incorrect,1u);
    EXPECT_EQ(counts.failures,1u);
}

TEST(ConditionalKnnStudyTest, ThreadCountsPreserveIdentitiesAndMargins)
{
    BlockFold state;
    state.training.features.assign(kPoints.begin(),kPoints.end());
    state.training.sample_indices.assign(kIds.begin(),kIds.end());
    state.training.scaler.representation = FeatureRepresentation::F6;
    state.training.scaler.columns[0].active = state.training.scaler.columns[4].active = true;
    state.training.scaler.dimensions = 2;
    const auto model = KnnClassifier::Fit(kPoints,kLabels,kIds,1,2);
    std::vector<KnnNeighbors> geometry;
    for (std::size_t i = 0; i < 37; ++i)
    {
        const FeatureVector query{static_cast<double>(i)/100., static_cast<double>(i%5)};
        geometry.push_back(model.Nearest(query,3));
        state.queries.push_back({i,query,{}});
    }
    const auto rows = TrainingRowIndex(state.training,kPoints.size());
    const auto expected = RankConditional(state,geometry,rows,3,3,{0.,.25},1);
    for (const int threads : {1,2,4})
    {
        const auto actual = RankConditional(state,geometry,rows,3,3,{0.,.25},threads);
        for (std::size_t i = 0; i < actual.size(); ++i)
        {
            EXPECT_EQ(actual[i].rows,expected[i].rows);
            EXPECT_EQ(model.Vote(actual[i],3).probabilities,model.Vote(expected[i],3).probabilities);
            EXPECT_EQ(model.Vote(actual[i],1).predicted_class,model.Vote(expected[i],1).predicted_class);
        }
    }
}

TEST(ConditionalKnnStudyTest, EligibleDirectSearchEqualsCanonicalFilteredFullRanking)
{
    FoldTraining full;
    full.features.assign(kPoints.begin(), kPoints.end());
    full.sample_indices.assign(kIds.begin(), kIds.end());
    full.class_counts = {2,2};
    full.labels.assign(kLabels.begin(), kLabels.end());
    full.scaler.representation = FeatureRepresentation::F1;
    full.scaler.columns[0].active = true;
    full.scaler.dimensions = 1;
    FoldTraining signal;
    signal.labels = {0,1};
    signal.class_counts = {1,1};
    signal.sample_indices = {2,3};
    const auto metric = PackedMetric(full.scaler,{});
    const auto restricted = RestrictGeometry(full,signal,TrainingRowIndex(full,kIds.size()));
    const auto model = FitBlockKnn(full,metric);
    const auto eligible = FitBlockKnn(restricted,metric);
    ASSERT_TRUE(model && eligible);
    const std::vector<FoldQuery> queries{{0,FeatureVector{},{}},{1,FeatureVector{.2},{}}};
    for (const int jobs : {1,2,4})
    {
        const auto actual = SearchBlockKnn(*eligible,metric,queries,2,jobs);
        for (std::size_t i = 0; i < queries.size(); ++i)
        {
            const auto all = model->Nearest(*queries[i].features,4).rows;
            auto expected = all;
            std::erase_if(expected, [&](const auto & n) {
                return std::ranges::find(signal.sample_indices,n.sample_index) == signal.sample_indices.end();
            });
            EXPECT_EQ(actual[i].rows,expected);
            ASSERT_FALSE(expected.empty());
            EXPECT_EQ(OriginalGeometryRank(full,metric,*queries[i].features,expected.back()),
                1u + static_cast<std::size_t>(std::ranges::find(all,expected.back()) - all.begin()));
        }
    }
    EXPECT_EQ(restricted.class_counts,signal.class_counts);
    EXPECT_EQ(restricted.sample_indices,signal.sample_indices);
}

TEST(ConditionalKnnStudyTest, ToleranceRequiresFullCandidateCountAndClassSupport)
{
    constexpr std::array classes{Element::CARBON,Element::NITROGEN,Element::OXYGEN};
    ClassificationDataset data;
    data.population = ClassificationDataset::Population::ReferenceFeatures;
    data.sources.emplace_back().validation_group = "fixture-parent";
    ClassificationDataset::ResearchFeatures geometry;
    geometry.names = {"sum","closest"};
    std::vector<std::size_t> training(90);
    for (std::size_t i = 0; i <= training.size(); ++i)
    {
        auto & sample = data.samples.emplace_back();
        sample.element = classes[i % classes.size()];
        sample.local_features.serial_id = static_cast<int>(i + 1);
        geometry.rows.push_back(FeatureVector{1. + .02*static_cast<double>(i),1. + .001*static_cast<double>(i*i)});
        if (i < training.size()) training[i] = i;
    }
    const std::array targets{training.size()};
    for (const auto eligible : {0u,14u,15u,50u,51u,90u})
    {
        GeometrySignalCohort cohort(data,geometry,{},{});
        auto & features = cohort.without_peeling.research.emplace();
        features.names = {"sum","closest","peeling-1","peeling-2","signal"};
        for (std::size_t i = 0; i <= training.size(); ++i)
        {
            auto & row = features.rows.emplace_back();
            if (i < eligible || i == targets.front())
            {
                row = geometry.rows[i];
                (*row)[4] = static_cast<double>(i % 3);
            }
        }
        const auto fold = PrepareGeometrySignalFold(cohort,cohort,training,targets,classes,1,0b0101);
        const auto result = PredictTolerant(cohort,cohort,fold,targets,classes,1);
        for (const auto * prediction : {&result.m1[0],&result.m2[0]})
        {
            if (eligible >= 51)
                EXPECT_TRUE(prediction->predicted_class);
            else
                EXPECT_EQ(prediction->failure,"insufficient-eligible-geometry-candidates");
        }
        if (eligible == 90)
        {
            // Remove Oxygen without changing the requested class set or the raw query population.
            for (std::size_t i = 2; i < training.size(); i += 3) features.rows[i].reset();
            const auto masked = PrepareGeometrySignalFold(cohort,cohort,training,targets,classes,1,0b0101);
            const auto missing = PredictTolerant(cohort,cohort,masked,targets,classes,1);
            EXPECT_EQ(masked.blocks[2].training.class_counts,(std::vector<std::size_t>{30,30,0}));
            EXPECT_EQ(missing.m1[0].failure,"missing-training-class");
            EXPECT_EQ(missing.m2[0].failure,"missing-training-class");
        }
    }
}
} // namespace
} // namespace rhbm_gem::core::classifier

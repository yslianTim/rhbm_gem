#include "../../../resources/tools/developer/FrozenSignalStudy.hpp"

#include <gtest/gtest.h>

namespace rhbm_gem::core::classifier::study {
namespace {

ClassificationDataset IndependentFixture(std::string family, std::string map, std::string digest)
{
    ClassificationDataset data;
    auto & source = data.sources.emplace_back();
    source.validation_group = std::move(family);
    source.map_family = std::move(map);
    source.metadata.emplace();
    source.metadata->model_sha256 = digest + "-model";
    source.metadata->map_sha256 = digest + "-map";
    return data;
}

TEST(FrozenSignalStudy, FamilyAndEitherInputFingerprintRejectOverlap)
{
    const auto development = IndependentFixture("family-one","map-one","one");
    const auto holdout = IndependentFixture("family-two","map-two","two");
    EXPECT_NO_THROW(RequireIndependentCohorts(development,holdout));
    EXPECT_THROW(RequireIndependentCohorts(development,
        IndependentFixture("family-one","map-two","two")),std::invalid_argument);
    EXPECT_THROW(RequireIndependentCohorts(development,
        IndependentFixture("family-two","map-one","two")),std::invalid_argument);
    auto same_model = holdout;
    same_model.sources[0].metadata->model_sha256 = development.sources[0].metadata->model_sha256;
    EXPECT_THROW(RequireIndependentCohorts(development,same_model),std::invalid_argument);
    auto same_map = holdout;
    same_map.sources[0].metadata->map_sha256 = development.sources[0].metadata->map_sha256;
    EXPECT_THROW(RequireIndependentCohorts(development,same_map),std::invalid_argument);
}

TEST(FrozenSignalStudy, PredictionsAreIndependentOfHoldoutLabels)
{
    auto train = IndependentFixture("family-one","map-one","one");
    auto test = IndependentFixture("family-two","map-two","two");
    train.population = test.population = ClassificationDataset::Population::ReferenceFeatures;
    constexpr std::array classes{Element::CARBON,Element::NITROGEN};
    for (std::size_t i = 0; i < 6; ++i)
    {
        auto & row = train.samples.emplace_back();
        row.element = i < 3 ? Element::CARBON : Element::NITROGEN;
        row.local_features.features[0] = static_cast<double>(i);
    }
    auto & row = test.samples.emplace_back();
    row.element = Element::CARBON;
    row.local_features.features[0] = 4.1;
    const FrozenSignalPolicy fixed{FeatureRepresentation::F1,TransformationPolicy::T0,{}, {},1,0};
    const auto first = ApplyFrozenSignalPolicy(train,test,{},{},classes,fixed,1);
    test.samples[0].element = Element::NITROGEN;
    const auto second = ApplyFrozenSignalPolicy(train,test,{},{},classes,fixed,1);
    ASSERT_EQ(first.size(),1u);
    EXPECT_EQ(first.front().predicted_class,1u);
    EXPECT_EQ(first.front().predicted_class,second.front().predicted_class);
    EXPECT_EQ(first.front().probabilities,second.front().probabilities);
}

} // namespace
} // namespace rhbm_gem::core::classifier::study

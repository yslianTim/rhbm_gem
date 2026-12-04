#include "core/classifier/FittedClassificationModel.hpp"
#include "core/classifier/ElementClassifier.hpp"
#include "support/CommandTestHelpers.hpp"

#include <gtest/gtest.h>

#include <bit>
#include <cstdint>
#include <fstream>

namespace rhbm_gem::core::classifier {
namespace {

TEST(FittedClassificationModel, LoadsFrozenReferenceStatesAndExactBinary64Values)
{
    const auto model = FittedClassificationModel::LoadBundled();
    EXPECT_EQ(model.Version(), kClassificationModelVersion);
    EXPECT_EQ(model.ArtifactSha256(), kClassificationArtifactSha256);
    ASSERT_EQ(model.Identities().size(), 12426u);
    EXPECT_EQ(model.Identities().front().accession, "6Z6U");
    EXPECT_EQ(model.Identities().front().serial, 1);
    EXPECT_EQ(model.Identities().front().label, 1u);
    EXPECT_EQ(model.FullGeometry().dimensions, 2u);
    EXPECT_EQ(model.QualifiedGeometry().dimensions, 2u);
    EXPECT_EQ(model.Integrated().dimensions, 5u);
    EXPECT_EQ(model.FullGeometry().references, model.QualifiedGeometry().references);
    EXPECT_EQ(std::bit_cast<std::uint64_t>(model.FullGeometry().references.front().front()),
        0xbfe588f178854b20ULL);
    EXPECT_EQ(model.Integrated().priors.back(), 48. / 12426.);
    EXPECT_EQ(model.Integrated().asinh_anchors[2], 1.0000612115259375);
}

TEST(FittedClassificationModel, RejectsMissingAndMalformedCustomModels)
{
    const command_test::ScopedTempDir temporary("invalid_fitted_classifier");
    const auto path = temporary.path() / "model.json";
    EXPECT_THROW(FittedClassificationModel::Load(path), std::runtime_error);
    std::ofstream(path) << R"({"format_version":999,"model_version":"unsupported"})";
    EXPECT_THROW(FittedClassificationModel::Load(path), std::invalid_argument);
}

TEST(FittedClassificationModel, RoundTripsStateAndPredictions)
{
    const command_test::ScopedTempDir temporary("round_trip_fitted_classifier");
    const auto path = temporary.path() / "model.json";
    const ElementClassifier original(FittedClassificationModel::LoadBundled());
    original.Model().Save(path);
    const ElementClassifier reloaded(FittedClassificationModel::Load(path));
    EXPECT_EQ(reloaded.Model().Version(), original.Model().Version());
    EXPECT_NE(reloaded.Model().ArtifactSha256(), original.Model().ArtifactSha256());
    EXPECT_EQ(reloaded.Model().ClassCounts(), original.Model().ClassCounts());
    EXPECT_EQ(reloaded.Model().Integrated().references, original.Model().Integrated().references);
    const ClassificationFeatures query{.serial = 1, .geometry = std::array{1.457175692907336, 1.457175692907336},
        .own_signal = std::array{0.22146439756221714, 1.001938950761154, 1.0}};
    const auto expected = original.Predict(query);
    const auto actual = reloaded.Predict(query);
    EXPECT_EQ(actual.branch, expected.branch);
    EXPECT_EQ(actual.element, expected.element);
    EXPECT_EQ(actual.raw_votes, expected.raw_votes);
    EXPECT_EQ(actual.adjusted_scores, expected.adjusted_scores);
}

} // namespace
} // namespace rhbm_gem::core::classifier

#include "core/classifier/FittedClassificationModel.hpp"
#include "core/classifier/ElementClassifier.hpp"
#include "support/CommandTestHelpers.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>

namespace rhbm_gem::core::classifier {
namespace {

TEST(FittedClassificationModel, LoadsFrozenReferenceStatesAndExactBinary64Values)
{
    const auto model = FittedClassificationModel::LoadBundled();
    EXPECT_EQ(model.Version(), kClassificationModelVersion);
    EXPECT_EQ(model.ArtifactSha256(), kClassificationArtifactSha256);
    ASSERT_EQ(model.Identities().size(), 41798u);
    EXPECT_EQ(model.Identities().front().accession, "22FX");
    EXPECT_EQ(model.Identities().front().serial, 1);
    EXPECT_EQ(model.Identities().front().label, 1u);
    EXPECT_EQ(model.Integrated().dimensions, 5u);
    EXPECT_EQ(model.Integrated().priors.back(), 10100. / 41798.);
    EXPECT_EQ(model.IntegratedCalibration().support, (ClassSupport{14505, 3997, 5807}));
    EXPECT_EQ(model.FormatVersion(), 6);
    EXPECT_FALSE(model.LegacyGeometryCalibration());
    EXPECT_EQ(model.ClassCounts(), (ClassificationClassCounts{24770, 6928, 10100}));
    EXPECT_EQ(model.IntegratedAlpha(), .05);
    EXPECT_EQ(model.IntegratedCalibration().cutoffs, (ClassValues{0.2322544940906378, 0.5715290848996684, 0.3864454410298638}));

    const auto v5 = FittedClassificationModel::Load(
        command_test::ProjectRootPath() / "resources/models/element_prediction_v5.json");
    EXPECT_EQ(v5.FormatVersion(), 5);
    EXPECT_EQ(v5.IntegratedAlpha(), 0.05543352657129569);
    EXPECT_EQ(v5.IntegratedCalibration().support, (ClassSupport{4288, 1087, 1156}));
    EXPECT_EQ(v5.IntegratedCalibration().cutoffs, (ClassValues{1.0423551502606312, 1.2811968315141224, 1.5731369749127964}));
    EXPECT_EQ(model.Integrated().references, v5.Integrated().references);
    EXPECT_EQ(model.Integrated().priors, v5.Integrated().priors);
    EXPECT_TRUE(std::ranges::equal(model.Identities(), v5.Identities(), [](const auto & left, const auto & right) {
        return left.accession == right.accession && left.serial == right.serial && left.label == right.label;
    }));
}

TEST(FittedClassificationModel, RejectsMissingAndMalformedCustomModels)
{
    const command_test::ScopedTempDir temporary("invalid_fitted_classifier");
    const auto path = temporary.path() / "model.json";
    EXPECT_THROW(FittedClassificationModel::Load(path), std::runtime_error);
    std::ofstream(path) << R"({"format_version":999,"model_version":"unsupported"})";
    EXPECT_THROW(FittedClassificationModel::Load(path), std::invalid_argument);
}

TEST(FittedClassificationModel, ScalesExtremeRawMagnitudeAndRejectsUnrepresentableInputs)
{
    const auto model = FittedClassificationModel::Load(
        command_test::ProjectRootPath() / "resources/models/element_prediction_v4.json");
    ASSERT_EQ(model.FormatVersion(), 4);
    ASSERT_TRUE(model.LegacyGeometryCalibration());
    EXPECT_EQ(model.LegacyGeometryCalibration()->support, (ClassSupport{887, 248, 347}));
    const auto & state = model.Integrated();
    const std::array geometry{4.3217540734323912, 1.3208459410544511};
    std::array signal{6.2994795594344325e18, 0.2122557578188195, -2.222804721705766e-21};
    const auto coordinates = state.Transform(geometry, signal);
    const std::array reference_geometry{1.4880960990473655, 1.4880960990473655};
    const std::array reference_signal{0.14904303424950757, 1.1896252644016561, 1.0};
    EXPECT_EQ(state.Transform(reference_geometry, reference_signal), state.references.front());
    EXPECT_EQ(coordinates[2], 1.9914298523470463e+19);
    EXPECT_TRUE(std::isfinite(coordinates[2] * coordinates[2]));
    signal[0] = std::numeric_limits<double>::max();
    EXPECT_THROW(state.Transform(geometry, signal), std::runtime_error);
    signal[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(state.Transform(geometry, signal), std::runtime_error);
}

TEST(FittedClassificationModel, RoundTripsStateAndPredictions)
{
    const command_test::ScopedTempDir temporary("round_trip_fitted_classifier");
    const auto path = temporary.path() / "model.json";
    const ElementClassifier original(FittedClassificationModel::LoadBundled());
    original.Model().Save(path);
    const ElementClassifier reloaded(FittedClassificationModel::Load(path));
    EXPECT_EQ(reloaded.Model().Version(), original.Model().Version());
    EXPECT_EQ(reloaded.Model().ArtifactSha256(), original.Model().ArtifactSha256());
    EXPECT_EQ(reloaded.Model().ClassCounts(), original.Model().ClassCounts());
    EXPECT_EQ(reloaded.Model().Integrated().references, original.Model().Integrated().references);
    const ClassificationFeatures query{.serial = 1, .geometry = std::array{1.457175692907336, 1.457175692907336},
        .own_signal = std::array{0.22146439756221714, 1.001938950761154, 1.0}};
    const auto expected = original.Predict(query);
    const auto actual = reloaded.Predict(query);
    EXPECT_EQ(actual.status, expected.status);
    EXPECT_EQ(actual.candidate, expected.candidate);
    EXPECT_EQ(actual.rejection.compatibility, expected.rejection.compatibility);
    EXPECT_EQ(actual.element, expected.element);
    EXPECT_EQ(actual.raw_votes, expected.raw_votes);
    EXPECT_EQ(actual.adjusted_scores, expected.adjusted_scores);
}

} // namespace
} // namespace rhbm_gem::core::classifier

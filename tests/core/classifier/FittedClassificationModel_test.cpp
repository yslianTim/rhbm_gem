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
    ASSERT_EQ(model.Identities().size(), 12378u);
    EXPECT_EQ(model.Identities().front().accession, "6Z6U");
    EXPECT_EQ(model.Identities().front().serial, 1);
    EXPECT_EQ(model.Identities().front().label, 1u);
    EXPECT_EQ(model.Integrated().dimensions, 5u);
    EXPECT_EQ(model.Integrated().priors.back(), 3297. / 12378.);
    EXPECT_EQ(model.IntegratedCalibration().support, (ClassSupport{4288, 1087, 1156}));
    EXPECT_EQ(model.GeometryCalibration().support, (ClassSupport{887, 248, 347}));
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
    const auto model = FittedClassificationModel::LoadBundled();
    const auto & state = model.Integrated();
    const std::array geometry{4.3217540734323912, 1.3208459410544511};
    std::array signal{6.2994795594344325e18, 0.2122557578188195, -2.222804721705766e-21};
    const auto coordinates = state.Transform(geometry, signal);
    const auto extreme = std::ranges::find_if(model.Identities(), [](const auto & identity) {
        return identity.accession == "7VD8" && identity.serial == 564;
    });
    ASSERT_NE(extreme, model.Identities().end());
    EXPECT_EQ(extreme->label, 1u);
    EXPECT_EQ(coordinates, state.references.at(static_cast<std::size_t>(extreme - model.Identities().begin())));
    EXPECT_EQ(coordinates[2], 2.281292276483689e19);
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

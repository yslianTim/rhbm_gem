#include "core/classifier/FittedClassificationModel.hpp"
#include "core/classifier/ElementClassifier.hpp"
#include "support/CommandTestHelpers.hpp"

#include <gtest/gtest.h>

#include <boost/json.hpp>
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
    ASSERT_EQ(model.Identities().size(), 94045u);
    EXPECT_EQ(model.Identities().front().accession, "22FX");
    EXPECT_EQ(model.Identities().front().serial, 1);
    EXPECT_EQ(model.Identities().front().label, 1u);
    EXPECT_EQ(model.Integrated().dimensions, 9u);
    EXPECT_EQ(model.Integrated().priors.back(), 22737. / 94045.);
    EXPECT_EQ(model.IntegratedCalibration().support, (ClassificationClassCounts{55734, 15574, 22737}));
    EXPECT_EQ(model.ClassCounts(), model.IntegratedCalibration().support);
    EXPECT_EQ(model.RejectionMetadata().at("integrated").as_object().at("alpha").as_double(), .02);
    EXPECT_EQ(model.IntegratedCalibration().cutoffs, (ClassValues{0.7451541989539348, 1.7406573355432657, 1.9285056028947956}));
}

TEST(FittedClassificationModel, BundledCutoffsMatchPooledLoroScoresExactly)
{
    std::ifstream input(command_test::ProjectRootPath() / "resources/models/element_prediction_v14_calibration_scores.json");
    const auto saved = boost::json::parse(input, {}, {.numbers = boost::json::number_precision::precise});
    std::vector<CalibrationClassScores> scores;
    for (const auto & item : saved.at("sources").as_object())
    {
        auto & source = scores.emplace_back();
        for (std::size_t label = 0; label < source.size(); ++label)
            for (const auto & value : item.value().at(kClassificationClasses[label]).as_array())
                source[label].push_back(value.to_number<double>());
    }
    ASSERT_EQ(scores.size(), 34u);
    const auto calibration = FitEmpiricalRejectionCalibration(scores);
    const auto model = FittedClassificationModel::LoadBundled();
    EXPECT_EQ(calibration.support, model.ClassCounts());
    EXPECT_EQ(calibration.cutoffs, model.IntegratedCalibration().cutoffs);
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
    const std::array geometry{4.3217540734323912, 1.3208459410544511, 1.25, 1.2, .1};
    std::array signal{6.2994795594344325e18, 0.2122557578188195, -2.222804721705766e-21, 1.5};
    const auto coordinates = state.Transform(geometry, signal);
    EXPECT_GT(coordinates[kDistanceDimensions], signal[0]);
    EXPECT_TRUE(std::isfinite(coordinates[kDistanceDimensions] * coordinates[kDistanceDimensions]));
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
    const ClassificationFeatures query{.serial = 1, .geometry = std::array{1.457175692907336, 2.16, 1.96, 1.51, .1},
        .signal = std::array{0.22146439756221714, 1.001938950761154, 1.0, -1.25}};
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

#include "core/classifier/FittedClassificationModel.hpp"
#include "core/classifier/ElementClassifier.hpp"
#include "support/CommandTestHelpers.hpp"

#include <gtest/gtest.h>

#include <boost/hash2/sha2.hpp>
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
    EXPECT_EQ(model.Integrated().mad.size(), 9u);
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
    namespace json = boost::json;
    const command_test::ScopedTempDir temporary("invalid_fitted_classifier");
    const auto path = temporary.path() / "model.json";
    EXPECT_THROW(FittedClassificationModel::Load(path), std::runtime_error);

    // Keep just 15 coordinates and two sources. Sign each variant so a stale
    // payload digest cannot hide a missing validation of an individual field.
    std::ifstream input(FittedClassificationModel::BundledPath());
    auto model = json::parse(input, {}, {.numbers = json::number_precision::precise});
    model.as_object().erase("payload_sha256");
    auto & sources = model.at_pointer("/provenance/training_sources").as_array();
    sources.resize(2);
    auto & identities = model.at("identities").as_array();
    identities.clear();
    for (int i : {2, 3})
    {
        auto & source = sources[static_cast<std::size_t>(i - 2)].as_object();
        source["class_support"] = json::array{i, i, i};
        source["qualified_count"] = 3 * i;
        for (int row = 0; row < 3 * i; ++row)
            identities.emplace_back(json::array{source.at("source_id"), row + 1, row % 3});
    }
    model.at_pointer("/provenance/class_counts") = json::array{5, 5, 5};
    model.at_pointer("/rejection/integrated/support") = json::array{5, 5, 5};
    model.at_pointer("/states/integrated/references").as_array().resize(15);
    for (auto & prior : model.at_pointer("/states/integrated/priors").as_array()) prior = "3fd5555555555555";
    const auto load = [&](json::value document) {
        const auto bytes = json::serialize(document);
        boost::hash2::sha2_256 hash;
        hash.update(bytes.data(), bytes.size());
        document.as_object()["payload_sha256"] = boost::hash2::to_string(hash.result());
        std::ofstream(path) << json::serialize(document);
        FittedClassificationModel::Load(path);
    };
    ASSERT_NO_THROW(load(model));
    struct Mutation { const char * field; json::value value; };
    for (const Mutation & mutation : std::initializer_list<Mutation>{
        {"/format_version", 12}, {"/format_version", 14}, {"/configuration/dimensions", 8},
        {"/configuration/neighbors", 16}, {"/configuration/voting_policy", "unsupported"},
        {"/states/integrated/active_layout_indices/8", 7}, {"/states/integrated/metric_scales/7", "4000000000000000"},
        {"/states/integrated/columns/0/mad_denominator", "0000000000000000"},
        {"/states/integrated/priors/0", "3ff0000000000000"}, {"/rejection/method", "unsupported"},
        {"/rejection/calibration_method", "leave-one-atom-out"}, {"/rejection/integrated/alpha", "3ff0000000000000"},
        {"/rejection/integrated/cutoffs/0", "7ff0000000000000"}, {"/rejection/integrated/support/1", 0},
        {"/provenance/training_sources/0/class_support/1", 1},
        {"/provenance/training_sources/0/joint_run_id", sources[1].at("joint_run_id")},
        {"/provenance/training_sources/0/map_sha256", sources[1].at("map_sha256")}})
    {
        SCOPED_TRACE(mutation.field);
        auto variant = model;
        variant.at_pointer(mutation.field) = mutation.value;
        EXPECT_THROW(load(std::move(variant)), std::invalid_argument);
    }
}

TEST(FittedClassificationModel, ReproducesFrozenNineColumnDecimalAndMadBoundary)
{
    // Independently evaluated from decimal significands and the v14 binary64
    // MAD endpoints. Decoding the first sum after division would differ by one ULP.
    const std::array geometry{3.8928179957585995, 2.2265276189307803, 1.82, 1.43, .12300000000000001};
    const std::array signal{.43012787367905925, 1.0726611183595283, -.05139071765723284, -2.31};
    const FeatureVector decoded{
        0x1.f247dc2e881f2p+0, 0x1.1cfedb657966ep+1, 0x1.d1eb851eb851fp+0, 0x1.6e147ae147ae1p+0,
        0x1.b87370fa32c4dp-2, 0x1.1299eb470b828p+0, -0x1.a4fe2574fc306p-5, -0x1.27ae147ae147bp+1, 0x1.f7ced916872b0p-4};
    const FeatureVector standardized{
        0x1.25236d2aeb5e4p-1, 0x1.03dd6f94031e7p+0, 0x1.3ae9923ab4494p-2, -0x1.2a3c614f654e0p-2,
        -0x1.600eec924f7a3p+0, 0x1.563ee3e7596bbp-1, 0x1.b9ff84ba420c6p-1, -0x1.d2492a775794cp+1, 0x1.d59b5d32fdf86p-1};
    EXPECT_EQ(DecodeElementFeatures(geometry, signal), decoded);
    const auto model = FittedClassificationModel::LoadBundled();
    EXPECT_EQ(model.Integrated().Transform(geometry, signal), standardized);
}

TEST(FittedClassificationModel, ScalesExtremeRawMagnitudeAndRejectsUnrepresentableInputs)
{
    const auto model = FittedClassificationModel::LoadBundled();
    const auto & state = model.Integrated();
    const std::array geometry{4.3217540734323912, 1.3208459410544511, 1.25, 1.2, .1};
    std::array signal{6.2994795594344325e18, 0.2122557578188195, -2.222804721705766e-21, 1.5};
    const auto coordinates = state.Transform(geometry, signal);
    EXPECT_GT(coordinates[4], signal[0]);
    EXPECT_TRUE(std::isfinite(coordinates[4] * coordinates[4]));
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

#include "core/classifier/ElementClassifier.hpp"
#include "core/classifier/ClassificationProvenance.hpp"

#include <boost/json.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <limits>

namespace rhbm_gem::core::classifier {
namespace {

ClassificationFeatures FrozenQuery()
{
    return {.serial = 1, .geometry = std::array{1.4872477937452058, 2.18, 2.07, 1.91, .1},
        .signal = std::array{0.64341026692534786, 1.0071813368848008, -0.38759531490198401, 1.7}};
}

TEST(ElementClassifier, SeparatesAvailabilityFromNumericalErrors)
{
    const ElementClassifier classifier(FittedClassificationModel::LoadBundled());
    const auto unavailable = classifier.Predict(ClassificationFeatures{.serial = 2});
    EXPECT_EQ(unavailable.status, PredictionStatus::Unavailable);
    EXPECT_FALSE(unavailable.element);
    EXPECT_EQ(unavailable.failure_reason, "query-geometry-unavailable");
    auto invalid = FrozenQuery();
    invalid.geometry->front() = std::numeric_limits<double>::infinity();
    EXPECT_THROW(classifier.Predict(invalid), std::runtime_error);
}

TEST(ClassificationProvenance, DistinguishesSharedObservationsFromComparableAtomIdentities)
{
    const auto model = FittedClassificationModel::LoadBundled();
    const auto source = ReadClassificationSource(model.Provenance().at("training_sources").as_array().front().as_object());
    ASSERT_EQ(source.pdb_id, "22FX");
    const auto & run = source.joint_run_id;
    const auto & map = source.map_sha256;
    const auto & structure = source.model_sha256;
    const auto pdb = ReadClassificationSource(boost::json::object{{"pdb_id", "22fx"}}).pdb_id;
    struct Case
    {
        ClassificationSourceIdentity query;
        int serial;
        std::vector<std::string> expected;
    };
    const std::vector<Case> cases{
        {{run, structure, map, pdb}, 1, {"includes 1 requested atom"}},
        {{"other", structure, map, pdb}, 1000000, {"disjoint targets"}},
        {{run, "", "", pdb}, 1, {"includes 1 requested atom", "independence could not be confirmed"}},
        {{run, "", map, "AAAA"}, 1, {"shares a density map", "independence could not be confirmed"}},
        {{"other", "different", map, "AAAA"}, 1, {"shares a density map"}},
        {{"other", structure, "different", ""}, 1, {"shares a structure"}},
        {{"other", "different", "different", pdb}, 1, {"shares a structure"}},
        {{"other", "different", map, pdb}, 1, {"shares a density map", "shares a structure"}},
        {{run, "different", map, "AAAA"}, 1, {"shares a density map", "independence could not be confirmed"}},
        {{run, structure, "different", pdb}, 1, {"shares a structure", "independence could not be confirmed"}},
        {{"other", "", map, ""}, 1, {"shares a density map", "independence could not be confirmed"}},
        {{}, 1, {"independence could not be confirmed"}},
        {{"other", "different", "different", "AAAA"}, 1, {}},
    };
    for (const auto & test : cases)
    {
        const auto warnings = ClassificationIndependenceWarnings(model, test.query, std::array{test.serial});
        ASSERT_EQ(warnings.size(), test.expected.size());
        for (std::size_t i = 0; i < warnings.size(); ++i)
            EXPECT_NE(warnings[i].find(test.expected[i]), std::string::npos) << warnings[i];
    }
    EXPECT_FALSE(DuplicateTrainingReconstruction({}, {}));
    EXPECT_TRUE(DuplicateTrainingReconstruction(source, {run, "different", "different", ""}));
    EXPECT_TRUE(DuplicateTrainingReconstruction(source, {"other", "different", map, ""}));
}

TEST(OpenSetRejection, KeepsExactCutoffTiesAndSeparatesAmbiguousFromUnknown)
{
    const ClassValues scores{0., 1., 4.};
    const RejectionCalibration cutoffs{.cutoffs = {0., .5, 3.}};
    const auto accepted = DecideIntegratedRejection(scores, 0, cutoffs);
    EXPECT_EQ(accepted.status, PredictionStatus::Predicted);
    EXPECT_EQ(accepted.compatibility[0], .5);
    EXPECT_EQ(DecideIntegratedRejection(scores, 1, cutoffs).status, PredictionStatus::Ambiguous);
    EXPECT_EQ(DecideIntegratedRejection(scores, 2, RejectionCalibration{.cutoffs = {0., 1., 4.}}).compatible,
        (std::array{true, true, true}));
    auto outside = scores;
    outside[0] = std::nextafter(0., 1.);
    EXPECT_EQ(DecideIntegratedRejection(outside, 0, cutoffs).status, PredictionStatus::Unknown);
}

TEST(OpenSetRejection, ExcludesTheEntireReconstructionAndOtherClassesDuringTraining)
{
    std::array<ReconstructionReferences, 3> sources;
    sources[0][0] = {{}, {.1}};
    sources[1][0] = {{2.}};
    sources[1][1] = {{}};
    sources[2][0] = {{0., 0., 0., 0., 1.}};
    EXPECT_EQ(ScoreTrainingNonconformity({}, sources, 0, 0), 1.);
    EXPECT_THROW(ScoreTrainingNonconformity({}, sources, 1, 1), std::invalid_argument);
    EXPECT_THROW(ScoreTrainingNonconformity({1.e200}, sources, 0, 0), std::runtime_error);
    EXPECT_THROW(ScoreTrainingNonconformity({1.e-200}, sources, 0, 0), std::runtime_error);
}

TEST(OpenSetRejection, PoolsAtomsAcrossUnequalSourcesAndIncludesExactQuantileBoundary)
{
    std::array<CalibrationClassScores, 2> sources;
    for (auto & label : sources[0]) label.assign(49, 1.);
    for (auto & label : sources[1]) label = {9.};
    const auto boundary = FitEmpiricalRejectionCalibration(sources);
    EXPECT_EQ(boundary.cutoffs, (ClassValues{1., 1., 1.}));
    EXPECT_EQ(boundary.support, (ClassSupport{50, 50, 50}));
    sources[0][0].pop_back();
    std::swap(sources[0], sources[1]);
    EXPECT_EQ(FitEmpiricalRejectionCalibration(sources).cutoffs, (ClassValues{9., 1., 1.}));
    sources[0][1].clear();
    EXPECT_THROW(FitEmpiricalRejectionCalibration(sources), std::invalid_argument);
    for (double invalid : {-1., std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()})
    {
        sources[0][1] = {invalid};
        EXPECT_THROW(FitEmpiricalRejectionCalibration(sources), std::invalid_argument);
    }
    EXPECT_THROW(FitEmpiricalRejectionCalibration({}), std::invalid_argument);
}

} // namespace
} // namespace rhbm_gem::core::classifier

#include "core/classifier/ClassificationDataset.hpp"
#include "core/classifier/ClassificationEvaluation.hpp"
#include "../../../resources/tools/developer/GeometryStudy.hpp"
#include "core/estimator/PotentialFittingWorkflow.hpp"
#include "support/CommandTestHelpers.hpp"
#include "support/JointPartialSelection.hpp"

#include <rhbm_gem/data/object/ModelAnalysisEditor.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>

#include <gtest/gtest.h>
#include <bit>
#include <cstdint>
#include <fstream>

namespace rhbm_gem::core::classifier {
namespace {

constexpr int kOutputCount{20};
constexpr std::array labels{Element::CARBON, Element::NITROGEN, Element::OXYGEN};

joint_partial_test::Fixture MakeQualifiedFixture()
{
    joint_partial_test::Fixture fixture;
    std::vector<std::unique_ptr<AtomObject>> atoms;
    std::array<std::array<double, 3>, kOutputCount + 1> positions;
    for (int i = 0; i < kOutputCount + 2; ++i)
    {
        auto atom = std::make_unique<AtomObject>();
        atom->SetSerialID(i + 1);
        atom->SetElement(i == kOutputCount + 1 ? Element::HYDROGEN : labels[static_cast<std::size_t>(i) % labels.size()]);
        atom->SetPosition(i == kOutputCount ? -4.8 : i == kOutputCount + 1 ? 0.1 : 6.0 * i, 0, 0);
        atom->SetChainID("A");
        atom->SetComponentID("ALA");
        atom->SetAtomID("CA" + std::to_string(i));
        if (i <= kOutputCount) positions[static_cast<std::size_t>(i)] = atom->GetPosition();
        atoms.push_back(std::move(atom));
    }
    fixture.model = std::make_unique<ModelObject>(std::move(atoms));
    fixture.model->SelectAtoms([](const auto & atom) { return atom.GetSerialID() <= kOutputCount; });
    const std::array dims{451, 25, 25};
    const std::array spacing{.3, .3, .3}, origin{-9., -3.6, -3.6};
    auto values = std::make_unique<double[]>(451 * 25 * 25);
    for (int z = 0; z < dims[2]; ++z)
        for (int y = 0; y < dims[1]; ++y)
            for (int x = 0; x < dims[0]; ++x)
            {
                const auto position = simulation::GridPosition({x, y, z}, spacing, origin);
                double value{};
                for (int i = 0; i <= kOutputCount; ++i)
                {
                    const auto square = simulation::SupportSquare(position, positions[static_cast<std::size_t>(i)]);
                    if (square > 6.25) continue;
                    const auto basis = joint_component::EvaluateKernel(square, i == kOutputCount ? .3 : .5, 2.5);
                    value += 2.0 * basis.gaussian + (i == 0 ? .2 * basis.charge : 0.0);
                }
                values[static_cast<std::size_t>(x + dims[0] * (y + dims[1] * z))] = value;
            }
    fixture.map = std::make_unique<MapObject>(dims, spacing, origin, std::move(values));
    return fixture;
}

void ExpectBits(double first, double second)
{
    EXPECT_EQ(std::bit_cast<std::uint64_t>(first), std::bit_cast<std::uint64_t>(second));
}

void SetFingerprints(ModelObject & model, char model_digest, char map_digest)
{
    auto metadata = model.GetAnalysisView().GetJointResult()->metadata;
    metadata.model_sha256 = std::string(64, model_digest);
    metadata.map_sha256 = std::string(64, map_digest);
    metadata.map_normalization = JointMapNormalization{};
    metadata.simulation = true;
    model.EditAnalysis().UpdateJointMetadata(std::move(metadata));
}

} // namespace

TEST(ClassificationDatasetTest, GeometryCataloguePreservesCutoffDuplicatesAndUndefinedRatios)
{
    study::GeometrySource source;
    source.atoms = {{1,{0.,0.,0.}}, {2,{0.,0.,0.}}, {3,{1.,0.,0.}}, {4,{0.,2.,0.}},
        {5,{0.,0.,2.001}}, {6,{8.,0.,0.}}};
    for (const int id : {1, 6}) source.selected.emplace(id, study::Site{Element::CARBON, "ALA", "CA", {}});
    const auto rows = study::ComputeGeometry(source);
    const auto & g = rows.at(1).geometry;
    EXPECT_EQ(rows.at(1).members, (std::vector{2,3,4}));
    EXPECT_EQ(g.count, 3u);
    EXPECT_EQ(g.sum, 3.);
    EXPECT_EQ(g.distance, 0.);
    EXPECT_TRUE(std::isnan(study::GeometryFeatures(g, 5)[0]));
    EXPECT_EQ(study::GeometryFeatures(g, 4)[0], 1.);
    const auto & isolated = rows.at(6).geometry;
    EXPECT_EQ(isolated.count, 0u);
    EXPECT_EQ(isolated.sum, 0.);
    EXPECT_EQ(isolated.distance, 7.);
    EXPECT_TRUE(std::isnan(study::GeometryFeatures(isolated, 4)[0]));
    source.atoms.resize(1);
    EXPECT_TRUE(std::isnan(study::ComputeGeometry(source).at(1).geometry.distance));
}

TEST(ClassificationDatasetTest, GeometryInventoryUsesUnselectedNonHydrogenNeighborsWithoutFitting)
{
    std::vector<std::unique_ptr<AtomObject>> atoms;
    for (int i = 0; i < 4; ++i)
    {
        auto atom = std::make_unique<AtomObject>();
        atom->SetSerialID(i + 1);
        atom->SetElement(i == 1 ? Element::HYDROGEN : Element::CARBON);
        atom->SetPosition(i * .5, 0., 0.);
        atoms.push_back(std::move(atom));
    }
    ModelObject model(std::move(atoms));
    model.SelectAtoms([](const auto & atom) { return atom.GetSerialID() < 3; });
    const auto source = study::CaptureGeometry(model);
    EXPECT_EQ(source.selected.size(), 1u);
    EXPECT_EQ(source.atoms.size(), 3u);
    const auto before = study::ComputeGeometry(source);
    EXPECT_EQ(before.at(1).members, (std::vector{3,4}));
    EXPECT_EQ(before.at(1).geometry.sum, 2.5);
    EXPECT_EQ(before.at(1).geometry.distance, 1.);
    for (const auto id : {1,3,4}) model.FindAtomPtr(id)->SetElement(Element::OXYGEN);
    const auto after = study::ComputeGeometry(study::CaptureGeometry(model));
    EXPECT_EQ(before.at(1).members, after.at(1).members);
    ExpectBits(before.at(1).geometry.sum, after.at(1).geometry.sum);
    ExpectBits(before.at(1).geometry.distance, after.at(1).geometry.distance);
    ClassificationSource persisted;
    const auto unqualified = BuildClassificationSamples(model, persisted, 0);
    ASSERT_FALSE(unqualified.empty());
    EXPECT_FALSE(unqualified.front().HasCompleteFeatures());
}

TEST(ClassificationDatasetTest, GeometryPerturbationReproduciblyRebuildsMembership)
{
    study::GeometrySource source;
    source.atoms = {{1,{0.,0.,0.}}, {2,{2.,0.,0.}}, {3,{-2.,0.,0.}}};
    source.selected.emplace(1, study::Site{Element::CARBON, "ALA", "CA", {}});
    const auto run = [&](unsigned seed, unsigned role) {
        return study::ComputeGeometry(source, .2, seed, 0, role).at(1);
    };
    const auto a = run(20261201, 1), repeated = run(20261201, 1), b = run(20261201, 2);
    EXPECT_EQ(a.members, repeated.members);
    ExpectBits(a.geometry.sum, repeated.geometry.sum);
    ExpectBits(a.geometry.distance, repeated.geometry.distance);
    EXPECT_NE(a.geometry.distance, b.geometry.distance);
    bool membership_changed = false;
    for (unsigned seed = 20261201; seed <= 20261203; ++seed)
        membership_changed |= run(seed, 3).members != study::ComputeGeometry(source).at(1).members;
    EXPECT_TRUE(membership_changed);
}

TEST(ClassificationDatasetTest, NonHydrogenElementPermutationPreservesFixedMapFeaturesAndEvidence)
{
    auto fixture = MakeQualifiedFixture();
    auto & model = *fixture.model;
    auto & map = *fixture.map;
    auto permuted = model;
    for (int i = 0; i <= kOutputCount; ++i)
        permuted.FindAtomPtr(i + 1)->SetElement(labels[(static_cast<std::size_t>(i) + 1) % labels.size()]);

    FitOptions options;
    options.quiet_mode = true;
    options.thread_size = options.joint_initialization_thread_size = 1;
    detail::RunPotentialFittingWorkflowForSelection(map, model, options);
    detail::RunPotentialFittingWorkflowForSelection(map, permuted, options);
    const auto & first = *model.GetAnalysisView().GetJointResult();
    const auto & second = *permuted.GetAnalysisView().GetJointResult();
    ASSERT_TRUE(IsQualifiedJointAnalysisResult(first)) << first.initialization.reason;
    ASSERT_TRUE(IsQualifiedJointAnalysisResult(second));
    EXPECT_EQ(first.atom_ids, second.atom_ids);
    EXPECT_EQ(first.selection_domain, second.selection_domain);
    EXPECT_EQ(first.row_ids, second.row_ids);
    EXPECT_EQ(first.fitting_row_ids, second.fitting_row_ids);
    EXPECT_EQ(first.fitting_to_original_rows, second.fitting_to_original_rows);
    EXPECT_EQ(first.fitting_to_original_contributors, second.fitting_to_original_contributors);
    EXPECT_EQ(first.runtime_convergence, second.runtime_convergence);
    EXPECT_EQ(first.target_runtime_convergence, second.target_runtime_convergence);
    ASSERT_EQ(first.evidence.size(), second.evidence.size());
    for (std::size_t i = 0; i < first.evidence.size(); ++i)
    {
        const auto & evidence = first.evidence[i];
        if (evidence.name != "global-width-calibration" && evidence.name != "global-width-lower-bound")
            continue;
        EXPECT_EQ(evidence.name, second.evidence[i].name);
        EXPECT_EQ(evidence.status, second.evidence[i].status);
        EXPECT_EQ(evidence.value, second.evidence[i].value);
        EXPECT_EQ(evidence.threshold, second.evidence[i].threshold);
    }
    ASSERT_TRUE(first.contributor_reconstruction);
    ASSERT_TRUE(second.contributor_reconstruction);
    auto left = *first.contributor_reconstruction;
    auto right = *second.contributor_reconstruction;
    left.joint_run_id.clear();
    right.joint_run_id.clear();
    for (auto & replacement : left.replacements) replacement.joint_run_id.clear();
    for (auto & replacement : right.replacements) replacement.joint_run_id.clear();
    EXPECT_FALSE(left.replacements.empty());
    EXPECT_EQ(left, right);

    ClassificationSource source, altered_source;
    const auto samples = BuildClassificationSamples(model, source, 0);
    const auto altered = BuildClassificationSamples(permuted, altered_source, 0);
    const auto shared = BuildLocalFittingFeatureRows(model);
    ASSERT_EQ(samples.size(), static_cast<std::size_t>(kOutputCount));
    ASSERT_EQ(altered.size(), samples.size());
    ASSERT_EQ(shared.size(), samples.size());
    std::size_t complete{};
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        const auto & a = samples[i];
        const auto & b = altered[i];
        EXPECT_NE(a.element, b.element);
        EXPECT_EQ(a.local_features.serial_id, b.local_features.serial_id);
        EXPECT_EQ(a.local_features.serial_id, shared[i].serial_id);
        EXPECT_EQ(a.quality.role, FittingRole::OutputTarget);
        EXPECT_EQ(a.quality.local_convergence, b.quality.local_convergence);
        EXPECT_EQ(a.quality.local_conditioning, b.quality.local_conditioning);
        EXPECT_EQ(a.quality.point_quality, b.quality.point_quality);
        EXPECT_EQ(a.quality.width_boundary, b.quality.width_boundary);
        EXPECT_EQ(a.missing, b.missing);
        EXPECT_EQ(a.exclusions, b.exclusions);
        complete += a.HasCompleteFeatures() ? 1u : 0u;
        const auto original = AtomLocalPotentialView::For(*model.FindAtomPtr(a.local_features.serial_id));
        const auto changed = AtomLocalPotentialView::For(*permuted.FindAtomPtr(a.local_features.serial_id));
        EXPECT_EQ(original.GetJointStageModel().ToVector(), changed.GetJointStageModel().ToVector());
        for (std::size_t feature = 0; feature < kLocalFittingFeatureCount; ++feature)
        {
            ExpectBits(a.local_features.features[feature], b.local_features.features[feature]);
            ExpectBits(a.local_features.features[feature], shared[i].features[feature]);
        }
    }
    EXPECT_GT(complete, 0u);
}

TEST(ClassificationDatasetTest, LoadsMultipleV28SourcesInCanonicalOrderAndRejectsOverlaps)
{
    const command_test::ScopedTempDir dir{"classification-manifest"};
    auto fixture = MakeQualifiedFixture();
    FitOptions options;
    options.quiet_mode = true;
    options.thread_size = options.joint_initialization_thread_size = 1;
    detail::RunPotentialFittingWorkflowForSelection(*fixture.map, *fixture.model, options);
    const auto first_db = dir.path() / "z.sqlite";
    const auto second_db = dir.path() / "a.sqlite";
    auto other_model = *fixture.model;
    SetFingerprints(*fixture.model, 'a', 'b');
    const DataRepository first{first_db}, second{second_db};
    first.SaveModel(*fixture.model, "first");
    second.SaveModel(*fixture.model, "duplicate");
    SetFingerprints(other_model, 'c', 'd');
    second.SaveModel(other_model, "second");

    const auto manifest = dir.path() / "manifest.json";
    const auto write = [&](std::string_view key) {
        std::ofstream file(manifest);
        file << R"({"dataset_version":1,"sources":[{"database":"z.sqlite","model_key":"first","validation_group":"1"},)"
             << R"({"database":"a.sqlite","validation_group":"2","model_key":")" << key << R"("}]})";
    };
    write("second");
    const auto dataset = LoadClassificationDataset(manifest);
    ASSERT_EQ(dataset.sources.size(), 2u);
    EXPECT_TRUE(dataset.sources[0].exclusions.empty());
    EXPECT_EQ(dataset.sources[0].model_key, "second");
    EXPECT_EQ(dataset.sources[1].model_key, "first");
    EXPECT_EQ(dataset.sources[1].metadata->map_sha256, std::string(64, 'b'));
    EXPECT_EQ(dataset.manifest_sha256.size(), 64u);
    ASSERT_EQ(dataset.samples.size(), static_cast<std::size_t>(2 * kOutputCount));
    EXPECT_EQ(dataset.samples[0].local_features.serial_id, dataset.samples[kOutputCount].local_features.serial_id);
    EXPECT_NE(dataset.samples[0].source_index, dataset.samples[kOutputCount].source_index);
    EXPECT_FALSE(dataset.samples[0].joint_run_id.empty());
    for (const auto policy : kTransformationPolicies)
    {
        const auto run = EvaluateClassification(dataset, {labels.begin(), labels.end()}, 1, true,
            FeatureRepresentation::F6, nullptr, policy);
        ASSERT_EQ(run.folds.size(), 2u);
        EXPECT_EQ(run.results[1].metrics.inventory, kOutputCount);
        EXPECT_GT(run.results[1].metrics.predicted, 0u) << run.results[1].failure;
    }
    write("duplicate");
    EXPECT_THROW(LoadClassificationDataset(manifest), std::runtime_error);
    const auto nonexistent = dir.path() / "missing.sqlite";
    EXPECT_THROW(DataRepository(nonexistent, DataRepository::Access::ReadOnly), std::runtime_error);
    EXPECT_FALSE(std::filesystem::exists(nonexistent));
}

TEST(ClassificationDatasetTest, PreservesSelectedInventoryWithMissingJointData)
{
    auto fixture = joint_partial_test::Make("weak");
    fixture.model->FindAtomPtr(1)->SetElement(Element::UNK);
    ClassificationSource source;
    const auto samples = BuildClassificationSamples(*fixture.model, source, 0);
    ASSERT_EQ(samples.size(), 1u);
    EXPECT_FALSE(samples[0].HasLabel());
    EXPECT_TRUE(samples[0].missing.all());
    EXPECT_FALSE(samples[0].HasCompleteFeatures());
    EXPECT_EQ(samples[0].quality.reconstruction, JointCheckStatus::Unavailable);
    EXPECT_EQ(source.exclusions, (std::vector<std::string>{"missing-joint-result"}));
}

} // namespace rhbm_gem::core::classifier

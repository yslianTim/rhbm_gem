#include "core/features/JointSignalFeatures.hpp"
#include "core/painter/detail/GroupPlotData.hpp"
#include "data/detail/AtomClassifier.hpp"

#include <rhbm_gem/core/PainterFunctions.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisEditor.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <gtest/gtest.h>
#include <cmath>

#ifdef HAVE_ROOT
#include "support/CommandTestHelpers.hpp"
#include <TROOT.h>
#include <fstream>
#endif

namespace rhbm_gem::painter_internal {
namespace {

const auto kAla = data_internal::GetMainChainGroupKey(0, Residue::ALA);
const auto kGly = data_internal::GetMainChainGroupKey(1, Residue::GLY);

JointAnalysisResult MakeJointResult()
{
    constexpr auto passed = JointCheckStatus::Passed;
    JointAnalysisResult joint;
    joint.atom_ids = {"1", "2", "3", "4", "5", "6", "7"};
    auto & domain = joint.selection_domain.emplace();
    domain.output_indices = {0, 1, 2, 3, 4};
    domain.buffer_indices = {5};
    domain.contributor_policy = BufferExpansionContributorPolicy;
    domain.buffer_expansion = JointBufferExpansionProvenance{1, 1, 0, 2, 1, 0, 1};
    joint.fitting_to_original_contributors = {0, 1, 2, 3, 4, 5};
    joint.initialization.valid = joint.search_completed = true;
    joint.runtime_convergence = joint.target_runtime_convergence = passed;
    joint.evidence = {
        {"global-width-calibration", passed, JointEvidenceScope::AssembledGlobal, 1., 4., {}},
        {"global-width-lower-bound", passed, JointEvidenceScope::AssembledGlobal, 4., 1., {}}
    };
    auto & component = joint.components.emplace_back();
    component.atoms = joint.fitting_to_original_contributors;
    component.runtime_convergence = component.target_runtime_convergence = passed;
    auto & state = component.state.emplace();
    state.ac = {2., -.25, 2., -.25, 4., -.25, 6., .5, 6., .5, 1., .1};
    state.tau = {1., 1., 3., 4., 4., 1.};
    for (double width : state.tau) state.log_tau.push_back(std::log(width));
    joint.assembled_state = state;
    auto & evidence = component.target_evidence.emplace();
    for (auto id : component.atoms)
    {
        auto & point = evidence.point_atoms.emplace_back();
        point.atom = id;
        point.component_convergence = point.parameter_validity = passed;
    }
    joint.target_evidence = evidence;
    return joint;
}

ModelObject MakeGroupModel(const JointAnalysisResult & joint)
{
    constexpr std::array positions{0., 4., 9., 10., 12., 1.5, 4.5, -1., .1};
    std::vector<std::unique_ptr<AtomObject>> atoms;
    for (std::size_t index = 0; index < positions.size(); ++index)
    {
        auto & atom = atoms.emplace_back(std::make_unique<AtomObject>());
        const auto id = static_cast<int>(index + 1);
        const bool gly = id == 4 || id == 5;
        const auto residue = gly ? Residue::GLY : Residue::ALA;
        const auto spot = gly ? Spot::C : Spot::CA;
        atom->SetSerialID(id);
        atom->SetSequenceID(id);
        atom->SetChainID(id == 2 ? "B" : "A");
        atom->SetResidue(residue);
        atom->SetComponentKey(static_cast<ComponentKey>(residue));
        atom->SetSpot(spot);
        atom->SetAtomKey(static_cast<AtomKey>(spot));
        atom->SetElement(id == 9 ? Element::HYDROGEN : Element::CARBON);
        atom->SetPosition(positions[index], 0., 0.);
    }
    ModelObject model{std::move(atoms)};
    model.SetPdbID("group_test");
    model.SelectAtoms([](const auto & atom) { return atom.GetSerialID() <= 5; });
    auto editor = model.EditAnalysis();
    editor.InitializeFromSelection();
    editor.ApplyJointResult(joint, "group-test-run");
    return model;
}

void SetPrior(ModelObject & model, GroupKey key, std::vector<int> members,
    const GaussianModel3D & prior, const std::string & run_id = "group-test-run")
{
    GroupParameterSummary summary;
    summary.status = EvidenceStatus::Available;
    summary.source_id = run_id;
    summary.eligible_count = members.size();
    summary.member_ids = std::move(members);
    auto & inference = summary.inference.emplace();
    inference.prior = {prior, GaussianModel3DUncertainty{.2, .1,
        std::numeric_limits<double>::quiet_NaN()}};
    inference.member_results.resize(summary.member_ids.size());
    for (auto & member : inference.member_results)
        member.posterior = {GaussianModel3D{1., .5, 0.}, GaussianModel3DUncertainty{}};
    model.EditAnalysis().ApplyAtomGroupParameterSummary(key, std::move(summary));
}

#ifdef HAVE_ROOT
int CountPdfPages(const std::filesystem::path & path)
{
    std::ifstream pdf(path, std::ios::binary);
    EXPECT_TRUE(pdf) << path;
    int count{};
    for (std::string line; std::getline(pdf, line);)
        if (line == "/Type /Page") ++count;
    return count;
}
#endif

TEST(GroupPlotData, UsesOnePriorPerGroupAndCompleteAcceptedJointScales)
{
    const auto joint = MakeJointResult();
    auto model = MakeGroupModel(joint);
    const GaussianModel3D ala{12., 3., -2.}, gly{3., 2., .5};
    SetPrior(model, kAla, {1, 2}, ala);
    SetPrior(model, kGly, {4, 5}, gly);
    auto data = CollectMainChainGroupPlotPoints(model);
    ASSERT_EQ(data.points.size(), 2u);
    EXPECT_EQ(data.points[0].key, kAla);
    EXPECT_EQ(data.points[1].key, kGly);
    EXPECT_EQ(data.residue_positions.at(Residue::ALA), 0);
    EXPECT_EQ(data.residue_positions.at(Residue::GLY), 7);

    const auto run = core::features::ExtractAcceptedJointSignal(joint);
    const auto scales = core::features::PrepareJointSignalStatistics(run).statistics;
    EXPECT_EQ(scales.accepted_buffer, 1u);
    EXPECT_EQ(scales.median_width, 2.);
    ASSERT_TRUE(scales.median_magnitude);
    const auto response = core::features::IntegrateModelSignal(12., 3., -2.);
    ASSERT_TRUE(data.points[0].signal);
    EXPECT_DOUBLE_EQ((*data.points[0].signal)[0], *response.integrated_magnitude.value / *scales.median_magnitude);
    EXPECT_DOUBLE_EQ((*data.points[0].signal)[1], 1.5);
    EXPECT_DOUBLE_EQ((*data.points[0].signal)[2], *response.integral_fraction.value);
    EXPECT_LT((*data.points[0].signal)[2], 0.);
    // Only estimated members supply the medians. The neighboring Buffer, Halo
    // and other non-hydrogen atoms contribute to their geometry.
    EXPECT_EQ(data.points[0].geometry, (std::array{.75, .75}));
    EXPECT_EQ(data.points[1].geometry, (std::array{1.25, 1.5}));

#ifdef HAVE_ROOT
    gROOT->SetBatch(kTRUE);
    command_test::ScopedTempDir output("group_plot_features");
    ASSERT_NO_THROW(core::PaintGaus({&model}, output.path().string()));
    EXPECT_FALSE(std::filesystem::exists(output.path() / "group_gaus_scatter_group_test.pdf"));
    EXPECT_EQ(CountPdfPages(output.path() / "group_gaus_amino_acid_main_chain_component_group_test.pdf"), 7);
#endif

    model.SelectAtoms([](const auto & atom) { return atom.GetSerialID() == 1; });
    const auto filtered = CollectMainChainGroupPlotPoints(model);
    ASSERT_EQ(filtered.points.size(), data.points.size());
    EXPECT_EQ(filtered.points[0].signal, data.points[0].signal);
    EXPECT_EQ(filtered.points[0].geometry, data.points[0].geometry);

    SetPrior(model, kAla, {1, 2}, ala, "different-run");
    const auto stale = CollectMainChainGroupPlotPoints(model);
    ASSERT_EQ(stale.points.size(), 2u);
    EXPECT_FALSE(stale.points[0].signal);
    EXPECT_EQ(stale.points[0].geometry, data.points[0].geometry);
}

} // namespace
} // namespace rhbm_gem::painter_internal

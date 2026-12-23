#include "core/features/JointSignalFeatures.hpp"
#include "core/painter/detail/CollectivePlotData.hpp"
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

ModelObject MakeGroupModel(const JointAnalysisResult & joint, bool three_ca_groups = false)
{
    constexpr std::array positions{0., 4., 9., 10., 12., 1.5, 4.5, -1., .1};
    std::vector<std::unique_ptr<AtomObject>> atoms;
    for (std::size_t index = 0; index < positions.size(); ++index)
    {
        auto & atom = atoms.emplace_back(std::make_unique<AtomObject>());
        const auto id = static_cast<int>(index + 1);
        const bool gly = id == 4 || id == 5;
        const auto residue = gly ? Residue::GLY : three_ca_groups && id == 3 ? Residue::SER : Residue::ALA;
        const auto spot = gly && !three_ca_groups ? Spot::C : Spot::CA;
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
ModelObject MakeDemoModel(Residue first_ca = Residue::GLY)
{
    auto model = MakeGroupModel(MakeJointResult());
    model.SetPdbID("6Z6U");
    model.SetEmdID("EMD-11103");
    // Two CA sites followed by main-chain C, N and O.
    const std::array residues{first_ca, Residue::PRO, Residue::ALA, Residue::ALA, Residue::ALA};
    constexpr std::array<std::size_t, 5> spots{0, 0, 1, 2, 3};
    for (std::size_t i = 0; i < residues.size(); ++i)
    {
        auto * atom = model.FindAtomPtr(static_cast<int>(i + 1));
        atom->SetChainID("A");
        atom->SetResidue(residues[i]);
        atom->SetComponentKey(static_cast<ComponentKey>(residues[i]));
        atom->SetSpot(data_internal::GetMainChainSpot(spots[i]));
        atom->SetAtomKey(static_cast<AtomKey>(atom->GetSpot()));
        atom->SetElement(data_internal::GetMainChainElement(spots[i]));
    }
    model.EditAnalysis().RebuildAtomGroupsFromSelection();
    for (const auto * atom : model.GetSelectedAtoms())
    {
        const int id = atom->GetSerialID();
        SetPrior(model, data_internal::GetGroupKey(atom), {id}, GaussianModel3D{2. + id, .5 + .1 * id, 0.});
    }
    return model;
}

int CountPdfPages(const std::filesystem::path & path)
{
    std::ifstream pdf(path, std::ios::binary);
    EXPECT_TRUE(pdf) << path;
    int count{};
    for (std::string line; std::getline(pdf, line);)
        if (line == "/Type /Page") ++count;
    return count;
}

TEST(GroupPlotData, DemoWithoutMainModelKeepsReferencePlotsAndSkipsComparison)
{
    gROOT->SetBatch(kTRUE);
    command_test::ScopedTempDir output("demo_missing_main");
    auto fsc = MakeGroupModel(MakeJointResult());
    fsc.SetPdbID("8DQV");
    fsc.SetEmdID("EMD-27661");
    auto reference = MakeDemoModel();
    core::PaintDemo({&fsc}, {{"with_charge", {&reference}}}, output.path().string());
    EXPECT_EQ(CountPdfPages(output.path() / "figure_2_c2.pdf"), 1);
    EXPECT_EQ(CountPdfPages(output.path() / "figure_2_d.pdf"), 1);
    EXPECT_FALSE(std::filesystem::exists(output.path() / "figure_5.pdf"));
}

TEST(GroupPlotData, DemoKeepsBackboneCurvesWithoutGlyOrProMarkers)
{
    gROOT->SetBatch(kTRUE);
    for (const int id : {1, 2})
    {
        SCOPED_TRACE(id);
        command_test::ScopedTempDir output("demo_optional_marker");
        auto model = MakeDemoModel();
        model.SetAtomSelected(id, false);
        core::PaintDemo({&model}, {}, output.path().string());
        EXPECT_EQ(CountPdfPages(output.path() / "figure_2_c1.pdf"), 1);
    }
}

TEST(GroupPlotData, DemoKeepsSamplingAndBackbonePlotsWithOnlyAla)
{
    gROOT->SetBatch(kTRUE);
    command_test::ScopedTempDir output("demo_ala_only");
    auto model = MakeDemoModel(Residue::ALA);
    model.SetAtomSelected(2, false);  // Exclude PRO.
    core::PaintDemo({&model}, {}, output.path().string());
    EXPECT_EQ(CountPdfPages(output.path() / "figure_1_a.pdf"), 1);
    EXPECT_EQ(CountPdfPages(output.path() / "figure_2_c1.pdf"), 1);
}

TEST(GroupPlotData, DemoSkipsOnlyIncompleteChainPlots)
{
    gROOT->SetBatch(kTRUE);
    command_test::ScopedTempDir output("demo_incomplete_chain");
    auto model = MakeDemoModel();
    model.SetAtomSelected(3, false);  // No chain A carbonyl carbon.
    auto reference = MakeDemoModel();
    for (auto * atom : reference.GetSelectedAtoms()) atom->SetChainID("B");
    core::PaintDemo({&model}, {{"with_charge", {&reference}}}, output.path().string());
    EXPECT_FALSE(std::filesystem::exists(output.path() / "figure_2_c1.pdf"));
    EXPECT_FALSE(std::filesystem::exists(output.path() / "figure_2_c2.pdf"));
    EXPECT_EQ(CountPdfPages(output.path() / "figure_2_d.pdf"), 1);
    EXPECT_EQ(CountPdfPages(output.path() / "figure_3_b.pdf"), 1);
    EXPECT_EQ(CountPdfPages(output.path() / "figure_5.pdf"), 1);
}

TEST(GroupPlotData, DemoDoesNotOpenSamplingPlotWithoutAlaCaMembers)
{
    gROOT->SetBatch(kTRUE);
    for (const bool with_prior : {false, true})
    {
        SCOPED_TRACE(with_prior);
        command_test::ScopedTempDir output("demo_missing_ala_ca");
        auto model = MakeDemoModel();
        if (with_prior)
        {
            model.EditAnalysis().SetAtomGroupAlphaG(kAla, .5);
            SetPrior(model, kAla, {}, GaussianModel3D{3., .7, 0.});
        }
        core::PaintDemo({&model}, {}, output.path().string());
        EXPECT_FALSE(std::filesystem::exists(output.path() / "figure_1_a.pdf"));
        EXPECT_EQ(CountPdfPages(output.path() / "figure_2_c1.pdf"), 1);
    }
}

TEST(GroupPlotData, DemoBoxplotRequiresCaCarbonAndNitrogenPriorsForEachModel)
{
    gROOT->SetBatch(kTRUE);
    for (const auto missing : {Spot::CA, Spot::C, Spot::N, Spot::O})
    {
        SCOPED_TRACE(static_cast<int>(missing));
        command_test::ScopedTempDir output("demo_missing_width");
        auto main = MakeDemoModel();
        auto second = MakeDemoModel();
        second.SetPdbID("6DRV");
        second.SetEmdID("EMD-8908");
        for (const auto * atom : second.GetSelectedAtoms())
        {
            if (atom->GetSpot() == missing)
                second.EditAnalysis().SetAtomGroupAlphaG(data_internal::GetGroupKey(atom), .5);
        }
        auto third = MakeDemoModel();
        third.SetPdbID("9GXM");
        third.SetEmdID("EMD-51667");
        core::PaintDemo({&main, &second, &third}, {}, output.path().string());
        const auto boxplot = output.path() / "figure_gaus_backbone_boxplot.pdf";
        if (missing == Spot::O)
        {
            EXPECT_EQ(CountPdfPages(boxplot), 1);
        }
        else
        {
            EXPECT_FALSE(std::filesystem::exists(boxplot));
        }
        EXPECT_EQ(CountPdfPages(output.path() / "figure_3_b.pdf"), 1);
    }
}
#endif

TEST(GroupPlotData, CollectiveUsesTransformedPriorsWithEqualWeightEvenAfterSelection)
{
    const auto joint = MakeJointResult();
    auto model = MakeGroupModel(joint, true);
    model.SetKeyTag("experiment");
    model.SetResolution(1.25);
    model.SetResolutionMethod("FSC 0.143 CUT-OFF");
    SetPrior(model, kAla, {1, 2}, GaussianModel3D{12., 3., -2.});
    SetPrior(model, data_internal::GetMainChainGroupKey(0, Residue::SER), {3}, GaussianModel3D{3., 2., .5});
    SetPrior(model, data_internal::GetMainChainGroupKey(0, Residue::GLY), {4, 5}, GaussianModel3D{6., 1., 0.});
    model.SelectAtoms([](const auto & atom) { return atom.GetChainID() == "B"; });
    const auto data = PrepareCollectivePlotData({&model}, {});
    ASSERT_EQ(data.size(), 1u);
    const auto & stats = data.front().models.front();
    EXPECT_EQ(stats.model_key, "experiment");
    EXPECT_TRUE(stats.fsc_0143);
    const auto & ca = stats.spots[0];
    EXPECT_EQ(ca.residue_support, (std::vector{Residue::ALA, Residue::GLY, Residue::SER}));
    EXPECT_DOUBLE_EQ(ca.width.mean, 2.);
    ASSERT_TRUE(ca.width.standard_deviation);
    EXPECT_DOUBLE_EQ(*ca.width.standard_deviation, 1.);

    using namespace core::features;
    const auto scales = PrepareJointSignalStatistics(ExtractAcceptedJointSignal(joint)).statistics;
    const auto a = IntegrateModelSignal(12., 3., -2.);
    const auto b = IntegrateModelSignal(3., 2., .5);
    const auto c = IntegrateModelSignal(6., 1., 0.);
    const double mean = (*a.integrated_magnitude.value + *b.integrated_magnitude.value +
        *c.integrated_magnitude.value) / (3. * *scales.median_magnitude);
    EXPECT_DOUBLE_EQ(ca.signal[0].mean, mean);
    EXPECT_NE(ca.signal[0].mean, *IntegrateModelSignal(7., 2., -.5).integrated_magnitude.value /
        *scales.median_magnitude);
    EXPECT_DOUBLE_EQ(ca.signal[1].mean, ca.width.mean / *scales.median_width);
    ASSERT_TRUE(ca.signal[1].standard_deviation);
    EXPECT_DOUBLE_EQ(*ca.signal[1].standard_deviation, *ca.width.standard_deviation / *scales.median_width);
    EXPECT_NEAR(ca.signal[2].mean, (*a.integral_fraction.value + *b.integral_fraction.value) / 3., 1.e-15);

#ifdef HAVE_ROOT
    gROOT->SetBatch(kTRUE);
    command_test::ScopedTempDir output("collective_plots");
    auto simulation = model;
    simulation.SetKeyTag("simulation");
    simulation.ApplySimulationMetadata(.4);
    for (const core::ReferenceModelGroupMap & refs : std::vector<core::ReferenceModelGroupMap>{
        {}, {{"sim", {&simulation}}}, {{"sim", {&simulation}}, {"other", {&model}}}})
    {
        const auto folder = output.path() / std::to_string(refs.size());
        std::filesystem::create_directories(folder);
        core::PaintCollective({&model}, refs, folder.string());
        EXPECT_EQ(CountPdfPages(folder / "collective_group_signal_to_fsc_comparison.pdf"), 1);
        EXPECT_EQ(CountPdfPages(folder / "collective_group_signal_to_width_comparison.pdf"), 1);
        EXPECT_EQ(CountPdfPages(folder / "collective_width_to_fsc_correlation.pdf"), 1);
    }
#endif
}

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
    EXPECT_EQ(data.points[0].width, 3.);
    EXPECT_EQ(data.points[1].width, 2.);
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
    const auto signal_only = CollectMainChainGroupPlotPoints(model, false);
    ASSERT_EQ(signal_only.points.size(), data.points.size());
    for (std::size_t i = 0; i < data.points.size(); ++i)
    {
        EXPECT_EQ(signal_only.points[i].signal, data.points[i].signal);
        EXPECT_EQ(signal_only.points[i].width, data.points[i].width);
        EXPECT_FALSE(signal_only.points[i].geometry);
    }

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

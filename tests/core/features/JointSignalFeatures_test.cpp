#include "core/features/JointSignalFeatures.hpp"
#include "core/painter/detail/SignalPlotData.hpp"

#include <rhbm_gem/core/PainterFunctions.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisEditor.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <limits>

#ifdef HAVE_ROOT
#include "support/CommandTestHelpers.hpp"
#include <TROOT.h>
#include <fstream>
#endif

namespace rhbm_gem::core::features {
namespace {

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

TEST(JointSignalFeatures, PreservesSignedSignalAndDistinguishesZeroAndUnderflow)
{
    using Boundary = joint_component::WidthBoundaryStatus;
    const auto response = IntegrateAcceptedJointSignal({4., 1., -2., FittingRole::OutputTarget, Boundary::LowerBound});
    ASSERT_TRUE(response.integrated_magnitude.value);
    ASSERT_TRUE(response.integral_fraction.value);
    EXPECT_GT(*response.integrated_magnitude.value, 0.);
    EXPECT_LT(*response.integral_fraction.value, 0.);
    const auto empty = IntegrateAcceptedJointSignal({0., 1., 0., FittingRole::BufferTarget, Boundary::UpperBound});
    EXPECT_EQ(empty.integrated_magnitude.value, 0.);
    EXPECT_EQ(empty.integral_fraction.status, RatioStatus::ZeroDenominator);
    EXPECT_EQ(SignalRatio(std::numeric_limits<double>::denorm_min(), 4.).status, RatioStatus::Underflow);
    EXPECT_EQ(NonnegativeSignalMedian({0., 2., 3., 4.}), 2.5);
}

TEST(JointSignalFeatures, NormalizesAcceptedOutputAndBufferIncludingWidthBounds)
{
    using Boundary = joint_component::WidthBoundaryStatus;
    constexpr auto passed = JointCheckStatus::Passed;
    JointAnalysisResult joint;
    joint.atom_ids = {"12", "13", "14", "15"};
    joint.selection_domain.emplace();
    joint.selection_domain->output_indices = {0, 2};
    joint.selection_domain->buffer_indices = {1};
    joint.fitting_to_original_contributors = {0, 1, 2};
    joint.initialization.valid = joint.search_completed = true;
    joint.runtime_convergence = joint.target_runtime_convergence = passed;
    joint.target_evidence.emplace();
    joint.evidence = {
        {"global-width-calibration", passed, JointEvidenceScope::AssembledGlobal, 1., 4., {}},
        {"global-width-lower-bound", passed, JointEvidenceScope::AssembledGlobal, 4., 1., {}}
    };
    auto & component = joint.components.emplace_back();
    component.runtime_convergence = component.target_runtime_convergence = passed;
    component.atoms = {0, 1, 2};
    component.state.emplace();
    component.state->ac = {0., -4., 2., 0., 8., 6.};
    component.state->tau = {1., 2., 4.};
    component.state->log_tau = {0., std::log(2.), std::log(4.)};
    joint.assembled_state = component.state;
    for (const auto index : component.atoms)
    {
        JointAtomPointValidation point;
        point.atom = index;
        point.component_convergence = point.parameter_validity = passed;
        joint.target_evidence->point_atoms.push_back(std::move(point));
    }

    const auto run = ExtractAcceptedJointSignal(joint);
    ASSERT_TRUE(run.complete);
    EXPECT_EQ(run.fixed_halos, 1u);
    const auto prepared = PrepareJointSignalStatistics(run);
    EXPECT_EQ(prepared.statistics.accepted_output, 2u);
    EXPECT_EQ(prepared.statistics.accepted_buffer, 1u);
    EXPECT_EQ(prepared.statistics.lower_bound, 1u);
    EXPECT_EQ(prepared.statistics.upper_bound, 1u);
    EXPECT_EQ(run.points.at(12).boundary, Boundary::LowerBound);
    EXPECT_EQ(run.points.at(14).boundary, Boundary::UpperBound);
    EXPECT_EQ(prepared.statistics.median_amplitude, 2.);
    EXPECT_EQ(prepared.statistics.median_width, 2.);
    ASSERT_TRUE(prepared.statistics.median_magnitude);
    const auto low = NormalizeJointSignal(12, run, prepared);
    EXPECT_EQ(low.amplitude.value, 0.);
    EXPECT_EQ(low.width.value, 0.5);
    EXPECT_EQ(low.charge.value, -8.);
    EXPECT_EQ(low.magnitude.value, *prepared.responses.at(12).integrated_magnitude.value /
        *prepared.statistics.median_magnitude);
    EXPECT_EQ(low.integral_fraction.value, -1.);
    const auto model_signal = IntegrateModelSignal(0., 1., -4.);
    const auto normalized_model = NormalizeModelSignal(0., 1., -4., model_signal, prepared.statistics);
    EXPECT_EQ(normalized_model.magnitude.value, low.magnitude.value);
    EXPECT_EQ(normalized_model.width.value, low.width.value);
    EXPECT_EQ(normalized_model.integral_fraction.value, low.integral_fraction.value);
    const auto high = NormalizeJointSignal(14, run, prepared);
    EXPECT_EQ(high.amplitude.value, 4.);
    EXPECT_EQ(high.charge.value, 12.);
    EXPECT_EQ(NormalizeJointSignal(13, run, prepared).integral_fraction.value, 0.);
    EXPECT_EQ(NormalizeJointSignal(15, run, prepared).magnitude.status, RatioStatus::MissingPoint);

    joint.target_evidence->point_atoms.pop_back();
    const auto incomplete = ExtractAcceptedJointSignal(joint);
    EXPECT_TRUE(incomplete.structurally_valid);
    ASSERT_FALSE(incomplete.complete);
    const auto partial = PrepareJointSignalStatistics(incomplete);
    EXPECT_FALSE(partial.statistics.median_amplitude);
    EXPECT_FALSE(partial.statistics.median_width);
    EXPECT_FALSE(partial.statistics.median_magnitude);
    const auto individual = NormalizeJointSignal(12, incomplete, partial);
    EXPECT_FALSE(individual.width.value);
    EXPECT_EQ(individual.integral_fraction.value, -1.);
}

TEST(JointSignalFeatures, SignalPainterUsesJointOnlyPointsAndSelectionIndependentScales)
{
    constexpr auto passed = JointCheckStatus::Passed;
    JointAnalysisResult joint;
    joint.metadata.simulation = true;
    joint.atom_ids = {"1", "2", "3", "4"};
    auto & domain = joint.selection_domain.emplace();
    domain.output_indices = {0, 2};
    domain.buffer_indices = {1};
    domain.contributor_policy = BufferExpansionContributorPolicy;
    domain.buffer_expansion = JointBufferExpansionProvenance{1, 1, 0, 2, 1, 0, 1};
    joint.fitting_to_original_contributors = {0, 1, 2};
    joint.initialization.valid = joint.search_completed = true;
    joint.runtime_convergence = joint.target_runtime_convergence = passed;
    joint.evidence = {
        {"global-width-calibration", passed, JointEvidenceScope::AssembledGlobal, 1., 4., {}},
        {"global-width-lower-bound", passed, JointEvidenceScope::AssembledGlobal, 4., 1., {}}
    };
    auto & component = joint.components.emplace_back();
    component.runtime_convergence = component.target_runtime_convergence = passed;
    component.atoms = {0, 1, 2};
    auto & state = component.state.emplace();
    state.ac = {0., -4., 2., 0., 8., 6.};
    state.tau = {1., 2., 4.};
    state.log_tau = {0., std::log(2.), std::log(4.)};
    joint.assembled_state = state;
    auto & evidence = component.target_evidence.emplace();
    std::vector<std::unique_ptr<AtomObject>> atoms;
    for (int serial = 1; serial <= 6; ++serial)
    {
        auto & atom = atoms.emplace_back(std::make_unique<AtomObject>());
        atom->SetSerialID(serial);
        atom->SetChainID(serial < 3 ? "A" : "B");
        atom->SetSequenceID(serial);
        atom->SetResidue(serial == 3 ? Residue::GLY : Residue::ALA);
        atom->SetElement(serial == 3 ? Element::OXYGEN : Element::CARBON);
        atom->SetSpot(serial == 3 ? Spot::O : Spot::CA);
        atom->SetPosition(serial, 0., serial);
        if (serial == 5)
        {
            atom->SetElement(Element::SULFUR);
            atom->SetPosition(3., 0., 4.75);
        }
        if (serial == 6)
        {
            atom->SetElement(Element::HYDROGEN);
            atom->SetPosition(3.1, 0., 3.);
        }
        if (serial <= 3)
        {
            auto & point = evidence.point_atoms.emplace_back();
            point.atom = static_cast<std::size_t>(serial - 1);
            point.component_convergence = point.parameter_validity = passed;
        }
    }
    joint.target_evidence = evidence;
    ModelObject model{std::move(atoms)};
    model.SetPdbID("signal_test");
    model.SelectAllAtoms();
    model.EditAnalysis().ApplyJointResult(joint, "synthetic-run");
    ASSERT_FALSE(model.GetAnalysisView().HasGroupedAnalysisData());

    const auto raw = painter_internal::CollectJointParameterPlotPoints(model);
    ASSERT_EQ(raw.size(), 2u);
    EXPECT_EQ(raw[0].values, (std::array{0., 1., -4.}));
    EXPECT_EQ(raw[1].values, (std::array{8., 4., 6.}));
    const auto all = painter_internal::CollectNormalizedSignalPlotPoints(model);
    ASSERT_EQ(all.size(), 2u);
    EXPECT_EQ(all[0].atom->GetSerialID(), 1);
    EXPECT_EQ(all[1].atom->GetSerialID(), 3);
    EXPECT_EQ(all[0].values[1], 0.5);
    EXPECT_EQ(all[1].values[1], 2.);
    EXPECT_EQ(all[0].values[2], -1.);
    const auto run = ExtractAcceptedJointSignal(joint);
    const auto expected = NormalizeJointSignal(3, run, PrepareJointSignalStatistics(run));
    EXPECT_EQ(all[1].values, (std::array{*expected.magnitude.value, *expected.width.value, *expected.integral_fraction.value}));
    const auto geometry = painter_internal::CollectGeometryPlotPoints(model);
    ASSERT_EQ(geometry.size(), 2u);
    EXPECT_EQ(geometry[0].atom, all[0].atom);
    EXPECT_EQ(geometry[1].atom, all[1].atom);
    EXPECT_DOUBLE_EQ(geometry[0].values[0], std::sqrt(2.) / 2.);
    EXPECT_DOUBLE_EQ(geometry[1].values[0], (2. * std::sqrt(2.) + 1.75) / 2.);
    EXPECT_DOUBLE_EQ(geometry[1].values[1], std::sqrt(2.));
    for (auto selection : std::array<bool (*)(const AtomObject &), 3>{
        [](const auto & atom) { return atom.GetChainID() == "B"; },
        [](const auto & atom) { return atom.GetResidue() == Residue::GLY; },
        [](const auto & atom) { return atom.GetElement() == Element::OXYGEN; }})
    {
        model.SelectAtoms(selection);
        const auto selected = painter_internal::CollectNormalizedSignalPlotPoints(model);
        ASSERT_EQ(selected.size(), 1u);
        EXPECT_EQ(selected[0].atom, all[1].atom);
        EXPECT_EQ(selected[0].values, all[1].values);
        const auto selected_geometry = painter_internal::CollectGeometryPlotPoints(model);
        ASSERT_EQ(selected_geometry.size(), 1u);
        EXPECT_EQ(selected_geometry[0].atom, geometry[1].atom);
        EXPECT_EQ(selected_geometry[0].values, geometry[1].values);
    }

    model.SelectAllAtoms();
#ifdef HAVE_ROOT
    gROOT->SetBatch(kTRUE);
    command_test::ScopedTempDir output("signal_painter");
    EXPECT_THROW(PaintGaus({&model}, output.path().string()), std::runtime_error);
    ASSERT_NO_THROW(PaintSignal({&model}, output.path().string()));
    const std::map<std::string, int> pages{
        {"atom_position_", 1}, {"gaus_scatter_", 3}, {"average_qscore_to_sequence_summary_", 2},
        {"local_gaus_to_sequence_amino_acid_main_chain_", 2},
        {"local_signal_to_sequence_amino_acid_main_chain_", 2}, {"signal_scatter_", 4}};
    EXPECT_EQ(command_test::CountFilesWithExtension(output.path(), ".pdf"), pages.size());
    for (const auto & [prefix, count] : pages)
    {
        SCOPED_TRACE(prefix);
        EXPECT_EQ(CountPdfPages(output.path() / (prefix + "signal_test.pdf")), count);
    }
#endif

    state.ac[1] = 0.;
    joint.assembled_state = state;
    model.EditAnalysis().ApplyJointResult(joint, "zero-signal-run");
    const auto valid = painter_internal::CollectNormalizedSignalPlotPoints(model);
    ASSERT_EQ(valid.size(), 1u);
    EXPECT_EQ(valid[0].atom->GetSerialID(), 3);
    EXPECT_EQ(painter_internal::CollectJointParameterPlotPoints(model).size(), 2u);

    model.SelectAtoms([](const auto & atom) { return atom.GetChainID() == "A"; });
    EXPECT_TRUE(painter_internal::CollectNormalizedSignalPlotPoints(model).empty());
    const auto geometry_only = painter_internal::CollectGeometryPlotPoints(model);
    ASSERT_EQ(geometry_only.size(), 1u);
    EXPECT_EQ(geometry_only[0].values, geometry[0].values);
#ifdef HAVE_ROOT
    command_test::ScopedTempDir geometry_output("signal_painter_geometry_only");
    ASSERT_NO_THROW(PaintSignal({&model}, geometry_output.path().string()));
    EXPECT_EQ(CountPdfPages(geometry_output.path() / "signal_scatter_signal_test.pdf"), 1);
    EXPECT_FALSE(std::filesystem::exists(geometry_output.path() / "local_signal_to_sequence_amino_acid_main_chain_signal_test.pdf"));
#endif

    model.FindAtomPtr(1)->SetPosition(std::numeric_limits<double>::quiet_NaN(), 0., 1.);
    state.ac[1] = -4.;
    joint.assembled_state = state;
    model.EditAnalysis().ApplyJointResult(joint, "missing-geometry-run");
    ASSERT_EQ(painter_internal::CollectNormalizedSignalPlotPoints(model).size(), 1u);
    EXPECT_TRUE(painter_internal::CollectGeometryPlotPoints(model).empty());
}

TEST(JointSignalFeatures, KeepsPerColumnAvailabilityWithZeroOrUnrepresentableScales)
{
    using Boundary = joint_component::WidthBoundaryStatus;
    constexpr auto maximum = std::numeric_limits<double>::max();
    constexpr auto minimum = std::numeric_limits<double>::denorm_min();
    EXPECT_EQ(GlobalChargeRatio(maximum, 2., maximum).value, 4.);
    EXPECT_EQ(GlobalChargeRatio(maximum, 2., 1.).status, RatioStatus::Overflow);
    EXPECT_EQ(GlobalChargeRatio(minimum, 0.25, 1.).status, RatioStatus::Underflow);
    EXPECT_EQ(GlobalChargeRatio(1., 2., 0.).status, RatioStatus::ZeroDenominator);
    EXPECT_EQ(GlobalChargeRatio(1., 0., 2.).status, RatioStatus::InvalidDenominator);
    EXPECT_EQ(GlobalChargeRatio(std::numeric_limits<double>::infinity(), 2., 1.).status,
        RatioStatus::InvalidNumerator);

    AcceptedJointSignal run;
    run.complete = true;
    run.points.emplace(1, AcceptedSignalPoint{0., 1., -1., FittingRole::OutputTarget, Boundary::Interior});
    auto prepared = PrepareJointSignalStatistics(run);
    auto features = NormalizeJointSignal(1, run, prepared);
    EXPECT_EQ(features.amplitude.status, RatioStatus::ZeroDenominator);
    EXPECT_EQ(features.charge.status, RatioStatus::ZeroDenominator);
    EXPECT_EQ(features.width.value, 1.);
    EXPECT_EQ(features.magnitude.value, 1.);
    EXPECT_EQ(features.integral_fraction.value, -1.);

    run.points.at(1).charge = 0.;
    prepared = PrepareJointSignalStatistics(run);
    features = NormalizeJointSignal(1, run, prepared);
    EXPECT_EQ(features.magnitude.status, RatioStatus::ZeroDenominator);
    EXPECT_EQ(features.integral_fraction.status, RatioStatus::ZeroDenominator);

    run.points.at(1).charge = maximum;
    prepared = PrepareJointSignalStatistics(run);
    features = NormalizeJointSignal(1, run, prepared);
    EXPECT_FALSE(prepared.statistics.median_magnitude);
    EXPECT_EQ(features.width.value, 1.);
    EXPECT_EQ(features.magnitude.status, RatioStatus::InvalidNumerator);
}

} // namespace
} // namespace rhbm_gem::core::features

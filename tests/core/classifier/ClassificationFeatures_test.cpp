#include "core/classifier/ClassificationFeatures.hpp"
#include "core/classifier/ClassificationSignal.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <limits>

namespace rhbm_gem::core::classifier {
namespace {

TEST(ClassificationFeatures, UsesFullFiniteNonHydrogenContextAndStableScope)
{
    std::vector<std::unique_ptr<AtomObject>> atoms;
    const auto add = [&](int serial, Element element, double x) {
        auto atom = std::make_unique<AtomObject>();
        atom->SetSerialID(serial);
        atom->SetElement(element);
        atom->SetPosition(x, 0., 0.);
        atoms.push_back(std::move(atom));
    };
    add(4, Element::CARBON, 0.);
    add(3, Element::NITROGEN, 2.);
    add(2, Element::OXYGEN, 1.);
    add(1, Element::HYDROGEN, .25);
    ModelObject model(std::move(atoms));
    model.SelectAtoms([](const auto & atom) { return atom.GetSerialID() >= 3; });
    const std::array requested{4, 3};
    const auto data = PrepareClassificationFeatures(model, requested);
    ASSERT_EQ(data.targets.size(), 2u);
    EXPECT_EQ(data.targets[0].serial, 3);
    EXPECT_EQ(data.targets[1].serial, 4);
    EXPECT_EQ(data.targets[1].geometry, (std::array{3., 1.}));
    EXPECT_FALSE(data.targets[1].own_signal);
    EXPECT_EQ(data.targets[1].signal_unavailable_reason, "missing-point");
    EXPECT_THROW(PrepareClassificationFeatures(model, std::array{2}), std::invalid_argument);
    EXPECT_THROW(PrepareClassificationFeatures(model, std::array{4, 4}), std::invalid_argument);
}

TEST(ClassificationFeatures, PreservesSignedSignalAndDistinguishesZeroAndUnderflow)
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

TEST(ClassificationFeatures, NormalizesAcceptedOutputAndBufferIncludingWidthBounds)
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

TEST(ClassificationFeatures, KeepsPerColumnAvailabilityWithZeroOrUnrepresentableScales)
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
} // namespace rhbm_gem::core::classifier

#include "../../../resources/tools/developer/DerivedSignalStudy.hpp"
#include "../../../resources/tools/developer/KnnNeighborhoodStudy.hpp"

#include <gtest/gtest.h>

namespace rhbm_gem::core::classifier::study {
namespace {

TEST(DerivedSignalStudy, SignedRatioAndRepresentability)
{
    EXPECT_DOUBLE_EQ(*SignalRatio(.8, 4.).value, .2);
    EXPECT_DOUBLE_EQ(*SignalRatio(1.6, 8.).value, .2);
    EXPECT_DOUBLE_EQ(*SignalRatio(-.8, 4.).value, -.2);
    EXPECT_EQ(SignalRatio(0., 4.).value, 0.);
    EXPECT_EQ(SignalRatio(0., 0.).status, RatioStatus::ZeroDenominator);
    EXPECT_EQ(SignalRatio(0., -1.).status, RatioStatus::InvalidDenominator);
    EXPECT_EQ(SignalRatio(1., INFINITY).status, RatioStatus::InvalidDenominator);
    EXPECT_EQ(SignalRatio(NAN, 1.).status, RatioStatus::InvalidNumerator);
    constexpr auto tiny = std::numeric_limits<double>::denorm_min();
    constexpr auto big = std::numeric_limits<double>::max();
    EXPECT_EQ(SignalRatio(tiny, tiny).value, 1.);
    EXPECT_EQ(SignalRatio(1., tiny).status, RatioStatus::Overflow);
    EXPECT_EQ(SignalRatio(tiny, big).status, RatioStatus::Underflow);
    EXPECT_EQ(SignalRatio(big, big).value, 1.);
    EXPECT_EQ(SignalRatio(tiny, 1.).value, tiny);
}

TEST(DerivedSignalStudy, StableWidthMedianAndNonMultiplicativeBlur)
{
    constexpr auto big = std::numeric_limits<double>::max();
    EXPECT_EQ(AcceptedWidthMedian({big, big}), big);
    EXPECT_EQ(AcceptedWidthMedian({NAN, INFINITY, 0., -1.}), std::nullopt);
    EXPECT_EQ(AcceptedWidthMedian({NAN, .5}), .5);
    EXPECT_EQ(AcceptedWidthMedian({1., 4., 2., 3.}), 2.5);
    EXPECT_EQ(AcceptedWidthMedian({3., 4., 2., 1.}), 2.5);
    const auto median = AcceptedWidthMedian({.4, .5, .6, .8, 1.});
    const auto scaled = AcceptedWidthMedian({.8, 1., 1.2, 1.6, 2.});
    EXPECT_EQ(median, .6);
    EXPECT_EQ(scaled, 1.2);
    EXPECT_DOUBLE_EQ(*SignalRatio(.4, *median).value, *SignalRatio(.8, *scaled).value);
    EXPECT_NE(*SignalRatio(.4, *median).value, std::hypot(.4, .45) / std::hypot(.6, .45));
}

JointAnalysisResult TestRun(double scale)
{
    const auto pass = JointCheckStatus::Passed;
    const auto global = JointEvidenceScope::AssembledGlobal;
    JointAnalysisResult joint;
    joint.initialization.valid = joint.search_completed = true;
    joint.runtime_convergence = joint.target_runtime_convergence = pass;
    joint.atom_ids = {"12", "13", "14", "15"};
    joint.selection_domain.emplace();
    joint.selection_domain->output_indices = {0, 2};
    joint.selection_domain->buffer_indices = {1};
    joint.fitting_to_original_contributors = {0, 1, 2};
    joint.target_evidence.emplace();
    for (const auto atom : joint.fitting_to_original_contributors)
    {
        auto & point = joint.target_evidence->point_atoms.emplace_back();
        point.atom = atom;
        point.component_convergence = point.parameter_validity = pass;
        point.local_conditioning = atom == 2 ? "Adequate" : "Warning";
    }
    joint.assembled_state.emplace();
    joint.assembled_state->ac = {0., 1., 2., -1., 4., .8};
    for (const auto width : {1., 8., 2.})
    {
        joint.assembled_state->tau.push_back(width * scale);
        joint.assembled_state->log_tau.push_back(std::log(width * scale));
    }
    auto & component = joint.components.emplace_back();
    component.atoms = joint.fitting_to_original_contributors;
    component.state = joint.assembled_state;
    component.runtime_convergence = component.target_runtime_convergence = pass;
    joint.evidence = {{"global-width-calibration", pass, global, 2. * scale, 8. * scale, {}},
        {"global-width-lower-bound", pass, global, 4. * scale, 1. * scale, {}}};
    joint.contributor_reconstruction.emplace();
    joint.contributor_reconstruction->joint_run_id = scale == 1. ? "run-1" : "run-2";
    return joint;
}

TEST(DerivedSignalStudy, AcceptedPopulationIsRunLocalAndKeepsBoundaries)
{
    auto input = TestRun(1.);
    const auto run = ExtractJointSignal(input);
    ASSERT_TRUE(run.complete);
    EXPECT_EQ(run.run_id, "run-1");
    EXPECT_EQ(run.outputs, 2u);
    EXPECT_EQ(run.buffers, 1u);
    EXPECT_EQ(run.fixed_halos, 1u);
    EXPECT_EQ(run.median, 2.);
    EXPECT_EQ(run.output_median, 1.5);
    EXPECT_EQ(run.interior_median, 2.);
    EXPECT_EQ(run.adequate_median, 2.);
    EXPECT_EQ(run.points.at(12).boundary, joint_component::WidthBoundaryStatus::LowerBound);
    EXPECT_EQ(run.points.at(13).boundary, joint_component::WidthBoundaryStatus::UpperBound);
    EXPECT_EQ(run.points.at(13).role, FittingRole::BufferTarget);
    EXPECT_FALSE(run.points.contains(15));
    EXPECT_EQ(ExtractDerivedSignal(run, 12).charge_to_amplitude.status, RatioStatus::ZeroDenominator);
    EXPECT_EQ(ExtractDerivedSignal(run, 13).charge_to_amplitude.value, -.5);
    EXPECT_EQ(ExtractDerivedSignal(run, 15).relative_width.status, RatioStatus::MissingPoint);
    const auto separate = ExtractJointSignal(TestRun(2.));
    EXPECT_EQ(separate.median, 4.);
    EXPECT_EQ(ExtractDerivedSignal(separate, 13).relative_width.value, 4.);
    EXPECT_EQ(input.assembled_state->ac, (std::vector{0., 1., 2., -1., 4., .8}));
    input.atom_ids[1] = input.atom_ids[0];
    EXPECT_FALSE(ExtractJointSignal(input).median);
    input.search_completed = false;
    EXPECT_TRUE(ExtractJointSignal(input).points.empty());
}

TEST(DerivedSignalStudy, PackedLayoutMissingnessAndTrainingOnlyScaling)
{
    const std::array records{
        DerivedSignalRecord{AcceptedSignalPoint{4., 1., 2., FittingRole::OutputTarget,
            joint_component::WidthBoundaryStatus::Interior, "Adequate"}, SignalRatio(2., 4.), SignalRatio(1., 2.)},
        DerivedSignalRecord{AcceptedSignalPoint{4., 2., -4., FittingRole::OutputTarget,
            joint_component::WidthBoundaryStatus::Interior, "Adequate"}, SignalRatio(-4., 4.), SignalRatio(2., 2.)},
        DerivedSignalRecord{AcceptedSignalPoint{1., 4., 100., FittingRole::OutputTarget,
            joint_component::WidthBoundaryStatus::Interior, "Adequate"}, SignalRatio(100., 1.), SignalRatio(4., 2.)},
        DerivedSignalRecord{}};
    ClassificationDataset data;
    data.population = ClassificationDataset::Population::ReferenceFeatures;
    data.samples.resize(records.size());
    data.samples[0].element = Element::CARBON;
    data.samples[1].element = Element::NITROGEN;
    data.research = SignalFeatureRows(records, kSignalLayouts[6], true);
    EXPECT_EQ(data.research->names[1], "joint charge-to-amplitude ratio");
    EXPECT_EQ(data.research->names[2], "joint width relative to global joint median");
    EXPECT_FALSE(CompleteFeatures(data, 3));
    const std::array training{std::size_t{0}, std::size_t{1}};
    const std::array classes{Element::CARBON, Element::NITROGEN};
    const auto fit = PrepareFoldTraining(data, training, classes);
    ASSERT_TRUE(fit.failure.empty()) << fit.failure;
    EXPECT_EQ(fit.scaler.dimensions, 2u);
    EXPECT_FALSE(fit.scaler.columns[0].active);
    EXPECT_EQ(fit.transformation.columns[1].scale, .75);
    EXPECT_EQ(fit.transformation.columns[2].function, NonlinearFunction::Identity);
    const auto query = PrepareFoldQueries(data, std::array{std::size_t{2}, std::size_t{3}}, fit.scaler, fit.transformation);
    EXPECT_TRUE(query[0].features);
    EXPECT_FALSE(query[1].features);
    data.samples[2].element = Element::NITROGEN;
    const auto relabeled = PrepareFoldQueries(data, std::array{std::size_t{2}}, fit.scaler, fit.transformation);
    EXPECT_EQ(query[0].features, relabeled[0].features);
}

} // namespace
} // namespace rhbm_gem::core::classifier::study

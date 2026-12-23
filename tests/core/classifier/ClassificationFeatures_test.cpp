#include "core/classifier/ClassificationFeatures.hpp"
#include "core/features/LocalGeometry.hpp"
#include "core/estimator/joint_component/OriginalJointGrid.hpp"
#include "core/features/RobustShellContrast.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/JointAnalysisResult.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/hrl/GaussianEstimationTypes.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <limits>

namespace rhbm_gem::core::classifier {
namespace {

TEST(ClassificationFeatures, UsesSignedOriginalShellValuesOncePerGridIndex)
{
    JointAnalysisResult joint;
    joint.metadata.grid_size = {9, 1, 1};
    joint.metadata.grid_spacing = {.5, 1., 1.};
    joint.metadata.origin = {0., 0., 0.};
    // At x = 0 include indices 3,4. At x = .5 include indices 4,5.
    joint.row_ids = {"0", "1", "2", "3", "4", "5"};
    joint.original_observations = {50., 50., 50., -8., -6., 12.};
    joint.fitting_to_original_rows = {0, 2, 3}; // The shell needs excluded Original rows 4 and 5.
    const std::array output{
        features::OriginalShell{1, {0., 0., 0.}}, features::OriginalShell{2, {.5, 0., 0.}}};
    const features::RobustShellContrast shells(joint, output);
    EXPECT_EQ(shells.UnionMedian(), -6.);
    EXPECT_EQ(shells.UnionMad(), 2.);
    std::string reason;
    EXPECT_EQ(shells.ForAtom(1, reason), -1. / (1.4826 * 2.));
    EXPECT_EQ(shells.ForAtom(2, reason), 9. / (1.4826 * 2.));
    EXPECT_TRUE(reason.empty());

    joint.original_observations = {50., 50., 50., -4., 0., 36.};
    const features::RobustShellContrast scaled(joint, output);
    EXPECT_EQ(scaled.UnionMedian(), 0.);
    EXPECT_EQ(scaled.ForAtom(1, reason), shells.ForAtom(1, reason));
    EXPECT_EQ(scaled.ForAtom(2, reason), shells.ForAtom(2, reason));
    joint.original_observations.assign(6, 1.);
    EXPECT_FALSE(features::RobustShellContrast(joint, output).ForAtom(1, reason));
    EXPECT_EQ(reason, "invalid-output-mad");
    joint.row_ids[4] = "5";
    EXPECT_THROW(features::RobustShellContrast(joint, output), std::invalid_argument);
    joint.row_ids.erase(joint.row_ids.begin() + 4);
    EXPECT_THROW(features::RobustShellContrast(joint, output), std::invalid_argument);
    joint.original_observations.pop_back();
    EXPECT_THROW(features::RobustShellContrast(joint, output), std::invalid_argument);
}

TEST(ClassificationFeatures, CollectsOriginalRowsInOrderWithJointGridArithmetic)
{
    JointAnalysisResult joint;
    joint.metadata.grid_size = {8, 3, 4};
    joint.metadata.grid_spacing = {.7, 5., 6.};
    joint.metadata.origin = {-1.1, -5., -12.};
    joint.row_ids = {"0", "56", "57", "58", "59", "60", "61", "62", "63"};
    joint.original_observations = {1., 1., 2., 3., 4., 5., 6., 7., 8.};
    const auto samples = detail::OriginalJointGrid(joint).Collect({1., 0., 0.});
    ASSERT_EQ(samples.size(), 5u);
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        const auto & obs = samples[i];
        EXPECT_EQ(obs.original_row_index, i + 2);
        EXPECT_EQ(obs.global_grid_index, i + 57);
        EXPECT_EQ(obs.map_value, joint.original_observations.at(i + 2));
        const auto x = std::fma(double(i + 1), .7, -1.1);
        EXPECT_EQ(obs.position, (std::array{x, 0., 0.}));
        EXPECT_EQ(obs.squared_distance, (x - 1.) * (x - 1.));
    }
}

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
    add(5, Element::SULFUR, std::numeric_limits<double>::quiet_NaN());
    add(6, Element::CARBON, 8.);
    add(7, Element::CARBON, -4.);
    ModelObject model(std::move(atoms));
    model.SelectAtoms([](const auto & atom) { return atom.GetSerialID() >= 3; });
    const std::array requested{4, 6, 5, 3};
    const auto data = PrepareClassificationFeatures(model, requested);
    ASSERT_EQ(data.targets.size(), 4u);
    EXPECT_EQ(data.targets[0].serial, 3);
    EXPECT_EQ(data.targets[1].serial, 4);
    EXPECT_EQ(data.targets[1].geometry, (std::array{3., 3.75, 7. / 3., 1.5, 1.}));
    EXPECT_FALSE(data.targets[1].signal);
    EXPECT_EQ(data.targets[1].signal_unavailable_reason, "missing-point");
    EXPECT_FALSE(data.targets[2].geometry);
    EXPECT_EQ(data.targets[3].geometry, (std::array{0., 8.25, 7., 6.5, 0.}));
    EXPECT_THROW(PrepareClassificationFeatures(model, std::array{2}), std::invalid_argument);
    EXPECT_THROW(PrepareClassificationFeatures(model, std::array{4, 4}), std::invalid_argument);
}

TEST(ClassificationFeatures, RequiresFourOtherAtomsAndRejectsUndefinedDirections)
{
    for (const int count : {4, 5, 7})
    {
        std::vector<std::unique_ptr<AtomObject>> atoms;
        for (int i = 1; i <= count; ++i)
        {
            auto atom = std::make_unique<AtomObject>();
            atom->SetSerialID(i);
            atom->SetElement(Element::CARBON);
            atom->SetPosition(count == 4 ? i : 0., 0., 0.);
            atoms.push_back(std::move(atom));
        }
        ModelObject model(std::move(atoms));
        const features::LocalGeometryContext context(model);
        const auto & target = *model.FindAtomPtr(count);
        EXPECT_FALSE(context.FindClassificationGeometry(target));
        if (count >= 5) EXPECT_EQ(context.FindNormalized(target), (std::array{0., 0.}));
    }
}

TEST(ClassificationFeatures, WeightsAllDirectionsAroundThirdDistanceIncludingTies)
{
    const auto dispersion = [](double fifth_distance) {
        std::vector<std::unique_ptr<AtomObject>> atoms;
        const auto add = [&](double x, double y, double z) {
            auto atom = std::make_unique<AtomObject>();
            atom->SetSerialID(static_cast<int>(atoms.size()) + 1);
            atom->SetElement(Element::CARBON);
            atom->SetPosition(x, y, z);
            atoms.push_back(std::move(atom));
        };
        add(0., 0., 0.);
        add(3., 0., 0.);
        add(-3., 0., 0.);
        add(0., 3., 0.);
        add(0., -3., 0.);
        add(0., 0., fifth_distance);
        ModelObject model(std::move(atoms));
        const features::LocalGeometryContext context(model);
        return context.FindClassificationGeometry(*model.FindAtomPtr(1)).value().back();
    };
    // Two opposite pairs have cosine -1, all others have cosine 0.
    EXPECT_NEAR(dispersion(3.), .16, 1e-15);
    EXPECT_NEAR(dispersion(3.5), 2. / 9., 1e-15);
    EXPECT_NEAR(dispersion(5.), 2. / 9., 1e-15);
    const double weight = .5 * (1. - std::sqrt(.5));
    const double opposite = .5 / (1.5 + 2. * weight);
    EXPECT_NEAR(dispersion(3.25), opposite * (1. - opposite), 1e-15);
}

} // namespace
} // namespace rhbm_gem::core::classifier

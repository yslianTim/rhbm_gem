#include "core/classifier/ClassificationFeatures.hpp"
#include "core/features/LocalGeometry.hpp"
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
    JointAnalysisMetadata grid;
    grid.grid_size = {9, 1, 1};
    grid.grid_spacing = {.5, 1., 1.};
    grid.origin = {0., 0., 0.};
    PostFitPeelingResult first, second;
    // At x = 0 include indices 3,4. At x = .5 include indices 4,5.
    const std::array raw{50., 50., 50., -8., -6., 12.};
    for (std::size_t i = 0; i < raw.size(); ++i)
    {
        const double x = double(i) * .5;
        if (i < 5)
            first.samples.push_back({.observation = {.global_grid_index = i, .squared_distance = x * x, .map_value = raw[i]}});
        second.samples.push_back({.observation = {.global_grid_index = i,
            .squared_distance = (x - .5) * (x - .5), .map_value = raw[i]}});
    }
    const std::array output{
        features::OriginalShell{1, &first, {0., 0., 0.}}, features::OriginalShell{2, &second, {.5, 0., 0.}}};
    const features::RobustShellContrast shells(grid, output);
    EXPECT_EQ(shells.UnionMedian(), -6.);
    EXPECT_EQ(shells.UnionMad(), 2.);
    std::string reason;
    EXPECT_EQ(shells.ForAtom(1, reason), -1. / (1.4826 * 2.));
    EXPECT_EQ(shells.ForAtom(2, reason), 9. / (1.4826 * 2.));
    EXPECT_TRUE(reason.empty());

    second.samples[4].observation.map_value = 99.;
    EXPECT_FALSE(features::RobustShellContrast(grid, output).ForAtom(1, reason));
    EXPECT_EQ(reason, "conflicting-voxel-value");
    first.samples.erase(first.samples.begin());
    EXPECT_FALSE(features::RobustShellContrast(grid, output).ForAtom(1, reason));
    EXPECT_EQ(reason, "incomplete-grid");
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

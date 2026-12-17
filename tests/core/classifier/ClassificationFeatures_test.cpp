#include "core/classifier/ClassificationFeatures.hpp"
#include "core/features/LocalGeometry.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <gtest/gtest.h>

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
    EXPECT_EQ(data.targets[1].geometry, (std::array{3., 3.75, 7. / 3., 1.5}));
    EXPECT_FALSE(data.targets[1].own_signal);
    EXPECT_EQ(data.targets[1].signal_unavailable_reason, "missing-point");
    EXPECT_FALSE(data.targets[2].geometry);
    EXPECT_EQ(data.targets[3].geometry, (std::array{0., 8.25, 7., 6.5}));
    EXPECT_THROW(PrepareClassificationFeatures(model, std::array{2}), std::invalid_argument);
    EXPECT_THROW(PrepareClassificationFeatures(model, std::array{4, 4}), std::invalid_argument);
}

TEST(ClassificationFeatures, RequiresFourOtherAtomsAndRetainsCoincidentNeighbors)
{
    for (const int count : {4, 5, 7})
    {
        std::vector<std::unique_ptr<AtomObject>> atoms;
        for (int i = 1; i <= count; ++i)
        {
            auto atom = std::make_unique<AtomObject>();
            atom->SetSerialID(i);
            atom->SetElement(Element::CARBON);
            atom->SetPosition(0., 0., 0.);
            atoms.push_back(std::move(atom));
        }
        ModelObject model(std::move(atoms));
        const features::LocalGeometryContext context(model);
        const auto geometry = context.FindClassificationGeometry(*model.FindAtomPtr(count));
        if (count < 5)
            EXPECT_FALSE(geometry);
        else
            EXPECT_EQ(geometry, (std::array{0., 0., 0., 0.}));
    }
}

TEST(ClassificationFeatures, GeometryDecodesIdenticallyWithOrWithoutOwnSignal)
{
    const std::array raw{4.0928179957585975, 2.2265276189307805, 1.82, 1.43};
    const std::array signal{0.4301278736790587, 1.0726611183595278, -0.05139071765723284};
    auto plotted = raw;
    features::DecodeFeatureValues(plotted);
    plotted[0] = features::NormalizeNeighborDistanceSum(plotted[0]);
    const auto packed = DecodeElementFeatures(raw, signal);
    EXPECT_EQ(plotted, (std::array{packed[0], packed[1], packed[2], packed[3]}));
}

} // namespace
} // namespace rhbm_gem::core::classifier

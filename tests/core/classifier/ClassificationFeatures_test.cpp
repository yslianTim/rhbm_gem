#include "core/classifier/ClassificationFeatures.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <gtest/gtest.h>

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

} // namespace
} // namespace rhbm_gem::core::classifier

#include "core/classifier/ClassificationFeatures.hpp"
#include "core/classifier/ClassificationSignal.hpp"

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
    const auto response = IntegrateAcceptedJointSignal({4., 1., -2., FittingRole::OutputTarget, Boundary::LowerBound, {}});
    ASSERT_TRUE(response.integrated_magnitude.value);
    ASSERT_TRUE(response.integral_fraction.value);
    EXPECT_GT(*response.integrated_magnitude.value, 0.);
    EXPECT_LT(*response.integral_fraction.value, 0.);
    const auto empty = IntegrateAcceptedJointSignal({0., 1., 0., FittingRole::BufferTarget, Boundary::UpperBound, {}});
    EXPECT_EQ(empty.integrated_magnitude.value, 0.);
    EXPECT_EQ(empty.integral_fraction.status, RatioStatus::ZeroDenominator);
    EXPECT_EQ(SignalRatio(std::numeric_limits<double>::denorm_min(), 4.).status, RatioStatus::Underflow);
    EXPECT_EQ(NonnegativeSignalMedian({0., 2., 3., 4.}), 2.5);
}

} // namespace
} // namespace rhbm_gem::core::classifier

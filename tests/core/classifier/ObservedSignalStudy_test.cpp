#include "../../../resources/tools/developer/ObservedSignalStudy.hpp"

#include <gtest/gtest.h>

namespace rhbm_gem::core::classifier::study {

TEST(ObservedSignalStudy, ExactResponseAndCommonScale)
{
    std::array<PeelingSampleEstimate, 4> samples;
    const std::array<double, 4> squares{0., 1., 2.25, 4.};
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        samples[i].observation.squared_distance = squares[i];
        samples[i].response = joint_component::EvaluateKernel(squares[i], 1., 2.5).gaussian;
    }
    const auto paired = PairedTailFractions(samples, GaussianModel3D{1.,1.,0.});
    EXPECT_EQ(paired.candidates, (std::array<std::size_t, 2>{2,2}));
    EXPECT_EQ(paired.observed.value, paired.fitted.value);
    EXPECT_EQ(paired.difference.value, 0.);
    for (auto & sample : samples) *sample.response *= 2.;
    const auto scaled = PairedTailFractions(samples, GaussianModel3D{2.,1.,0.});
    EXPECT_EQ(scaled.observed.value, paired.observed.value);
    EXPECT_EQ(scaled.fitted.value, paired.fitted.value);
    EXPECT_EQ(scaled.difference.value, 0.);
}

TEST(ObservedSignalStudy, MissingSupportAndExtremeMagnitudes)
{
    std::array<PeelingSampleEstimate, 2> samples;
    samples[0].observation.squared_distance = 1.;
    samples[1].observation.squared_distance = 4.;
    const auto fit = GaussianModel3D{1.,1.,0.};
    const auto max = std::numeric_limits<double>::max();
    samples[0].response = -max;
    EXPECT_FALSE(PairedTailFractions(samples, fit).fitted.value);
    samples[1].response = max;
    EXPECT_EQ(PairedTailFractions(samples, fit).observed.value, .5);
    samples[1].response = std::numeric_limits<double>::denorm_min();
    EXPECT_EQ(PairedTailFractions(samples, fit).observed.status, RatioStatus::Underflow);
    samples[1].response = 0.;
    EXPECT_EQ(PairedTailFractions(samples, fit).observed.value, 0.);
    samples[0].response = 0.;
    EXPECT_EQ(PairedTailFractions(samples, fit).observed.status, RatioStatus::ZeroDenominator);
    samples[1].response = 1.;
    EXPECT_EQ(PairedTailFractions(samples, fit).observed.value, 1.);
    samples[1].observation.squared_distance = std::nextafter(4., 5.);
    EXPECT_FALSE(PairedTailFractions(samples, fit).difference.value);
}

} // namespace rhbm_gem::core::classifier::study

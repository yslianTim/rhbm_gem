#include "../../../resources/tools/developer/SignalStudy.hpp"
#include "core/classifier/GroupedValidation.hpp"

#include <gtest/gtest.h>
#include <numbers>

namespace rhbm_gem::core::classifier {
namespace {
using namespace study;

TEST(SignalStudyTest, MatchedCenterAndFiniteSupportHaveAnalyticValues)
{
    const SignalSite site{{0.,0.,0.},0,{3., .5, -.2}};
    const auto center = 3. * std::pow(2. * std::numbers::pi * .25, -1.5)
        - .2 * std::sqrt(2. / std::numbers::pi) / .5;
    EXPECT_DOUBLE_EQ(SignalValue(Response::Matched, site, 0.), center);
    EXPECT_DOUBLE_EQ(SignalValue(Response::Matched, site, .49),
        3. * std::pow(2. * std::numbers::pi * .25, -1.5) * std::exp(-.49 / .5)
        - .2 * std::erf(.7 / (.5 * std::sqrt(2.))) / .7);
    EXPECT_EQ(SignalValue(Response::Matched, site, 6.251), 0.);
    EXPECT_NE(SignalValue(Response::Matched, site, 6.25), 0.);
    EXPECT_FALSE(RelativeError(1., 0.));
    EXPECT_DOUBLE_EQ(*RelativeError(-1., -2.), .5);
}

TEST(SignalStudyTest, CounterfactualAssignmentsAreBalancedAndReproducible)
{
    const auto & negative = kSignalConditions.front();
    const auto positive = SignalCondition{"positive"};
    for (unsigned parent = 0; parent < kSignalParents; ++parent)
    {
        const auto initial = SignalSites(positive, parent, 0);
        std::array<std::array<unsigned,4>, kSignalSites> by_site{};
        for (unsigned rotation = 0; rotation < kSignalRotations; ++rotation)
        {
            const auto rows = SignalSites(positive, parent, rotation);
            const auto repeated = SignalSites(positive, parent, rotation);
            const auto negatives = SignalSites(negative, parent, rotation);
            const auto first_negative = SignalSites(negative, parent, 0);
            std::array<unsigned,4> balance{};
            for (std::size_t i = 0; i < rows.size(); ++i)
            {
                EXPECT_EQ(rows[i].position, initial[i].position);
                EXPECT_EQ(rows[i].position, repeated[i].position);
                EXPECT_EQ(rows[i].parameters, repeated[i].parameters);
                EXPECT_EQ(rows[i].label, repeated[i].label);
                EXPECT_EQ(negatives[i].parameters, first_negative[i].parameters);
                EXPECT_EQ(negatives[i].position, first_negative[i].position);
                EXPECT_EQ(std::lround((rows[i].parameters[0] - 7.2) / 2.5 + 1.5), rows[i].label);
                ++balance[rows[i].label];
                ++by_site[i][rows[i].label];
            }
            EXPECT_EQ(balance, (std::array<unsigned,4>{6,6,6,6}));
        }
        for (const auto & counts : by_site) EXPECT_EQ(counts, (std::array<unsigned,4>{1,1,1,1}));
    }
}

TEST(SignalStudyTest, NoiseGridAndMapScaleFollowTheRecordedContract)
{
    const auto clean = SignalCondition{"clean"};
    const auto sites = SignalSites(clean, 1, 2);
    const auto original = SignalMap(clean, sites, 1, 2);
    const auto doubled = SignalMap(SignalCondition{"double",1.8,.5,0.,2.}, sites, 1, 2);
    const auto noisy = SignalMap(SignalCondition{"noisy",1.8,.5,.05}, sites, 1, 2);
    const auto repeated = SignalMap(SignalCondition{"noisy",1.8,.5,.05}, sites, 1, 2);
    EXPECT_EQ(original.GetGridSpacing(), (std::array{.5,.5,.5}));
    double signal{}, error{};
    for (std::size_t i = 0; i < original.GetMapValueArraySize(); ++i)
    {
        const auto y = original.GetMapValue(i);
        EXPECT_EQ(doubled.GetMapValue(i), 2. * y);
        EXPECT_EQ(noisy.GetMapValue(i), repeated.GetMapValue(i));
        signal += y*y;
        const auto difference = noisy.GetMapValue(i) - y;
        error += difference*difference;
    }
    EXPECT_NEAR(std::sqrt(error/signal), .05, .001);
    const auto varying = SignalSites(SignalCondition{"width",1.8,.5,0.,1.,1,true}, 1, 2);
    for (const auto & site : varying)
    {
        EXPECT_GE(site.parameters[1], .55);
        EXPECT_LE(site.parameters[1], .85);
    }
}

TEST(SignalStudyTest, AllRotationsOfEachParentStayInOneGroup)
{
    ClassificationDataset data;
    for (unsigned parent = 0; parent < kSignalParents; ++parent)
        for (unsigned rotation = 0; rotation < kSignalRotations; ++rotation)
        {
            ClassificationSource source;
            source.validation_group = source.map_family = std::to_string(parent);
            source.model_key = std::to_string(parent) + "/" + std::to_string(rotation);
            ClassificationSample sample;
            sample.source_index = data.sources.size();
            data.sources.push_back(std::move(source));
            data.samples.push_back(std::move(sample));
        }
    const auto groups = BuildIndependentGroups(data);
    ASSERT_EQ(groups.size(), kSignalParents);
    for (const auto & group : groups)
    {
        EXPECT_EQ(group.samples.size(), kSignalRotations);
        for (const auto sample : group.samples)
            EXPECT_EQ(data.sources[data.samples[sample].source_index].validation_group, group.id);
    }
}
} // namespace
} // namespace rhbm_gem::core::classifier

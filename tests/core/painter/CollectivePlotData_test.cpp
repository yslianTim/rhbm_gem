#include "core/painter/detail/CollectivePlotData.hpp"

#include <rhbm_gem/data/object/ModelObject.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <limits>

namespace rhbm_gem::painter_internal {
namespace {

using enum CollectivePlot;

TEST(CollectivePlotData, UsesTheSameValidAminoAcidSupportForBothAxes)
{
    const auto inf = std::numeric_limits<double>::infinity();
    const std::vector<GroupPlotPoint> points{
        {1, Residue::ALA, Spot::CA, 1., std::array{1., .5, -.2}, {}},
        {2, Residue::ARG, Spot::CA, 2., std::array{3., 1., 0.}, {}},
        {3, Residue::GLY, Spot::CA, 3., std::array{5., 1.5, .2}, {}},
        {4, Residue::VAL, Spot::CA, 9., {}, {}},
        {5, Residue::A, Spot::CA, 9., std::array{9., 9., 9.}, {}},
        {6, Residue::ASN, Spot::CA, 9., std::array{9., 9., inf}, {}},
        {7, Residue::PRO, Spot::CA, inf, std::array{9., 9., 9.}, {}},
        {8, Residue::MET, Spot::C, 4., std::array{1., 2., -.1}, {}}
    };
    CollectiveModelStatistics model;
    model.fsc_resolution = 1.25;
    for (std::size_t i = 0; i < model.spots.size(); ++i)
        model.spots[i] = SummarizeGroupSignals(points, kMainChainGroupSpots[i]);
    EXPECT_EQ(model.spots[0].residue_support, (std::vector{Residue::ALA, Residue::ARG, Residue::GLY}));
    EXPECT_EQ(model.spots[1].residue_support, (std::vector{Residue::MET}));
    EXPECT_EQ(model.spots[1].width.mean, 4.);
    EXPECT_FALSE(model.spots[1].width.standard_deviation);
    EXPECT_TRUE(model.spots[2].residue_support.empty());
    constexpr std::array means{3., 1., 0.}, deviations{2., .5, .2};
    for (std::size_t row = 0; row < means.size(); ++row)
    {
        for (const auto plot : {SignalToFsc, SignalToWidth})
        {
            const auto point = GetCollectiveGraphPoint(model, 0, row, plot);
            ASSERT_TRUE(point);
            EXPECT_DOUBLE_EQ(point->x, plot == SignalToFsc ? 1.25 : 2.);
            EXPECT_DOUBLE_EQ(point->x_error, plot == SignalToFsc ? 0. : 1.);
            EXPECT_NEAR(point->y, means[row], 1.e-15);
            EXPECT_DOUBLE_EQ(point->y_error, deviations[row]);
            EXPECT_FALSE(GetCollectiveGraphPoint(model, 1, row, plot));
            EXPECT_FALSE(GetCollectiveGraphPoint(model, 2, row, plot));
        }
    }
    const auto width = GetCollectiveGraphPoint(model, 0, 0, WidthToFsc);
    ASSERT_TRUE(width);
    EXPECT_DOUBLE_EQ(width->x, 1.25);
    EXPECT_DOUBLE_EQ(width->x_error, 0.);
    EXPECT_DOUBLE_EQ(width->y, 2.);
    EXPECT_DOUBLE_EQ(width->y_error, 1.);
    EXPECT_FALSE(GetCollectiveGraphPoint(model, 1, 0, WidthToFsc));
    EXPECT_FALSE(GetCollectiveGraphPoint(model, 2, 0, WidthToFsc));
    model.fsc_resolution.reset();
    EXPECT_FALSE(GetCollectiveGraphPoint(model, 0, 0, SignalToFsc));
    EXPECT_FALSE(GetCollectiveGraphPoint(model, 0, 0, WidthToFsc));
    EXPECT_TRUE(GetCollectiveGraphPoint(model, 0, 0, SignalToWidth));
}

TEST(CollectivePlotData, DistinguishesZeroSpreadFromMissingAndAvoidsOverflowInSampleVariance)
{
    const auto stats = SummarizeGroupSignals({
        {1, Residue::ALA, Spot::O, .5, std::array{1.e200, 1., .2}, {}},
        {2, Residue::GLY, Spot::O, .5, std::array{3.e200, 1., .2}, {}}
    }, Spot::O);
    EXPECT_EQ(stats.width.standard_deviation, 0.);
    EXPECT_EQ(stats.signal[2].standard_deviation, 0.);
    ASSERT_TRUE(stats.signal[0].standard_deviation);
    EXPECT_DOUBLE_EQ(*stats.signal[0].standard_deviation, std::sqrt(2.) * 1.e200);
}

TEST(CollectivePlotData, KeepsSeparateSortedSeriesAndChecksResolutionProvenance)
{
    ModelObject em, simulation, xray, invalid, missing;
    em.SetResolutionMethod("fsc 0.143 cut-off");
    em.SetResolution(1.25);
    em.SetKeyTag("em");
    simulation.ApplySimulationMetadata(.6);
    simulation.SetKeyTag("sim");
    xray.SetResolutionMethod("X-RAY DIFFRACTION");
    xray.SetResolution(1.8);
    invalid.SetResolutionMethod("FSC");
    invalid.SetResolution(std::numeric_limits<double>::quiet_NaN());
    const auto data = PrepareCollectivePlotData({&em}, {{"z", {&simulation}}, {"alpha", {&xray, &invalid}}});
    ASSERT_EQ(data.size(), 3u);
    EXPECT_EQ(data[0].name, "Input models");
    EXPECT_EQ(data[0].models.at(0).fsc_resolution, 1.25);
    EXPECT_TRUE(data[0].models.at(0).fsc_0143);
    EXPECT_EQ(data[1].name, "alpha");
    ASSERT_EQ(data[1].models.size(), 2u);
    EXPECT_FALSE(data[1].models[0].fsc_resolution);
    EXPECT_FALSE(data[1].models[1].fsc_resolution);
    EXPECT_EQ(data[2].name, "z");
    EXPECT_EQ(data[2].models.at(0).model_key, "sim");
    EXPECT_FALSE(data[2].models.at(0).fsc_resolution);
    simulation.SetResolutionMethod("FSC");
    em.SetResolutionMethod("FSC 0.5 CUT-OFF");
    invalid.SetResolution(0.);
    missing.SetResolutionMethod("FSC");
    const auto other = PrepareCollectivePlotData({&simulation, &em, &invalid, &missing}, {});
    EXPECT_FALSE(other[0].models.at(0).fsc_resolution);
    EXPECT_EQ(other[0].models.at(1).fsc_resolution, 1.25);
    EXPECT_FALSE(other[0].models.at(1).fsc_0143);
    EXPECT_FALSE(other[0].models.at(2).fsc_resolution);
    EXPECT_FALSE(other[0].models.at(3).fsc_resolution);
}

} // namespace
} // namespace rhbm_gem::painter_internal

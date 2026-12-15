#pragma once

#include "GroupPlotData.hpp"

#include <rhbm_gem/core/PainterFunctions.hpp>

namespace rhbm_gem::painter_internal {

struct SampleStatistics
{
    double mean{};
    std::optional<double> standard_deviation;
};

struct CollectiveSpotStatistics
{
    std::vector<Residue> residue_support;
    SampleStatistics width;
    std::array<SampleStatistics, 3> signal;
};

struct CollectiveModelStatistics
{
    std::string model_key;
    std::optional<double> fsc_resolution;
    bool fsc_0143{};
    std::array<CollectiveSpotStatistics, kMainChainGroupSpots.size()> spots;
};

struct CollectiveSeries
{
    std::string name;
    std::vector<CollectiveModelStatistics> models;
};

enum class CollectivePlot { SignalToFsc, SignalToWidth, WidthToFsc };

struct CollectiveGraphPoint
{
    double x, y, x_error, y_error;
};

CollectiveSpotStatistics SummarizeGroupSignals(const std::vector<GroupPlotPoint> & points, Spot spot);
std::vector<CollectiveSeries> PrepareCollectivePlotData(
    const core::ModelObjectList & models, const core::ReferenceModelGroupMap & references);
std::optional<CollectiveGraphPoint> GetCollectiveGraphPoint(const CollectiveModelStatistics & model,
    std::size_t column, std::size_t row, CollectivePlot plot);

} // namespace rhbm_gem::painter_internal

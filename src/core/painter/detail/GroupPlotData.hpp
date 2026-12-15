#pragma once

#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>

#include <array>
#include <map>
#include <optional>
#include <vector>

namespace rhbm_gem {
class ModelObject;

namespace painter_internal {

inline constexpr std::array kMainChainGroupSpots{Spot::CA, Spot::C, Spot::N, Spot::O};

struct GroupPlotPoint
{
    GroupKey key;
    Residue residue;
    Spot spot;
    double width;
    std::optional<std::array<double, 3>> signal;
    std::optional<std::array<double, 2>> geometry;
};

struct MainChainGroupPlotData
{
    std::map<Spot, std::vector<GroupKey>> keys_by_spot;
    std::map<Residue, int> residue_positions;
    std::vector<GroupPlotPoint> points;
};

MainChainGroupPlotData CollectMainChainGroupPlotPoints(const ModelObject & model, bool include_geometry = true);

} // namespace painter_internal
} // namespace rhbm_gem

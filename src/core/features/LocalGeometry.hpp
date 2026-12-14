#pragma once

#include <rhbm_gem/utils/algorithm/KDTreeAlgorithm.hpp>
#include <rhbm_gem/utils/math/ArrayHelper.hpp>

#include <array>
#include <limits>
#include <optional>
#include <span>
#include <vector>

namespace rhbm_gem {
class AtomObject;
class ModelObject;
}

namespace rhbm_gem::core::features {

inline constexpr double kLocalGeometryRadius = 2.;

struct LocalGeometry
{
    double sum{};
    double distance{std::numeric_limits<double>::quiet_NaN()};
    std::size_t count{};
    int nearest{};
};

template<class Atom>
LocalGeometry FindLocalGeometry(const KDNode<Atom> * tree, const Atom * atom, std::size_t size,
    std::vector<int> * member_ids = nullptr)
{
    using Tree = KDTreeAlgorithm<Atom>;
    const auto neighbors = Tree::RangeSearch(tree, atom, kLocalGeometryRadius);
    auto closest = Tree::KNearestNeighbors(tree, atom, std::min(std::size_t{2}, size));
    std::erase(closest, atom);
    const auto & position = atom->GetPositionRef();
    LocalGeometry result;
    if (!closest.empty())
    {
        result.distance = array_helper::ComputeNorm(closest.front()->GetPositionRef(), position);
        result.nearest = closest.front()->GetSerialID();
    }
    for (const auto * neighbor : neighbors)
    {
        if (neighbor == atom) continue;
        result.sum += array_helper::ComputeNorm(neighbor->GetPositionRef(), position);
        ++result.count;
        if (member_ids) member_ids->push_back(neighbor->GetSerialID());
    }
    if (member_ids) std::ranges::sort(*member_ids);
    return result;
}

class LocalGeometryContext
{
public:
    explicit LocalGeometryContext(const ModelObject & model);
    std::optional<std::array<double, 2>> Find(const AtomObject & atom) const;
    std::optional<std::array<double, 2>> FindNormalized(const AtomObject & atom) const;

private:
    std::unique_ptr<KDNode<const AtomObject>> m_tree;
    std::size_t m_size{};
};

void DecodeFeatureValues(std::span<double> values);

inline double NormalizeNeighborDistanceSum(double decoded_sum)
{
    return decoded_sum / kLocalGeometryRadius;
}

} // namespace rhbm_gem::core::features

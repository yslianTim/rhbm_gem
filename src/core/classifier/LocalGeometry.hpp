#pragma once

#include <rhbm_gem/utils/algorithm/KDTreeAlgorithm.hpp>
#include <rhbm_gem/utils/math/ArrayHelper.hpp>

#include <limits>
#include <vector>

namespace rhbm_gem::core::classifier {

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
    const auto neighbors = Tree::RangeSearch(tree, atom, 2.0);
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

} // namespace rhbm_gem::core::classifier

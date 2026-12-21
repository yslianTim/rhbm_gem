#pragma once

#include <rhbm_gem/utils/algorithm/KDTreeAlgorithm.hpp>
#include <rhbm_gem/utils/math/ArrayHelper.hpp>

#include <algorithm>
#include <array>
#include <cmath>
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

inline constexpr double kAngularTransitionWidth = 1.;

using ClassificationGeometry = std::array<double, 5>;

struct LocalGeometry
{
    double sum{};
    double distance{std::numeric_limits<double>::quiet_NaN()};
    std::size_t count{};
    int nearest{};
    double third_distance{};
    std::optional<std::array<double, 3>> mean_distances; // 4-NN, 3-NN, 2-NN
};

template<class Atom>
LocalGeometry FindLocalGeometry(const KDNode<Atom> * tree, const Atom * atom, std::size_t size,
    std::vector<int> * member_ids = nullptr)
{
    using Tree = KDTreeAlgorithm<Atom>;
    const auto neighbors = Tree::RangeSearch(tree, atom, kLocalGeometryRadius);
    auto closest = Tree::KNearestNeighbors(tree, atom, std::min(std::size_t{5}, size));
    std::erase(closest, atom);
    const auto & position = atom->GetPositionRef();
    LocalGeometry result;
    if (!closest.empty())
    {
        result.distance = array_helper::ComputeNorm(closest.front()->GetPositionRef(), position);
        result.nearest = closest.front()->GetSerialID();
    }
    // The radius limits only the sum. Keep coincident atoms distinct by identity.
    if (closest.size() >= 4)
    {
        double prefix = result.distance;
        std::array<double, 3> means{};
        for (std::size_t k = 2; k <= 4; ++k)
        {
            const double distance = array_helper::ComputeNorm(closest[k - 1]->GetPositionRef(), position);
            if (k == 3) result.third_distance = distance;
            prefix += distance;
            means[4 - k] = prefix / static_cast<double>(k);
        }
        if (std::isfinite(prefix)) result.mean_distances = means;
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

std::optional<ClassificationGeometry> BuildClassificationGeometry(
    const KDNode<const AtomObject> * tree, const AtomObject & atom, const LocalGeometry & geometry);

class LocalGeometryContext
{
public:
    explicit LocalGeometryContext(const ModelObject & model);
    std::optional<ClassificationGeometry> FindClassificationGeometry(const AtomObject & atom) const;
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

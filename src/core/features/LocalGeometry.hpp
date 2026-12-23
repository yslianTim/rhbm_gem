#pragma once

#include <rhbm_gem/utils/algorithm/KDTreeAlgorithm.hpp>

#include <array>
#include <memory>
#include <optional>
#include <span>

namespace rhbm_gem {
class AtomObject;
class ModelObject;
}

namespace rhbm_gem::core::features {

inline constexpr double kLocalGeometryRadius = 2.;

inline constexpr double kAngularTransitionWidth = 1.;

using ClassificationGeometry = std::array<double, 5>;

class LocalGeometryContext
{
public:
    explicit LocalGeometryContext(const ModelObject & model);
    std::optional<ClassificationGeometry> FindClassificationGeometry(const AtomObject & atom) const;
    std::optional<std::array<double, 2>> FindNormalized(const AtomObject & atom) const;

private:
    std::unique_ptr<KDNode<const AtomObject>> m_tree;
    std::size_t m_size{};
};

// The first value is the raw neighbor distance sum in both painter and classifier inputs.
void DecodeAndNormalizeFeatureValues(std::span<double> values);

} // namespace rhbm_gem::core::features

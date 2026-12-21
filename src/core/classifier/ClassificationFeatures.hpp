#pragma once

#include "core/features/LocalGeometry.hpp"

#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace rhbm_gem {
class ModelObject;

namespace core::classifier {

inline constexpr std::size_t kGeometryDimensions = features::ClassificationGeometry{}.size();
inline constexpr std::size_t kDistanceDimensions = kGeometryDimensions - 1;
using ClassificationSignal = std::array<double, 4>;
using FeatureVector = std::array<double, kGeometryDimensions + ClassificationSignal{}.size()>;

FeatureVector DecodeClassificationFeatures(const features::ClassificationGeometry & geometry, std::span<const double> signal);
FeatureVector DecodeElementFeatures(const features::ClassificationGeometry & geometry, std::span<const double> signal);

std::optional<std::size_t> ClassificationLabel(Element element);

struct ClassificationFeatures
{
    int serial{};
    std::optional<features::ClassificationGeometry> geometry;
    std::optional<ClassificationSignal> signal;
    std::string signal_unavailable_reason;
};

struct PreparedClassificationFeatures
{
    std::vector<ClassificationFeatures> targets;
    std::string joint_run_id;
    std::size_t accepted_output{}, accepted_buffer{}, fixed_halo{}, lower_bound{}, upper_bound{};
    std::optional<double> median_width, median_magnitude, map_union_median, map_union_mad;
    double geometry_seconds{}, joint_statistics_seconds{}, feature_seconds{};
};

// An empty serial list selects the full stored non-hydrogen Output scope.
PreparedClassificationFeatures PrepareClassificationFeatures(
    const ModelObject & model, std::span<const int> serials = {});

} // namespace core::classifier
} // namespace rhbm_gem

#pragma once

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

using FeatureVector = std::array<double, 5>;

inline constexpr double kClassificationNeighborRadius = 2.;

FeatureVector DecodeClassificationFeatures(const std::array<double, 2> & geometry, std::span<const double> signal);
FeatureVector DecodeElementFeatures(const std::array<double, 2> & geometry, std::span<const double> signal);

std::optional<std::size_t> ClassificationLabel(Element element);

struct ClassificationFeatures
{
    int serial{};
    std::optional<std::array<double, 2>> geometry;
    std::optional<std::array<double, 3>> own_signal;
    std::string signal_unavailable_reason;
};

struct PreparedClassificationFeatures
{
    std::vector<ClassificationFeatures> targets;
    std::string joint_run_id;
    std::size_t accepted_output{}, accepted_buffer{}, fixed_halo{}, lower_bound{}, upper_bound{};
    std::optional<double> median_width, median_magnitude;
    double geometry_seconds{}, joint_statistics_seconds{}, feature_seconds{};
};

// An empty serial list selects the full stored non-hydrogen Output scope.
PreparedClassificationFeatures PrepareClassificationFeatures(
    const ModelObject & model, std::span<const int> serials = {});

} // namespace core::classifier
} // namespace rhbm_gem

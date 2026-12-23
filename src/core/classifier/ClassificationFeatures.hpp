#pragma once

#include "core/features/LocalGeometry.hpp"

#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

namespace rhbm_gem {
class ModelObject;

namespace core::classifier {

enum class GeometryField { DistanceSum, Mean4NN, Mean3NN, Mean2NN, AngularDispersion };
enum class SignalField { Magnitude, Width, ChargeFraction, ShellContrast };
using ClassificationSignal = std::array<double, 4>;

struct ElementFeature
{
    std::size_t id;
    std::string_view name, display_name;
    std::variant<GeometryField, SignalField> source;

    constexpr bool IsGeometry() const { return std::holds_alternative<GeometryField>(source); }
    constexpr std::size_t SourceIndex() const
    {
        return IsGeometry() ? static_cast<std::size_t>(std::get<GeometryField>(source)) :
            static_cast<std::size_t>(std::get<SignalField>(source));
    }
};

inline constexpr std::array<ElementFeature, 9> kElementFeatures{{
    {0, "normalized_neighbor_distance_sum", "Normalized neighbor distance sum", GeometryField::DistanceSum},
    {1, "mean_4nn_distance", "4-NN mean distance", GeometryField::Mean4NN},
    {2, "mean_3nn_distance", "3-NN mean distance", GeometryField::Mean3NN},
    {3, "mean_2nn_distance", "2-NN mean distance", GeometryField::Mean2NN},
    {4, "relative_integrated_magnitude", "Relative integrated magnitude", SignalField::Magnitude},
    {5, "relative_width", "Relative width", SignalField::Width},
    {6, "signed_integrated_charge_fraction", "Signed integrated charge fraction", SignalField::ChargeFraction},
    {7, "robust_shell_contrast_1_2a", "Robust shell contrast (1-2 A)", SignalField::ShellContrast},
    {8, "weighted_angular_cosine_dispersion", "Weighted angular cosine dispersion", GeometryField::AngularDispersion},
}};

static_assert([] {
    constexpr auto geometry = features::ClassificationGeometry{}.size();
    constexpr auto signal = ClassificationSignal{}.size();
    if (geometry + signal != kElementFeatures.size()) return false;
    for (std::size_t i = 0; i < kElementFeatures.size(); ++i)
    {
        const auto & field = kElementFeatures[i];
        if (field.id != i || field.name.empty() || field.SourceIndex() >= (field.IsGeometry() ? geometry : signal))
            return false;
        for (std::size_t j = 0; j < i; ++j)
            if (field.name == kElementFeatures[j].name || field.source == kElementFeatures[j].source) return false;
    }
    return std::get<GeometryField>(kElementFeatures.front().source) == GeometryField::DistanceSum &&
        std::get<GeometryField>(kElementFeatures.back().source) == GeometryField::AngularDispersion;
}());

using FeatureVector = std::array<double, kElementFeatures.size()>;

FeatureVector DecodeElementFeatures(const features::ClassificationGeometry & geometry, const ClassificationSignal & signal);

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

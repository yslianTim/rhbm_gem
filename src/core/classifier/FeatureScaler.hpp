#pragma once

#include "core/classifier/FeatureRepresentation.hpp"

#include <array>
#include <optional>
#include <span>
#include <stdexcept>

namespace rhbm_gem::core::classifier {

inline constexpr double kMadNormalConsistencyFactor{1.482602218505602};
using FeatureVector = std::array<double, kLocalFittingFeatureCount>;

class MadScalingError : public std::runtime_error
{
public:
    MadScalingError(const char * reason, std::optional<std::size_t> row_index = std::nullopt)
        : std::runtime_error(reason), row{row_index} {}
    const std::optional<std::size_t> row;
};

struct MadColumn
{
    bool active{}, zero_mad_fallback{};
    int exponent{};
    long double lower{}, upper{}, half_gap{}, denominator{}, multiplier{};
    std::optional<long double> perturbation_scale;
    std::optional<long double> denominator_before_floor;
};

MadColumn FitMadColumn(std::span<long double> scratch);
double TransformMadValue(double value, const MadColumn & column);
double TransformFrozenMadValue(double value, const MadColumn & column);

struct FeatureScaler
{
    std::array<MadColumn, kLocalFittingFeatureCount> columns;
    std::size_t dimensions{};
    FeatureRepresentation representation{FeatureRepresentation::F6};
    std::size_t research_columns{};
};

// The transformed vector packs active dimensions in canonical order. Its unused suffix is zero.
FeatureScaler FitFeatureScaler(std::span<const FeatureVector> training,
    FeatureRepresentation representation = FeatureRepresentation::F6, std::size_t research_columns = 0);
FeatureVector TransformFeatures(const FeatureVector & raw, const FeatureScaler & scaler);

inline std::span<const std::size_t> ScalerFeatureIndices(const FeatureScaler & scaler)
{
    if (scaler.research_columns) return std::span{kCanonicalFeatureIndices}.first(scaler.research_columns);
    return FeatureIndices(scaler.representation);
}

} // namespace rhbm_gem::core::classifier

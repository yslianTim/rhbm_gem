#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace rhbm_gem::core::classifier {

inline constexpr std::size_t kOutputDimensionCount{ 2 };
inline constexpr double kUmapBinWidthRatio{ 0.5 };

enum class UmapFeature : std::size_t
{
    NeighborDistanceSum,
    ClosestNeighborDistance,
    SignalPeelingRatio,
    TailPeelingRatio,
    RelativeAmplitude,
    RelativeWidth,
    NormalizedCharge,
    RelativeMagnitude,
    IntegralChargeFraction,
    Count
};

constexpr std::size_t FeatureIndex(UmapFeature feature) { return static_cast<std::size_t>(feature); }
inline constexpr std::size_t kUmapFeatureCount{ FeatureIndex(UmapFeature::Count) };

struct UmapFeatureRow
{
    int serial_id{};
    std::string residue, spot;
    std::array<double, kUmapFeatureCount> features{};
    std::array<std::string, kUmapFeatureCount> unavailable_reasons{};
};

struct UmapFeatureMatrix
{
    std::vector<double> values;
    std::size_t column_count{};
    std::vector<std::string_view> zero_mad_fallback_features{};
};

struct UmapBin
{
    std::vector<std::size_t> points;
    std::size_t number{};
    std::array<std::optional<double>, kUmapFeatureCount> feature_medians{};
};

struct UmapSpatialScale
{
    std::array<double, kOutputDimensionCount> origin{};
    double diagonal{};
    double radius{};
    double scaled_diagonal{};
};

struct UmapMeanShiftResult
{
    std::vector<double> coordinates;
    UmapSpatialScale scale;
};

struct UmapBinning
{
    std::map<std::array<std::int64_t, kOutputDimensionCount>, UmapBin> bins;
    std::vector<std::size_t> point_bin_numbers;
    UmapSpatialScale scale;
};

struct UmapEmbeddingResult
{
    std::vector<double> coordinates;
    std::vector<double> mean_shift_coordinates;
    UmapBinning binning;
};

} // namespace rhbm_gem::core::classifier

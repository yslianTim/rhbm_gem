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

enum class AtomEmbeddingFeature : std::size_t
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

constexpr std::size_t FeatureIndex(AtomEmbeddingFeature feature) { return static_cast<std::size_t>(feature); }
inline constexpr std::size_t kAtomEmbeddingFeatureCount{ FeatureIndex(AtomEmbeddingFeature::Count) };

struct AtomEmbeddingFeatureRow
{
    int serial_id{};
    std::string residue, spot;
    std::array<double, kAtomEmbeddingFeatureCount> features{};
    std::array<std::string, kAtomEmbeddingFeatureCount> unavailable_reasons{};
};

struct AtomEmbeddingFeatureMatrix
{
    std::vector<double> values;
    std::size_t column_count{};
    std::vector<std::string_view> zero_mad_fallback_features{};
};

struct UmapBin
{
    std::vector<std::size_t> points;
    std::size_t number{};
    std::array<std::optional<double>, kAtomEmbeddingFeatureCount> feature_medians{};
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

struct AtomEmbeddingResult
{
    std::vector<double> coordinates;
    std::vector<double> mean_shift_coordinates;
    UmapBinning binning;
};

} // namespace rhbm_gem::core::classifier

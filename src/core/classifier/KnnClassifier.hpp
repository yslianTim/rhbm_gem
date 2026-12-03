#pragma once

#include "core/classifier/ClassificationMetrics.hpp"
#include "core/classifier/FeatureScaler.hpp"

namespace rhbm_gem::core::classifier {

struct KnnNeighbor
{
    double squared_distance{};
    std::size_t sample_index{}, label{};
    bool operator==(const KnnNeighbor &) const = default;
};

struct KnnNeighbors
{
    std::vector<KnnNeighbor> rows;
    std::string failure;
    std::optional<KnnNeighbor> nearest_same{}, nearest_different{};
};

KnnNeighbors RerankKnnCandidates(std::span<const KnnNeighbor> candidates, std::size_t k,
    const FeatureVector & query, std::span<const FeatureVector> references,
    std::span<const std::size_t> row_index, std::span<const std::size_t> axes, std::span<const double> scales);

void AdjustKnnPriors(std::span<double> scores, std::span<const double> priors, double alpha);

class KnnClassifier
{
public:
    static KnnClassifier Fit(std::span<const FeatureVector> features, std::span<const std::size_t> labels,
        std::span<const std::size_t> canonical_indices, std::size_t dimensions, std::size_t classes,
        std::span<const double> distance_axis_scales = {});

    KnnNeighbors Nearest(const FeatureVector & features, std::size_t k,
        std::optional<std::size_t> diagnostic_label = std::nullopt) const;
    ClassificationPrediction Vote(const KnnNeighbors & neighbors, std::size_t k) const;
    ClassificationPrediction Predict(const FeatureVector & features, std::size_t k) const;

private:
    struct Point
    {
        FeatureVector coordinates;
        std::size_t sample_index{}, label{};
    };

    std::vector<Point> m_points;
    FeatureVector m_min{}, m_max{};
    FeatureVector m_axis_scales{};
    bool m_weighted{};
    std::array<std::vector<double>, kLocalFittingFeatureCount> m_small_coordinates;
    std::size_t m_dimensions{}, m_classes{};
};

} // namespace rhbm_gem::core::classifier

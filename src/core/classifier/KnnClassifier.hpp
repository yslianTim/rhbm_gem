#pragma once

#include "core/classifier/ClassificationFeatures.hpp"

#include <span>
#include <string>
#include <vector>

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
};

struct KnnVote
{
    std::vector<double> proportions;
    std::optional<std::size_t> predicted_class;
    std::string failure;
    bool tie{};
};

KnnNeighbors RerankKnnCandidates(std::span<const KnnNeighbor> candidates, std::size_t k,
    const FeatureVector & query, std::span<const FeatureVector> references,
    std::span<const double> scales);

void AdjustKnnPriors(std::span<double> scores, std::span<const double> priors, double alpha);

class KnnClassifier
{
public:
    static KnnClassifier Fit(std::span<const FeatureVector> features, std::span<const std::size_t> labels,
        std::span<const std::size_t> canonical_indices, std::size_t dimensions, std::size_t classes);

    KnnNeighbors Nearest(const FeatureVector & features, std::size_t k) const;
    KnnVote Vote(const KnnNeighbors & neighbors, std::size_t k) const;

private:
    struct Point
    {
        FeatureVector coordinates;
        std::size_t sample_index{}, label{};
    };

    std::vector<Point> m_points;
    FeatureVector m_min{}, m_max{};
    std::array<std::vector<double>, std::tuple_size_v<FeatureVector>> m_small_coordinates;
    std::size_t m_dimensions{}, m_classes{};
};

} // namespace rhbm_gem::core::classifier

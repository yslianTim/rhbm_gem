#pragma once

#include "core/classifier/FittedClassificationModel.hpp"

#include <array>
#include <span>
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
    std::array<KnnNeighbor, kClassificationNeighbors> rows;
    ClassValues minimum_squared{};
#ifdef RHBM_GEM_TEST_INSTRUMENTATION
    std::size_t visited{};
#endif

    ClassValues Vote() const;
};

void AdjustKnnPriors(ClassValues & scores, const ClassValues & priors);

class KnnClassifier
{
public:
    explicit KnnClassifier(std::span<const FeatureVector> references);
    KnnNeighbors Nearest(const FeatureVector & query, std::span<const FeatureVector> references,
        std::span<const ClassificationReferenceIdentity> identities) const;

private:
    FeatureVector m_min{}, m_max{};
    std::array<std::vector<double>, std::tuple_size_v<FeatureVector>> m_small_coordinates;
};

} // namespace rhbm_gem::core::classifier

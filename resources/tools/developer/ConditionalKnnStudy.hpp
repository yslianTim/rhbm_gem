#pragma once

#include "KnnNeighborhoodStudy.hpp"

#include <limits>

namespace rhbm_gem::core::classifier::study {

inline constexpr std::array<std::size_t, 3> kGeometryCandidates{15, 51, 101};
inline constexpr std::array<BlockWeights, 6> kConditionalWeights{{
    {0.,0.},{.1,0.},{0.,.1},{.1,.1},{.5,.5},{1.,1.}}};

inline std::vector<std::size_t> TrainingRowIndex(const FoldTraining & training, std::size_t total_samples)
{
    std::vector<std::size_t> rows(total_samples, training.sample_indices.size());
    for (std::size_t i = 0; i < training.sample_indices.size(); ++i) rows.at(training.sample_indices[i]) = i;
    return rows;
}

inline KnnNeighbors Rerank(const KnnNeighbors & geometry, std::size_t k_g, std::size_t k_v,
    const FoldQuery * query, std::span<const FeatureVector> points, std::span<const std::size_t> row_index,
    const PackedBlockMetric & metric, BlockWeights weights)
{
    if (!geometry.failure.empty()) return {{}, geometry.failure};
    if (k_v == 0 || k_v > k_g || k_g > geometry.rows.size()) return {{}, "candidate-count-out-of-range"};
    KnnNeighbors result;
    if (weights == BlockWeights{})
    {
        result.rows.assign(geometry.rows.begin(), geometry.rows.begin() + static_cast<std::ptrdiff_t>(k_v));
        return result;
    }
    if (!query) return {{}, "conditional-preprocessing-unavailable"};
    if (!query->features) return {{}, query->failure};
    if (!metric.dimensions) return {{}, "no-active-distances"};
    result.rows.reserve(k_g);
    for (const auto & neighbor : std::span(geometry.rows).first(k_g))
    {
        const auto row = row_index[neighbor.sample_index];
        if (row >= points.size()) return {{}, "missing-geometry-candidate"};
        const auto & point = points[row];
        double squared{};
        for (std::size_t i = 0; i < metric.dimensions; ++i)
        {
            const auto axis = metric.retained[i];
            const auto gap = (*query->features)[axis] - point[axis];
            const auto delta = gap * metric.scales[i];
            const auto contribution = delta * delta;
            if (gap != 0. && contribution < std::numeric_limits<double>::min())
                return {{}, "nonzero-coordinate-gap-squares-below-normal-range"};
            squared += contribution;
        }
        if (!std::isfinite(squared)) return {{}, "squared-distance-bound-overflow"};
        result.rows.push_back({squared, neighbor.sample_index, neighbor.label});
    }
    auto last = result.rows.begin() + static_cast<std::ptrdiff_t>(k_v);
    std::partial_sort(result.rows.begin(), last, result.rows.end(), [](const auto & a, const auto & b) {
        return std::pair{a.squared_distance,a.sample_index} < std::pair{b.squared_distance,b.sample_index};
    });
    result.rows.resize(k_v);
    return result;
}

inline std::vector<KnnNeighbors> RankConditional(const BlockFold & state, std::span<const KnnNeighbors> geometry,
    std::span<const std::size_t> row_index, std::size_t k_g, std::size_t k_v, BlockWeights weights, int jobs)
{
    std::vector<KnnNeighbors> rows(geometry.size());
    const auto metric = PackedMetric(state.training.scaler, weights);
#ifndef USE_OPENMP
    (void)jobs;
#else
    #pragma omp parallel for num_threads(jobs) schedule(static)
#endif
    for (std::size_t i = 0; i < rows.size(); ++i)
        rows[i] = Rerank(geometry[i], k_g, k_v, state.queries.empty() ? nullptr : &state.queries[i],
            state.training.features, row_index, metric, weights);
    return rows;
}

struct CorrectionCounts
{
    std::size_t target{}, corrected{}, introduced{}, both_correct{}, both_incorrect{}, failures{};

    void Add(std::size_t truth, std::optional<std::size_t> geometry, std::optional<std::size_t> conditional)
    {
        ++target;
        const bool before = geometry == truth, after = conditional == truth;
        corrected += !before && after;
        introduced += before && !after;
        both_correct += before && after;
        both_incorrect += !before && !after;
        failures += !geometry || !conditional;
    }
};

} // namespace rhbm_gem::core::classifier::study

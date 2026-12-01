#pragma once

#include "core/classifier/ClassificationEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <tuple>

namespace rhbm_gem::core::classifier::study {

struct BlockWeights
{
    double peeling{}, own_signal{};
    bool operator==(const BlockWeights &) const = default;
};

inline constexpr std::array kBlockWeights{0., .01, .1, .5, 1.};

inline auto BlockGrid()
{
    std::vector<BlockWeights> grid;
    for (const auto p : kBlockWeights)
        for (const auto s : kBlockWeights) grid.push_back({p,s});
    std::ranges::sort(grid, {}, [](const auto & w) { return std::pair{w.peeling + w.own_signal, w.own_signal}; });
    return grid;
}

// Four distinct masks reuse the existing per-column transformations and MAD fits.
// The source eligibility mask is retained on the common study population.
inline ClassificationDataset WithoutPeeling(const ClassificationDataset & source)
{
    auto dataset = source;
    for (auto & row : dataset.samples)
    {
        row.local_features.features[2] = 0.;
        row.local_features.features[3] = 0.;
    }
    return dataset;
}

struct PackedBlockMetric
{
    std::array<std::size_t, kLocalFittingFeatureCount> retained{};
    FeatureVector scales{};
    std::size_t dimensions{};

    FeatureVector Pack(const FeatureVector & input) const
    {
        FeatureVector result{};
        for (std::size_t i = 0; i < dimensions; ++i) result[i] = input[retained[i]];
        return result;
    }
};

inline PackedBlockMetric PackedMetric(const FeatureScaler & scaler, BlockWeights weights)
{
    for (const auto weight : {weights.peeling, weights.own_signal})
        if (!std::isfinite(weight) || weight < 0.)
            throw std::invalid_argument("Block weights must be finite and nonnegative.");
    PackedBlockMetric result;
    std::size_t packed{};
    for (const auto index : ScalerFeatureIndices(scaler))
    {
        if (!scaler.columns[index].active) continue;
        const auto weight = index < 2 ? 1. : index < 4 ? weights.peeling : weights.own_signal;
        if (weight > 0.)
        {
            result.retained[result.dimensions] = packed;
            result.scales[result.dimensions++] = std::sqrt(weight);
        }
        ++packed;
    }
    return result;
}

struct BlockFold
{
    FoldTraining training;
    std::vector<FoldQuery> queries;
};

inline std::optional<double> SignalDistanceContribution(const BlockFold & fold, std::size_t query,
    std::size_t training_row, double weight)
{
    if (weight == 0.) return 0.;
    if (!fold.queries.at(query).features || training_row >= fold.training.features.size()) return std::nullopt;
    const auto & lhs = *fold.queries[query].features;
    const auto & rhs = fold.training.features[training_row];
    double squared{};
    std::size_t packed{};
    for (const auto index : ScalerFeatureIndices(fold.training.scaler))
    {
        if (!fold.training.scaler.columns[index].active) continue;
        if (index >= 4)
        {
            const double delta = (lhs[packed] - rhs[packed]) * std::sqrt(weight);
            squared += delta * delta;
        }
        ++packed;
    }
    return std::isfinite(squared) ? std::optional{squared} : std::nullopt;
}

inline std::size_t BlockMask(BlockWeights weights)
{
    return (weights.peeling > 0. ? 1u : 0u) + (weights.own_signal > 0. ? 2u : 0u);
}

inline auto PrepareBlockFolds(const ClassificationDataset & common, const ClassificationDataset & without_peeling,
    const GroupedFold & fold, std::span<const Element> classes, TransformationPolicy policy,
    const ClassificationDataset * research_signal = nullptr, const ClassificationDataset * research_all = nullptr)
{
    using Rep = FeatureRepresentation;
    constexpr std::array reps{Rep::F1, Rep::F2, Rep::F6, Rep::F6};
    std::array<BlockFold, reps.size()> result;
    for (std::size_t mask = 0; mask < reps.size(); ++mask)
    {
        auto & data = result[mask];
        const auto & dataset = mask == 2 ? (research_signal ? *research_signal : without_peeling) :
            mask == 3 && research_all ? *research_all : common;
        data.training = PrepareFoldTraining(dataset, fold.training, classes, reps[mask], policy);
        if (data.training.failure.empty())
            data.queries = PrepareFoldQueries(dataset, fold.test, data.training.scaler, data.training.transformation);
    }
    return result;
}

inline std::optional<KnnClassifier> FitBlockKnn(const FoldTraining & training, const PackedBlockMetric & metric)
{
    if (!training.failure.empty() || !metric.dimensions) return std::nullopt;
    std::vector<FeatureVector> coordinates;
    coordinates.reserve(training.features.size());
    for (const auto & row : training.features) coordinates.push_back(metric.Pack(row));
    return KnnClassifier::Fit(coordinates, training.labels, training.sample_indices, metric.dimensions,
        training.class_counts.size(), std::span(metric.scales).first(metric.dimensions));
}

inline std::vector<KnnNeighbors> SearchBlockKnn(const KnnClassifier & model, const PackedBlockMetric & metric,
    std::span<const FoldQuery> queries, std::size_t k, int jobs)
{
    std::vector<KnnNeighbors> neighbors(queries.size());
#ifndef USE_OPENMP
    (void)jobs;
#else
    #pragma omp parallel for num_threads(jobs) schedule(static)
#endif
    for (std::size_t i = 0; i < queries.size(); ++i)
        neighbors[i] = queries[i].features ? model.Nearest(metric.Pack(*queries[i].features), k) :
            KnnNeighbors{{}, queries[i].failure};
    return neighbors;
}

} // namespace rhbm_gem::core::classifier::study

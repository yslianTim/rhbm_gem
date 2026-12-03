#pragma once

#include "GeometryStressStudy.hpp"

namespace rhbm_gem::core::classifier::study {

// Keep the fitted full-geometry coordinates and the eligible population's priors.
inline FoldTraining RestrictGeometry(const FoldTraining & full, const FoldTraining & signal,
    std::span<const std::size_t> full_index)
{
    auto result = signal;
    result.scaler = full.scaler;
    result.transformation = full.transformation;
    result.features.clear();
    if (!result.failure.empty()) return result;
    result.features.reserve(signal.sample_indices.size());
    for (const auto i : signal.sample_indices)
        result.features.push_back(full.features.at(full_index[i]));
    return result;
}

// Geometry axes come from the search state; signal axes keep their own fitted state.
inline PackedBlockMetric ContinuationMetric(const PackedBlockMetric & geometry, const FeatureScaler & signal)
{
    auto metric = geometry;
    for (const auto column : ScalerFeatureIndices(signal))
    {
        if (column >= 4 && signal.columns[column].active)
        {
            metric.retained[metric.dimensions] = metric.dimensions;
            metric.scales[metric.dimensions++] = std::sqrt(kStressSignal.weights.own_signal);
        }
    }
    return metric;
}

inline FeatureVector ContinuationPoint(const FeatureVector & geometry, const PackedBlockMetric & gm,
    const FeatureVector & signal, const FeatureScaler & scaler)
{
    auto point = gm.Pack(geometry);
    auto offset = gm.dimensions;
    std::size_t packed{};
    for (const auto column : ScalerFeatureIndices(scaler))
    {
        if (!scaler.columns[column].active) continue;
        if (column >= 4) point[offset++] = signal[packed];
        ++packed;
    }
    return point;
}

inline std::size_t OriginalGeometryRank(const FoldTraining & full, const PackedBlockMetric & metric,
    const FeatureVector & query, const KnnNeighbor & candidate)
{
    const auto coordinates = metric.Pack(query);
    std::size_t rank = 1;
    for (std::size_t i = 0; i < full.features.size(); ++i)
    {
        const auto point = metric.Pack(full.features[i]);
        double distance{};
        for (std::size_t axis = 0; axis < metric.dimensions; ++axis)
        {
            const auto delta = coordinates[axis] - point[axis];
            distance += delta * delta;
        }
        rank += std::pair{distance, full.sample_indices[i]} <
                std::pair{candidate.squared_distance, candidate.sample_index};
    }
    return rank;
}

struct TolerantKnnResult
{
    // M1 and M2 share the eligible empirical prior.
    std::vector<ClassificationPrediction> m1, m2, matched_m1, matched_m2;
    std::vector<KnnNeighbors> candidates_m1, candidates_m2;
    std::vector<std::size_t> last_rank, original_eligible;
    FoldTraining qualified_geometry;
    double preprocessing_seconds{}, search_seconds{}, rerank_seconds{}, voting_seconds{};
};

inline TolerantKnnResult PredictTolerant(const GeometrySignalCohort & train, const GeometrySignalCohort & test,
    const GeometrySignalFold & fold, std::span<const std::size_t> targets, std::span<const Element> classes,
    int jobs)
{
    using Clock = std::chrono::steady_clock;
    auto start = Clock::now();
    const auto elapsed = [&] { return std::chrono::duration<double>(Clock::now() - start).count(); };
    constexpr auto kg = kStressSignal.kg;
    TolerantKnnResult result;
    const auto & geometry = fold.blocks[0];
    const auto & signal = fold.blocks[2];
    const auto size = train.data.samples.size();
    const auto eligible = TrainingRowIndex(signal.training, size);
    const auto geometry_index = TrainingRowIndex(geometry.training, size);
    const auto unavailable = signal.training.sample_indices.size() < kg
        ? "insufficient-eligible-geometry-candidates" : signal.training.failure;
    auto & qualified = result.qualified_geometry;
    qualified = geometry.training.sample_indices == signal.training.sample_indices ? geometry.training :
        FitGeometrySignalBlock(train, signal.training.sample_indices, classes, 0);
    const auto gm1 = PackedMetric(qualified.scaler, {});
    const auto gm2 = PackedMetric(geometry.training.scaler, {});
    const auto model1 = FitBlockKnn(qualified, gm1);
    const auto restricted = geometry.training.failure.empty()
        ? RestrictGeometry(geometry.training, signal.training, geometry_index) : geometry.training;
    const auto model2 = FitBlockKnn(restricted, gm2);
    const auto queries1 = model1 ? PrepareFoldQueries(test.geometry, targets, qualified.scaler,
        qualified.transformation) : std::vector<FoldQuery>{};
    const auto metric1 = PackedMetric(signal.training.scaler, kStressSignal.weights);
    const auto metric2 = ContinuationMetric(gm2, signal.training.scaler);
    std::vector<FeatureVector> points;
    if (model2)
    {
        points.reserve(signal.training.features.size());
        for (std::size_t i = 0; i < signal.training.features.size(); ++i)
            points.push_back(ContinuationPoint(restricted.features[i], gm2,
                signal.training.features[i], signal.training.scaler));
    }
    const auto prior = FitVoteMeasure(train.data, signal.training, false);
    result.preprocessing_seconds = elapsed();
    start = Clock::now();
    const auto count = targets.size();
    const auto candidates = [&](const auto & model, const auto & metric, const auto & queries) {
        if (unavailable.empty() && model) return SearchBlockKnn(*model, metric, queries, kg, jobs);
        const auto failure = !unavailable.empty() ? unavailable :
            !geometry.training.failure.empty() ? geometry.training.failure : "no-active-geometry-distances";
        return std::vector<KnnNeighbors>(count, KnnNeighbors{{}, failure});
    };
    result.candidates_m1 = candidates(model1, gm1, queries1);
    result.candidates_m2 = signal.training.sample_indices == geometry.training.sample_indices &&
        geometry.training.failure.empty() ? result.candidates_m1 : candidates(model2, gm2, geometry.queries);
    result.last_rank.resize(count);
    result.original_eligible.resize(count);
#ifdef USE_OPENMP
    #pragma omp parallel for num_threads(jobs) schedule(static)
#endif
    for (std::size_t i = 0; i < count; ++i)
    {
        if (fold.geometry_neighbors.empty()) continue;
        const auto & full = fold.geometry_neighbors[i];
        if (!full.failure.empty())
        {
            result.candidates_m2[i] = {{}, full.failure};
            continue;
        }
        const auto & orig = full.rows;
        const auto prefix = std::span(orig).first(std::min(kg, orig.size()));
        result.original_eligible[i] = static_cast<std::size_t>(std::ranges::count_if(prefix, [&](const auto & row) {
            return eligible[row.sample_index] < signal.training.sample_indices.size();
        }));
        if (result.candidates_m2[i].rows.empty() || orig.size() < kg) continue;
        result.last_rank[i] = result.original_eligible[i] == kg ? kg :
            OriginalGeometryRank(geometry.training, gm2, *geometry.queries[i].features,
                result.candidates_m2[i].rows.back());
    }
    result.search_seconds = elapsed();
    start = Clock::now();
    std::vector<KnnNeighbors> ranks1(count), ranks2(count);
#ifdef USE_OPENMP
    #pragma omp parallel for num_threads(jobs) schedule(static)
#endif
    for (std::size_t i = 0; i < count; ++i)
    {
        const auto & c1 = result.candidates_m1[i];
        const auto & c2 = result.candidates_m2[i];
        if (!EligibleFeatures(test.geometry, targets[i]))
        {
            ranks1[i].failure = ranks2[i].failure = "query-geometry-unavailable";
            continue;
        }
        if (!EligibleFeatures(test.ForMask(2), targets[i]))
        {
            ranks1[i].failure = ranks2[i].failure = "query-signal-unavailable";
            continue;
        }
        const auto * query = signal.queries.empty() ? nullptr : &signal.queries[i];
        ranks1[i] = Rerank(c1, kg, kStressSignal.k, query, signal.training.features, eligible,
            metric1, kStressSignal.weights);
        auto combined = query ? *query : FoldQuery{};
        if (combined.features && !c2.rows.empty())
            combined.features = ContinuationPoint(*geometry.queries[i].features, gm2,
                *query->features, signal.training.scaler);
        ranks2[i] = Rerank(c2, kg, kStressSignal.k, query ? &combined : nullptr, points, eligible,
            metric2, kStressSignal.weights);
    }
    result.rerank_seconds = elapsed();
    start = Clock::now();
    const auto vote = [&](const auto & model, const auto & rank, auto & output) {
        output.reserve(count);
        for (const auto & neighbors : rank)
        {
            if (!neighbors.failure.empty()) output.push_back({.failure = neighbors.failure});
            else output.push_back(AdjustedDecision(BalanceVotes(*model, neighbors, kStressSignal.k,
                prior, false, kStressSignal.alpha)));
        }
    };
    vote(model1, ranks1, result.m1);
    vote(model2, ranks2, result.m2);
    // M1's control uses the same eligible pool even when it cannot supply the integrated kg.
    const auto matched1 = model1 && qualified.features.size() >= kStressGeometry.k && qualified.features.size() < kg ?
        SearchBlockKnn(*model1, gm1, queries1, kStressGeometry.k, jobs) : result.candidates_m1;
    vote(model1, matched1, result.matched_m1);
    vote(model2, result.candidates_m2, result.matched_m2);
    result.voting_seconds = elapsed();
    return result;
}

} // namespace rhbm_gem::core::classifier::study

#pragma once

#include "GeometrySignalStudy.hpp"

#include <ostream>

namespace rhbm_gem::core::classifier::study {

inline constexpr GeometrySignalCandidate kStressGeometry{{},15,0,.5};
inline constexpr GeometrySignalCandidate kStressSignal{{0.,.1},15,51,.5};

inline std::optional<double> GeometryVoteMargin(std::span<const double> scores)
{
    if (scores.size() < 2) return std::nullopt;
    double first{}, second{};
    for (const auto score : scores)
    {
        if (score > first) { second = first; first = score; }
        else if (score > second) second = score;
    }
    return first - second;
}

struct GeometryStressResult
{
    GeometrySignalFold fold;
    std::vector<KnnNeighbors> reranked;
    std::vector<ClassificationPrediction> natural, geometry, common_geometry, integrated, common_integrated;
    std::vector<std::optional<double>> adjusted_margin;
};

inline GeometryStressResult PredictGeometryStress(const GeometrySignalCohort & train,
    const GeometrySignalCohort & test, std::span<const std::size_t> training, std::span<const std::size_t> targets,
    std::span<const Element> classes, int jobs)
{
    auto fold = PrepareGeometrySignalFold(train, test, training, targets, classes, jobs, 0b0101);
    const auto & geometry = fold.blocks[0].training;
    const auto & signal = fold.blocks[2].training;
    auto reranked = GeometrySignalRank(fold, kStressSignal, train.data.samples.size(), jobs);
    auto natural = SignalVotes(fold.geometry_model, fold.geometry_neighbors, targets.size(), 3);
    const auto measure = FitVoteMeasure(train.data, geometry, false);
    std::vector<ClassificationPrediction> baseline(targets.size());
    std::vector<std::optional<double>> adjusted_margin(targets.size());
    for (std::size_t q = 0; q < targets.size() && fold.geometry_model; ++q)
    {
        const auto vote = BalanceVotes(*fold.geometry_model, fold.geometry_neighbors[q], kStressGeometry.k,
            measure, false, kStressGeometry.alpha);
        baseline[q] = AdjustedDecision(vote);
        adjusted_margin[q] = GeometryVoteMargin(vote.scores);
    }
    const auto signal_measure = FitVoteMeasure(train.data, signal, false);
    auto integrated = GeometrySignalVotes(fold.geometry_model, reranked, targets.size(),kStressSignal,signal_measure);

    auto common_geometry = baseline;
    auto common_integrated = integrated;
    if (geometry.sample_indices != signal.sample_indices)
    {
        // The same geometry rule fitted to the exact eligible training identities of GS.
        const auto common = PrepareGeometrySignalFold(train, test, signal.sample_indices, targets, classes, jobs, 1);
        common_geometry = GeometrySignalVotes(common.geometry_model, common.geometry_neighbors, targets.size(),
            kStressGeometry, FitVoteMeasure(train.data, common.blocks[0].training, false));
        const auto common_rank = RankConditional(fold.blocks[2],common.geometry_neighbors,
            TrainingRowIndex(signal,train.data.samples.size()),kStressSignal.kg,kStressSignal.k,kStressSignal.weights,jobs);
        common_integrated = GeometrySignalVotes(common.geometry_model,common_rank,targets.size(),kStressSignal,signal_measure);
    }
    return {std::move(fold), std::move(reranked), std::move(natural), std::move(baseline),
        std::move(common_geometry), std::move(integrated), std::move(common_integrated), std::move(adjusted_margin)};
}

} // namespace rhbm_gem::core::classifier::study

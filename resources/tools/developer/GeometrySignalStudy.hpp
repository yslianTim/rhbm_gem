#pragma once

#include "BalancedSignalStudy.hpp"
#include "ConditionalKnnStudy.hpp"
#include "DerivedSignalStudy.hpp"

namespace rhbm_gem::core::classifier::study {

struct GeometrySignalCohort
{
    const ClassificationDataset & data;
    ClassificationDataset geometry;
    ClassificationDataset without_peeling, with_peeling;

    GeometrySignalCohort(const ClassificationDataset & dataset,
        const ClassificationDataset::ResearchFeatures & geometry_features,
        std::span<const DerivedSignalRecord> records, std::span<const SignalColumn> signal)
        : data(dataset), geometry(dataset), without_peeling(signal.empty() ? WithoutPeeling(dataset) :
            WithSignalBlock(dataset, records, signal, false)), with_peeling(signal.empty() ? dataset :
            WithSignalBlock(dataset, records, signal, true))
    {
        geometry.population = ClassificationDataset::Population::ReferenceFeatures;
        geometry.research = geometry_features;
    }

    const ClassificationDataset & ForMask(std::size_t mask) const
    {
        if (mask == 0) return geometry;
        if (mask == 1) return data;
        if (mask == 2) return without_peeling;
        return with_peeling;
    }
};

struct GeometrySignalCandidate
{
    BlockWeights weights;
    std::size_t k, kg;
    double alpha{};
};

struct GeometrySignalSelection
{
    GeometrySignalCandidate candidate;
    double score;
};

struct GeometrySignalFold
{
    std::array<BlockFold,4> blocks;
    std::optional<KnnClassifier> geometry_model;
    std::vector<KnnNeighbors> geometry_neighbors;
};

inline FoldTraining FitGeometrySignalBlock(const GeometrySignalCohort & train,
    std::span<const std::size_t> training, std::span<const Element> classes, std::size_t mask)
{
    using Rep = FeatureRepresentation;
    constexpr std::array reps{Rep::F1, Rep::F2, Rep::F6, Rep::F6};
    return PrepareFoldTraining(train.ForMask(mask), training, classes, reps.at(mask),
        mask >= 2 ? TransformationPolicy::T2 : TransformationPolicy::T0);
}

inline GeometrySignalFold PrepareGeometrySignalFold(const GeometrySignalCohort & train,
    const GeometrySignalCohort & test, std::span<const std::size_t> training, std::span<const std::size_t> queries,
    std::span<const Element> classes, int jobs, unsigned needed = 0b1111)
{
    GeometrySignalFold result;
    for (std::size_t mask = 0; mask < result.blocks.size(); ++mask)
    {
        if (!(needed & (1u << mask))) continue;
        auto & block = result.blocks[mask];
        block.training = FitGeometrySignalBlock(train, training, classes, mask);
        if (block.training.failure.empty())
            block.queries = PrepareFoldQueries(test.ForMask(mask), queries, block.training.scaler, block.training.transformation);
    }
    if (!(needed & 1u)) return result;
    const auto & block = result.blocks[0];
    const auto metric = PackedMetric(block.training.scaler, {});
    result.geometry_model = FitBlockKnn(block.training, metric);
    if (result.geometry_model)
        result.geometry_neighbors = SearchBlockKnn(*result.geometry_model, metric, block.queries,
            std::min(kGeometryCandidates.back(), block.training.features.size()), jobs);
    return result;
}

inline std::vector<ClassificationPrediction> SignalVotes(const std::optional<KnnClassifier> & model,
    std::span<const KnnNeighbors> neighbors, std::size_t count, std::size_t k)
{
    std::vector<ClassificationPrediction> result(count);
    if (model)
        for (std::size_t i = 0; i < count; ++i) result[i] = model->Vote(neighbors[i], k);
    else
        for (auto & vote : result) vote.failure = "invalid-training-block";
    return result;
}

inline std::vector<KnnNeighbors> GeometrySignalRank(const GeometrySignalFold & fold,
    GeometrySignalCandidate candidate, std::size_t train_size, int jobs)
{
    const auto & block = fold.blocks[BlockMask(candidate.weights)];
    if (candidate.kg)
        return RankConditional(block, fold.geometry_neighbors, TrainingRowIndex(block.training, train_size),
            candidate.kg, candidate.k, candidate.weights, jobs);
    if (candidate.weights == BlockWeights{}) return fold.geometry_neighbors;
    return {};
}

inline std::vector<ClassificationPrediction> GeometrySignalVotes(const std::optional<KnnClassifier> & model,
    std::span<const KnnNeighbors> neighbors, std::size_t count, GeometrySignalCandidate candidate,
    const VoteMeasure & measure)
{
    if (!model || candidate.alpha == 0.) return SignalVotes(model, neighbors, count, candidate.k);
    std::vector<ClassificationPrediction> result(count);
    for (std::size_t i = 0; i < count; ++i)
        result[i] = AdjustedDecision(BalanceVotes(*model, neighbors[i], candidate.k, measure, false, candidate.alpha));
    return result;
}

inline void EvaluateGeometrySignalBlocks(std::ostream & output, const GeometrySignalCohort & train,
    const GeometrySignalCohort & test, std::span<const Element> classes, std::string_view condition,
    std::string_view policy, std::string_view representation, int jobs,
    std::array<std::optional<GeometrySignalSelection>, 2> * final_parameters = nullptr,
    std::span<const double> alphas = {})
{
    constexpr std::array unadjusted{0.};
    const bool integrated = !alphas.empty();
    if (!integrated) alphas = unadjusted;
    const auto groups = BuildIndependentGroups(train.data);
    const auto tests = BuildIndependentGroups(test.data);
    auto trials = BuildGroupedFolds(groups);
    if (final_parameters)
    {
        NestedGroupedFold final;
        final.outer.held_out_group = groups.size();
        for (const auto & fold : trials) final.inner.push_back(fold.outer);
        trials.push_back(std::move(final));
    }
    const auto weights_grid = BlockGrid();
    std::vector<GeometrySignalCandidate> candidates;
    for (const auto w : weights_grid)
        for (const auto k : kKnnCandidates)
            for (const auto alpha : alphas) candidates.push_back({w,k,0,alpha});
    const auto weighted_count = candidates.size();
    for (const auto w : kConditionalWeights)
        for (const auto k : kKnnCandidates)
            for (const auto kg : kGeometryCandidates)
                if (k <= kg)
                    for (const auto alpha : alphas) candidates.push_back({w,k,kg,alpha});
    for (const auto & nested : trials)
    {
        std::vector<std::vector<std::optional<double>>> scores(candidates.size());
        const auto accumulate = [&](const auto & fold, const auto & test_data, auto queries)
        {
            std::array<VoteMeasure, 4> votes;
            if (integrated)
                for (std::size_t i = 0; i < votes.size(); ++i)
                    votes[i] = FitVoteMeasure(train.data, fold.blocks[i].training, false);
            std::size_t offset{};
            for (const auto weights : weights_grid)
            {
                const auto & block = fold.blocks[BlockMask(weights)];
                const auto metric = PackedMetric(block.training.scaler, weights);
                const auto model = weights == BlockWeights{} ? fold.geometry_model : FitBlockKnn(block.training, metric);
                const auto neighbors = weights == BlockWeights{} ? fold.geometry_neighbors : model ?
                    SearchBlockKnn(*model, metric, block.queries, std::min(kKnnCandidates.front(), block.training.features.size()), jobs) :
                    std::vector<KnnNeighbors>{};
                for (const auto k : kKnnCandidates)
                {
                    for (const auto alpha : alphas)
                    {
                        const auto values = GeometrySignalVotes(model, neighbors, queries.size(), {weights,k,0,alpha},
                            votes[BlockMask(weights)]);
                        const auto m = ComputeClassificationMetrics(EvaluationObservations(test_data, classes, queries, values), classes.size());
                        scores[offset++].push_back(m.predicted ? m.end_to_end_balanced_accuracy : std::nullopt);
                    }
                }
            }
            std::array<std::vector<KnnNeighbors>,kGeometryCandidates.size()> ranked;
            std::optional<BlockWeights> current;
            for (std::size_t i = weighted_count; i < candidates.size(); ++i)
            {
                const auto c = candidates[i];
                if (current != c.weights)
                {
                    for (auto & rows : ranked) rows.clear();
                    current = c.weights;
                }
                const auto index = static_cast<std::size_t>(
                    std::ranges::find(kGeometryCandidates, c.kg) - kGeometryCandidates.begin());
                auto & rank = ranked[index];
                if (rank.empty())
                    rank = GeometrySignalRank(fold, {c.weights,std::min(c.kg,kKnnCandidates.front()),c.kg},
                        train.data.samples.size(), jobs);
                const auto values = GeometrySignalVotes(fold.geometry_model, rank, queries.size(), c, votes[BlockMask(c.weights)]);
                const auto m = ComputeClassificationMetrics(EvaluationObservations(test_data, classes, queries, values), classes.size());
                scores[i].push_back(m.predicted ? m.end_to_end_balanced_accuracy : std::nullopt);
            }
        };
        for (const auto & inner : nested.inner)
            accumulate(PrepareGeometrySignalFold(train, train, inner.training, inner.test, classes, jobs),
                train.data, std::span(inner.test));
        const auto pick = [&](auto predicate) -> std::optional<std::size_t> {
            auto eligible = scores;
            for (std::size_t i = 0; i < eligible.size(); ++i)
                if (!predicate(candidates[i])) eligible[i].clear();
            return SelectGroupedCandidate(eligible, nested.inner.size());
        };
        if (nested.outer.held_out_group == groups.size())
        {
            for (const bool conditional : {false, true})
                if (const auto selected = pick([&](auto c) { return bool(c.kg) == conditional; }))
                    (*final_parameters)[conditional] = GeometrySignalSelection{
                        candidates[*selected], SummarizeGroups(scores[*selected]).mean.value()};
            continue;
        }
        const auto & group = groups[nested.outer.held_out_group].id;
        const auto held_out = std::ranges::find(tests, group, &IndependentGroup::id);
        if (held_out == tests.end()) throw std::invalid_argument("Missing paired geometry-degraded group.");
        const auto targets = std::span(held_out->samples);
        const auto outer = PrepareGeometrySignalFold(train, test, nested.outer.training, targets, classes, jobs);
        const auto predict = [&](GeometrySignalCandidate c, std::array<double,3> * sums = nullptr,
            std::size_t * pairs = nullptr) {
            const auto & block = outer.blocks[BlockMask(c.weights)];
            const auto votes = c.alpha == 0. ? VoteMeasure{} : FitVoteMeasure(train.data, block.training, false);
            const auto metric = PackedMetric(block.training.scaler,c.weights);
            const auto candidate_search = c.kg || c.weights == BlockWeights{};
            const auto model = candidate_search ? outer.geometry_model : FitBlockKnn(block.training,metric);
            const auto nearest = candidate_search ? GeometrySignalRank(outer,c,train.data.samples.size(),jobs) :
                model ? SearchBlockKnn(*model,metric,block.queries,c.k,jobs) : std::vector<KnnNeighbors>{};
            auto predictions = GeometrySignalVotes(model,nearest,targets.size(),c,votes);
            if (sums && pairs)
            {
                const auto training_rows = TrainingRowIndex(block.training, train.data.samples.size());
                std::array<std::size_t, kLocalFittingFeatureCount> contribution_block{};
                std::size_t packed{};
                for (const auto column : ScalerFeatureIndices(block.training.scaler))
                    if (block.training.scaler.columns[column].active)
                        contribution_block[packed++] = column < 2 ? 0 : column < 4 ? 1 : 2;
                for (std::size_t i = 0; i < predictions.size(); ++i)
                {
                    if (!predictions[i].predicted_class || !ClassIndex(classes, test.data.samples[targets[i]].element)) continue;
                    for (const auto & neighbor : std::span(nearest[i].rows).first(c.k))
                    {
                        const auto & point = block.training.features[training_rows[neighbor.sample_index]];
                        for (std::size_t axis = 0; axis < metric.dimensions; ++axis)
                        {
                            const auto coordinate = metric.retained[axis];
                            const auto gap = ((*block.queries[i].features)[coordinate] - point[coordinate]) * metric.scales[axis];
                            (*sums)[contribution_block[coordinate]] += gap * gap;
                        }
                        ++*pairs;
                    }
                }
            }
            return predictions;
        };
        const auto b = pick([](auto c) { return !c.kg && c.weights == BlockWeights{} && c.alpha == 0.; });
        const auto fallback = GeometrySignalCandidate{{},kKnnFallback,0};
        const auto baseline = predict(b ? candidates[*b] : fallback);
        const auto base_scores = ComputeClassificationMetrics(
            EvaluationObservations(test.geometry, classes, targets, baseline), classes.size());
        for (const auto method : {"geometry","geometry-balanced","peeling","weighted","conditional","weighted-signal","conditional-signal"})
        {
            const std::string_view name(method);
            if (name == "geometry-balanced" && !integrated) continue;
            const auto selected = pick([&](auto c) {
                if (name.starts_with("geometry"))
                    return !c.kg && c.weights == BlockWeights{} && (name == "geometry-balanced" ? c.alpha > 0. : c.alpha == 0.);
                if (name == "peeling") return !c.kg && c.weights.peeling > 0. && c.weights.own_signal == 0.;
                return bool(c.kg) == name.starts_with("conditional") &&
                    (!name.ends_with("-signal") || c.weights.own_signal > 0.);
            });
            const auto candidate = selected ? candidates[*selected] : fallback;
            std::array<double,3> distances{};
            std::size_t distance_pairs{};
            const auto values = !integrated && name == "geometry" ? baseline : predict(candidate,
                integrated ? &distances : nullptr, integrated ? &distance_pairs : nullptr);
            const auto matched = integrated ? predict({{},candidate.k,0,candidate.alpha}) : std::vector<ClassificationPrediction>{};
            const auto & comparison = integrated ? matched : baseline;
            const auto observations = EvaluationObservations(test.ForMask(BlockMask(candidate.weights)), classes, targets, values);
            const auto m = ComputeClassificationMetrics(observations, classes.size());
            const auto reference_score = integrated ? ComputeClassificationMetrics(
                EvaluationObservations(test.geometry, classes, targets, comparison), classes.size()) : base_scores;
            std::vector<MetricObservation> common, common_geometry;
            CorrectionCounts correction;
            std::size_t candidate_truth_present{}, candidate_total{};
            std::size_t reranked_truth_present{}, geometry_correct_unavailable{}, geometry_incorrect_unavailable{};
            std::size_t geometry_unavailable_signal_correct{}, geometry_unavailable_signal_incorrect{}, both_unavailable{};
            CorrectionCounts paired;
            for (std::size_t i = 0; i < targets.size(); ++i)
                if (const auto truth = ClassIndex(classes, test.data.samples[targets[i]].element))
                {
                    const auto before = comparison[i].predicted_class, after = values[i].predicted_class;
                    correction.Add(*truth,before,after);
                    if (integrated)
                    {
                        geometry_correct_unavailable += before == truth && !after;
                        geometry_incorrect_unavailable += before.has_value() && before != truth && !after;
                        geometry_unavailable_signal_correct += !before && after == truth;
                        geometry_unavailable_signal_incorrect += !before && after.has_value() && after != truth;
                        both_unavailable += !before && !after;
                        if (before && after) paired.Add(*truth,before,after);
                        reranked_truth_present += after && values[i].probabilities[*truth] > 0.;
                    }
                    if (EligibleFeatures(test.ForMask(3), targets[i]))
                    {
                        common.push_back(observations[i]);
                        common_geometry.push_back({truth,true,true,&comparison[i]});
                    }
                    if (candidate.kg && !outer.geometry_neighbors.empty())
                    {
                        const auto & neighbors = outer.geometry_neighbors[i].rows;
                        const auto pool = std::span(neighbors).first(std::min(candidate.kg, neighbors.size()));
                        candidate_truth_present += std::ranges::any_of(pool, [&](const auto & n) {return n.label == *truth;});
                        ++candidate_total;
                    }
                }
            output << condition << ',' << policy << ',' << representation << ',' << group << ',' << method << ','
                << candidate.k << ',' << candidate.kg << ',' << candidate.weights.peeling << ',' << candidate.weights.own_signal
                << ',' << m.target << ',' << m.complete << ',' << m.predicted << ',';
            if (m.end_to_end_balanced_accuracy) output << *m.end_to_end_balanced_accuracy;
            output << ',';
            if (m.end_to_end_balanced_accuracy && reference_score.end_to_end_balanced_accuracy)
                output << *m.end_to_end_balanced_accuracy - *reference_score.end_to_end_balanced_accuracy;
            output << ',' << correction.corrected << ',' << correction.introduced << ',';
            if (m.elements[1].end_to_end_recall) output << *m.elements[1].end_to_end_recall;
            output << ',';
            if (classes.size() == 4 && m.elements[3].end_to_end_recall) output << *m.elements[3].end_to_end_recall;
            const auto common_m = ComputeClassificationMetrics(common, classes.size());
            const auto common_g = ComputeClassificationMetrics(common_geometry, classes.size());
            output << ',' << bool(selected) << ',' << common.size() << ',';
            if (common_m.end_to_end_balanced_accuracy) output << *common_m.end_to_end_balanced_accuracy;
            output << ',';
            if (common_g.end_to_end_balanced_accuracy) output << *common_g.end_to_end_balanced_accuracy;
            output << ',' << candidate_truth_present << ',' << candidate_total;
            if (integrated)
            {
                output << ',' << candidate.alpha << ',';
                if (reference_score.end_to_end_balanced_accuracy) output << *reference_score.end_to_end_balanced_accuracy;
                output << ',' << reranked_truth_present << ',' << paired.both_correct << ',' << paired.both_incorrect
                    << ',' << paired.corrected << ',' << paired.introduced
                    << ',' << geometry_correct_unavailable << ',' << geometry_incorrect_unavailable
                    << ',' << geometry_unavailable_signal_correct << ',' << geometry_unavailable_signal_incorrect
                    << ',' << both_unavailable << ',' << distance_pairs;
                for (const auto distance : distances) output << ',' << distance;
                output << ',';
                if (m.elements[1].precision) output << *m.elements[1].precision;
                output << ',';
                if (classes.size() == 4 && m.elements[3].precision) output << *m.elements[3].precision;
            }
            output << '\n';
        }
    }
}

} // namespace rhbm_gem::core::classifier::study

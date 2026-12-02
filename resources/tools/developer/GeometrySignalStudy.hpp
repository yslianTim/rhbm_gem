#pragma once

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

inline void EvaluateGeometrySignalBlocks(std::ostream & output, const GeometrySignalCohort & train,
    const GeometrySignalCohort & test, std::span<const Element> classes, std::string_view condition,
    std::string_view policy, std::string_view representation, int jobs,
    std::array<std::optional<GeometrySignalSelection>, 2> * final_parameters = nullptr)
{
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
        for (const auto k : kKnnCandidates) candidates.push_back({w,k,0});
    const auto weighted_count = candidates.size();
    for (const auto w : kConditionalWeights)
        for (const auto k : kKnnCandidates)
            for (const auto kg : kGeometryCandidates)
                if (k <= kg) candidates.push_back({w,k,kg});
    for (const auto & nested : trials)
    {
        std::vector<std::vector<std::optional<double>>> scores(candidates.size());
        const auto accumulate = [&](const auto & fold, const auto & test_data, auto queries)
        {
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
                    const auto values = SignalVotes(model, neighbors, queries.size(), k);
                    const auto m = ComputeClassificationMetrics(EvaluationObservations(test_data, classes, queries, values), classes.size());
                    scores[offset++].push_back(m.predicted ? m.end_to_end_balanced_accuracy : std::nullopt);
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
                const auto values = SignalVotes(fold.geometry_model, rank, queries.size(), c.k);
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
        const auto predict = [&](GeometrySignalCandidate c) {
            if (c.kg || c.weights == BlockWeights{})
                return SignalVotes(outer.geometry_model, GeometrySignalRank(outer,c,train.data.samples.size(),jobs),
                    targets.size(),c.k);
            const auto & block = outer.blocks[BlockMask(c.weights)];
            const auto metric = PackedMetric(block.training.scaler,c.weights);
            const auto model = FitBlockKnn(block.training,metric);
            const auto nearest = model ? SearchBlockKnn(*model,metric,block.queries,c.k,jobs) : std::vector<KnnNeighbors>{};
            return SignalVotes(model,nearest,targets.size(),c.k);
        };
        const auto b = pick([](auto c) { return !c.kg && c.weights == BlockWeights{}; });
        const auto fallback = GeometrySignalCandidate{{},kKnnFallback,0};
        const auto baseline = predict(b ? candidates[*b] : fallback);
        const auto base_scores = ComputeClassificationMetrics(
            EvaluationObservations(test.geometry, classes, targets, baseline), classes.size());
        for (const auto method : {"geometry","peeling","weighted","conditional","weighted-signal","conditional-signal"})
        {
            const std::string_view name(method);
            const auto selected = pick([&](auto c) {
                if (name == "geometry") return !c.kg && c.weights == BlockWeights{};
                if (name == "peeling") return !c.kg && c.weights.peeling > 0. && c.weights.own_signal == 0.;
                return bool(c.kg) == name.starts_with("conditional") &&
                    (!name.ends_with("-signal") || c.weights.own_signal > 0.);
            });
            const auto candidate = selected ? candidates[*selected] : fallback;
            const auto values = name == "geometry" ? baseline : predict(candidate);
            const auto observations = EvaluationObservations(test.ForMask(BlockMask(candidate.weights)), classes, targets, values);
            const auto m = ComputeClassificationMetrics(observations, classes.size());
            std::vector<MetricObservation> common, common_geometry;
            CorrectionCounts correction;
            std::size_t candidate_truth_present{}, candidate_total{};
            for (std::size_t i = 0; i < targets.size(); ++i)
                if (const auto truth = ClassIndex(classes, test.data.samples[targets[i]].element))
                {
                    correction.Add(*truth,baseline[i].predicted_class,values[i].predicted_class);
                    if (EligibleFeatures(test.ForMask(3), targets[i]))
                    {
                        common.push_back(observations[i]);
                        common_geometry.push_back({truth,true,true,&baseline[i]});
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
            if (m.end_to_end_balanced_accuracy && base_scores.end_to_end_balanced_accuracy)
                output << *m.end_to_end_balanced_accuracy - *base_scores.end_to_end_balanced_accuracy;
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
            output << ',' << candidate_truth_present << ',' << candidate_total << '\n';
        }
    }
}

} // namespace rhbm_gem::core::classifier::study

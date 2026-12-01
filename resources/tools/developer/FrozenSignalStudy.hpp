#pragma once

#include "ConditionalKnnStudy.hpp"
#include "DerivedSignalStudy.hpp"

namespace rhbm_gem::core::classifier::study {

struct FrozenSignalPolicy
{
    FeatureRepresentation representation;
    TransformationPolicy transformation;
    std::optional<std::size_t> signal_layout;
    BlockWeights weights;
    std::size_t k{}, geometry_candidates{};
};

inline void RequireIndependentCohorts(const ClassificationDataset & development, const ClassificationDataset & test)
{
    ClassificationDataset combined;
    combined.sources = development.sources;
    combined.sources.insert(combined.sources.end(), test.sources.begin(), test.sources.end());
    for (const auto & source : combined.sources)
        if (source.validation_group.empty() || source.map_family.empty() || !source.metadata ||
            !source.metadata->model_sha256 || !source.metadata->map_sha256)
            throw std::invalid_argument("External confirmation requires complete source and family provenance.");
    for (const auto & group : BuildIndependentGroups(combined))
    {
        const bool train = group.sources.front() < development.sources.size();
        const bool holdout = group.sources.back() >= development.sources.size();
        if (train && holdout)
            throw std::invalid_argument("Development/holdout source or family overlap: " + group.id);
    }
}

inline std::vector<ClassificationPrediction> ApplyFrozenSignalPolicy(
    const ClassificationDataset & development_data, const ClassificationDataset & test_data,
    std::span<const DerivedSignalRecord> development_signal, std::span<const DerivedSignalRecord> test_signal,
    std::span<const Element> classes, const FrozenSignalPolicy & policy, int jobs)
{
    auto development = development_data, test = test_data;
    development.research.reset();
    test.research.reset();
    auto rep = policy.representation;
    const bool block = policy.weights != BlockWeights{} || policy.geometry_candidates != 0;
    if (!policy.k || jobs < 1 || jobs > 4 ||
        (policy.geometry_candidates && policy.k > policy.geometry_candidates))
        throw std::invalid_argument("Invalid frozen voting/search settings.");
    if (policy.signal_layout && block && policy.weights.own_signal > 0. &&
        policy.transformation != TransformationPolicy::T2)
        throw std::invalid_argument("The frozen relative signal block requires R1 preprocessing.");
    std::vector<std::size_t> train_indices(development.samples.size()), test_indices(test.samples.size());
    std::iota(train_indices.begin(), train_indices.end(), std::size_t{});
    std::iota(test_indices.begin(), test_indices.end(), std::size_t{});
    BlockFold geometry;
    if (policy.geometry_candidates)
    {
        geometry.training = PrepareFoldTraining(development, train_indices, classes, FeatureRepresentation::F1);
        if (geometry.training.failure.empty())
            geometry.queries = PrepareFoldQueries(test, test_indices, geometry.training.scaler, geometry.training.transformation);
    }
    if (policy.signal_layout)
    {
        const auto & layout = kSignalLayouts.at(*policy.signal_layout);
        if (block && policy.weights.own_signal > 0.)
        {
            const bool peeling = policy.weights.peeling > 0.;
            development.research = WithSignalBlock(development, development_signal, layout, peeling).research;
            test.research = WithSignalBlock(test, test_signal, layout, peeling).research;
        }
        else if (!block)
        {
            const bool robust = policy.transformation == TransformationPolicy::T2;
            development.research = SignalFeatureRows(development_signal, layout, robust);
            test.research = SignalFeatureRows(test_signal, layout, robust);
        }
    }
    else if (block && policy.weights.peeling == 0. && policy.weights.own_signal > 0.)
    {
        development = WithoutPeeling(development);
        test = WithoutPeeling(test);
    }
    if (block)
    {
        using Rep = FeatureRepresentation;
        constexpr std::array reps{Rep::F1,Rep::F2,Rep::F6,Rep::F6};
        rep = reps[BlockMask(policy.weights)];
    }
    std::vector<ClassificationPrediction> result(test.samples.size());
    BlockFold state;
    state.training = PrepareFoldTraining(development, train_indices, classes, rep, policy.transformation);
    if (!state.training.failure.empty())
    {
        for (auto & prediction : result) prediction.failure = state.training.failure;
        return result;
    }
    state.queries = PrepareFoldQueries(test, test_indices, state.training.scaler, state.training.transformation);
    if (policy.geometry_candidates)
    {
        const auto metric = PackedMetric(geometry.training.scaler,{});
        const auto model = FitBlockKnn(geometry.training, metric);
        if (!model)
        {
            for (auto & prediction : result) prediction.failure = geometry.training.failure;
            return result;
        }
        const auto neighbors = SearchBlockKnn(*model, metric, geometry.queries,
            std::min(policy.geometry_candidates, geometry.training.features.size()), jobs);
        const auto rank = RankConditional(state, neighbors, TrainingRowIndex(state.training, development.samples.size()),
            policy.geometry_candidates, policy.k, policy.weights, jobs);
        for (std::size_t i = 0; i < result.size(); ++i) result[i] = model->Vote(rank[i], policy.k);
    }
    else if (block)
    {
        const auto metric = PackedMetric(state.training.scaler, policy.weights);
        const auto model = FitBlockKnn(state.training, metric);
        if (!model)
        {
            for (auto & prediction : result) prediction.failure = "no-active-distances";
            return result;
        }
        const auto neighbors = SearchBlockKnn(*model, metric, state.queries,
            std::min(policy.k, state.training.features.size()), jobs);
        for (std::size_t i = 0; i < result.size(); ++i) result[i] = model->Vote(neighbors[i], policy.k);
    }
    else
    {
        const auto model = KnnClassifier::Fit(state.training.features, state.training.labels, state.training.sample_indices,
            state.training.scaler.dimensions, classes.size());
#ifdef USE_OPENMP
        #pragma omp parallel for num_threads(jobs) schedule(static)
#endif
        for (std::size_t i = 0; i < result.size(); ++i)
        {
            if (state.queries[i].features) result[i] = model.Predict(*state.queries[i].features, policy.k);
            else result[i].failure = state.queries[i].failure;
        }
    }
    return result;
}

} // namespace rhbm_gem::core::classifier::study

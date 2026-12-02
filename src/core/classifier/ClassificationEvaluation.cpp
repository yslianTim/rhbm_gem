#include "core/classifier/ClassificationEvaluation.hpp"
#include "core/classifier/KnnClassifier.hpp"

#include <algorithm>
#include <chrono>
#include <map>
#include <numeric>

namespace rhbm_gem::core::classifier {
namespace {

using Clock = std::chrono::steady_clock;

double Elapsed(Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

template<class Function>
void ForQueries(std::size_t count, int jobs, const Function & function)
{
#ifdef USE_OPENMP
    #pragma omp parallel for num_threads(jobs) schedule(static)
#else
    (void)jobs;
#endif
    for (std::size_t i = 0; i < count; ++i) function(i);
}

ClassificationPrediction Failed(std::string reason)
{
    return {std::nullopt, {}, {}, false, std::move(reason)};
}

ClassificationPrediction Majority(std::span<const std::size_t> counts)
{
    if (std::ranges::find(counts, 0u) != counts.end()) return Failed("missing-training-class");
    const auto winner = std::ranges::max_element(counts);
    const auto total = static_cast<double>(std::accumulate(counts.begin(), counts.end(), std::size_t{}));
    ClassificationPrediction prediction;
    prediction.predicted_class = static_cast<std::size_t>(winner - counts.begin());
    prediction.tie = std::ranges::count(counts, *winner) > 1;
    for (const auto count : counts) prediction.probabilities.push_back(static_cast<double>(count) / total);
    return prediction;
}

KnnClassifier FitKnn(const FoldTraining & training, EvaluationTimings & timings)
{
    const auto start = Clock::now();
    auto model = KnnClassifier::Fit(training.features, training.labels, training.sample_indices,
        training.scaler.dimensions, training.class_counts.size());
    timings.knn_fit_seconds += Elapsed(start);
    return model;
}

std::vector<KnnNeighbors> SearchKnn(const KnnClassifier & model, std::span<const FoldQuery> queries,
    std::size_t k, int jobs, EvaluationTimings & timings,
    std::span<const std::optional<std::size_t>> diagnostic_labels = {})
{
    const auto start = Clock::now();
    std::vector<KnnNeighbors> result(queries.size());
    ForQueries(queries.size(), jobs, [&](std::size_t i) {
        result[i] = queries[i].features ? model.Nearest(*queries[i].features, k,
            diagnostic_labels.empty() ? std::nullopt : diagnostic_labels[i]) : KnnNeighbors{{}, queries[i].failure};
    });
    timings.knn_prediction_seconds += Elapsed(start);
    return result;
}

void ScoreCandidate(CandidateResult & candidate, const ClassificationMetrics & metrics, bool end_to_end)
{
    if (end_to_end)
    {
        candidate.balanced_accuracy = metrics.end_to_end_balanced_accuracy;
        if (!candidate.balanced_accuracy) candidate.failure = "no-target-validation-rows";
        return;
    }
    if (!metrics.eligible) candidate.failure = "no-eligible-validation-rows";
    else if (metrics.eligible != metrics.predicted) candidate.failure = "incomplete-validation-predictions";
    else candidate.balanced_accuracy = metrics.balanced_accuracy;
}

struct DiscriminantParameters
{
    Classifier method;
    double alpha, lambda;
};

auto DiscriminantGrid()
{
    std::array<DiscriminantParameters, kDiscriminantAlphas.size() * kDiscriminantLambdas.size()> result{};
    std::size_t i{};
    for (const auto alpha : kDiscriminantAlphas)
        for (const auto lambda : kDiscriminantLambdas)
            result[i++] = {alpha == 0 ? Classifier::Lda : alpha == 1 ? Classifier::Qda : Classifier::Rda, alpha, lambda};
    return result;
}

std::vector<FoldQuery> TransformQueries(const ClassificationDataset & dataset, const GroupedFold & fold,
    const FoldTraining & training, EvaluationTimings & timings)
{
    const auto start = Clock::now();
    double nonlinear{};
    auto queries = PrepareFoldQueries(dataset, fold.test, training.scaler, training.transformation, &nonlinear);
    timings.scaling_seconds += Elapsed(start) - nonlinear;
    timings.transformation_application_seconds += nonlinear;
    return queries;
}

DiscriminantStatistics FitStatistics(const FoldTraining & training, EvaluationTimings & timings)
{
    const auto start = Clock::now();
    auto statistics = ComputeDiscriminantStatistics(training.features, training.labels,
        training.scaler.dimensions, training.class_counts.size());
    timings.class_statistics_seconds += Elapsed(start);
    return statistics;
}

RegularizedDiscriminantClassifier FitDiscriminant(const DiscriminantStatistics & statistics,
    const DiscriminantParameters & configuration, EvaluationTimings & timings)
{
    const auto start = Clock::now();
    auto model = RegularizedDiscriminantClassifier::Fit(statistics, configuration.alpha, configuration.lambda);
    timings.discriminant_fit_seconds += Elapsed(start);
    return model;
}

std::vector<ClassificationPrediction> VoteKnn(const KnnClassifier & model, std::span<const KnnNeighbors> neighbors,
    std::size_t k, EvaluationTimings & timings)
{
    const auto start = Clock::now();
    std::vector<ClassificationPrediction> predictions;
    predictions.reserve(neighbors.size());
    for (const auto & result : neighbors) predictions.push_back(model.Vote(result, k));
    timings.knn_prediction_seconds += Elapsed(start);
    return predictions;
}

void SetMetrics(FoldEvaluation & result, const ClassificationDataset & dataset,
    std::span<const Element> classes, const GroupedFold & fold)
{
    if (!result.failure.empty() && result.predictions.empty())
        result.predictions.assign(fold.test.size(), Failed(result.failure));
    result.metrics = ComputeClassificationMetrics(
        EvaluationObservations(dataset, classes, fold.test, result.predictions), classes.size());
}

} // namespace

std::string_view ClassifierName(Classifier method)
{
    switch (method)
    {
    case Classifier::Majority: return "majority";
    case Classifier::Knn: return "knn";
    case Classifier::Lda: return "regularized-lda";
    case Classifier::Qda: return "regularized-qda";
    case Classifier::Rda: return "rda";
    }
    throw std::invalid_argument("Unknown classifier.");
}

std::string_view PriorName(Classifier method, std::optional<PriorPolicy> prior)
{
    if (prior) return *prior == PriorPolicy::Uniform ? "uniform" : "empirical";
    return method == Classifier::Knn ? "training-neighborhood" : "training-frequency";
}

std::vector<MetricObservation> EvaluationObservations(const ClassificationDataset & dataset,
    std::span<const Element> classes, std::span<const std::size_t> samples,
    std::span<const ClassificationPrediction> predictions)
{
    std::vector<MetricObservation> rows;
    rows.reserve(samples.size());
    for (std::size_t i = 0; i < samples.size(); ++i)
    {
        const auto index = samples[i];
        const auto & sample = dataset.samples.at(index);
        rows.push_back({ClassIndex(classes, sample.element), CompleteFeatures(dataset, index),
            EligibleFeatures(dataset, index), &predictions[i]});
    }
    return rows;
}

ClassificationEvaluation EvaluateClassification(const ClassificationDataset & dataset,
    std::vector<Element> classes, int jobs, bool diagnostics, FeatureRepresentation representation,
    const ClassificationDesign * design, TransformationPolicy policy)
{
    if (jobs < 1 || jobs > 4) throw std::invalid_argument("Evaluation jobs must be between one and four.");
    const auto start = Clock::now();
    ClassificationEvaluation run;
    run.classes = CanonicalClasses(std::move(classes));
    run.groups = design ? design->groups : BuildIndependentGroups(dataset);
    run.folds = design ? design->folds : BuildGroupedFolds(run.groups);
    const bool end_to_end_selection = design && design->end_to_end_selection;
    auto & timings = run.timings;
    const auto grid = DiscriminantGrid();
    for (const auto & fold : run.folds)
    {
        const auto outer = fold.outer.held_out_group;
        std::vector<std::vector<std::optional<double>>> knn_scores(kKnnCandidates.size());
        std::array<std::vector<std::vector<std::optional<double>>>, kDiscriminantPriors.size()> rda_scores;
        for (auto & scores : rda_scores) scores.resize(grid.size());
        for (const auto & inner : fold.inner)
        {
            const auto training = PrepareFoldTraining(dataset, inner.training, run.classes, representation, policy);
            if (diagnostics)
                run.preprocessing.push_back({outer, inner.held_out_group, training.scaler,
                    training.transformation, training.sample_indices.size(), training.failure});
            timings.scaling_seconds += training.scaling_seconds;
            timings.transformation_fit_seconds += training.transformation_fit_seconds;
            timings.transformation_application_seconds += training.transformation_application_seconds;
            std::optional<KnnClassifier> model;
            std::vector<KnnNeighbors> neighbors;
            std::vector<FoldQuery> queries;
            if (training.failure.empty())
            {
                model = FitKnn(training, timings);
                queries = TransformQueries(dataset, inner, training, timings);
                neighbors = SearchKnn(*model, queries, std::min(kKnnCandidates.front(), training.features.size()), jobs, timings);
            }
            for (std::size_t i = 0; i < kKnnCandidates.size(); ++i)
            {
                const auto k = kKnnCandidates[i];
                CandidateResult candidate;
                candidate.method = Classifier::Knn;
                candidate.outer = outer;
                candidate.inner = inner.held_out_group;
                candidate.k = k;
                candidate.failure = training.failure;
                if (candidate.failure.empty() && k > training.features.size()) candidate.failure = "k-exceeds-training-size";
                if (candidate.failure.empty())
                {
                    const auto predictions = VoteKnn(*model, neighbors, k, timings);
                    const auto rows = EvaluationObservations(dataset, run.classes, inner.test, predictions);
                    const auto metrics = ComputeClassificationMetrics(rows, run.classes.size());
                    ScoreCandidate(candidate, metrics, end_to_end_selection);
                    if (diagnostics)
                    {
                        candidate.macro_f1 = metrics.macro_f1;
                        for (const auto & element : metrics.elements) candidate.recall.push_back(element.recall);
                    }
                }
                knn_scores[i].push_back(candidate.balanced_accuracy);
                run.candidates.push_back(std::move(candidate));
            }
            const auto statistics = training.failure.empty() ? FitStatistics(training, timings) : DiscriminantStatistics{};
            for (std::size_t config = 0; config < grid.size(); ++config)
            {
                const auto & parameters = grid[config];
                std::string failure = training.failure;
                std::array<std::vector<ClassificationPrediction>, kDiscriminantPriors.size()> predictions;
                if (failure.empty())
                {
                    const auto discriminant = FitDiscriminant(statistics, parameters, timings);
                    failure = discriminant.Failure();
                    if (failure.empty())
                    {
                        const auto prediction_start = Clock::now();
                        for (auto & rows : predictions) rows.resize(queries.size());
                        ForQueries(queries.size(), jobs, [&](std::size_t i) {
                            const auto & query = queries[i];
                            if (query.features)
                            {
                                auto pair = discriminant.PredictPriors(*query.features);
                                for (std::size_t prior = 0; prior < pair.size(); ++prior)
                                    predictions[prior][i] = std::move(pair[prior]);
                            }
                            else for (auto & rows : predictions) rows[i] = Failed(query.failure);
                        });
                        timings.discriminant_prediction_seconds += Elapsed(prediction_start);
                    }
                }
                for (std::size_t prior = 0; prior < kDiscriminantPriors.size(); ++prior)
                {
                    CandidateResult candidate;
                    candidate.method = parameters.method;
                    candidate.outer = outer;
                    candidate.inner = inner.held_out_group;
                    candidate.alpha = parameters.alpha;
                    candidate.lambda = parameters.lambda;
                    candidate.prior = kDiscriminantPriors[prior];
                    candidate.failure = failure;
                    if (failure.empty())
                    {
                        const auto rows = EvaluationObservations(dataset, run.classes, inner.test, predictions[prior]);
                        ScoreCandidate(candidate, ComputeClassificationMetrics(rows, run.classes.size()), end_to_end_selection);
                    }
                    rda_scores[prior][config].push_back(candidate.balanced_accuracy);
                    run.candidates.push_back(std::move(candidate));
                }
            }
        }

        const auto selected = SelectGroupedCandidate(knn_scores, fold.inner.size());
        auto training = PrepareFoldTraining(dataset, fold.outer.training, run.classes, representation, policy);
        if (diagnostics)
            run.preprocessing.push_back({outer, std::nullopt, training.scaler,
                training.transformation, training.sample_indices.size(), training.failure});
        timings.scaling_seconds += training.scaling_seconds;
        timings.transformation_fit_seconds += training.transformation_fit_seconds;
        timings.transformation_application_seconds += training.transformation_application_seconds;
        auto queries = training.failure.empty() ? TransformQueries(dataset, fold.outer, training, timings) :
            std::vector<FoldQuery>{};
        const auto fallback = fold.inner.empty() ? "fallback-insufficient-independent-groups" :
            "fallback-no-valid-inner-candidate";
        FoldEvaluation majority, knn;
        majority.method = Classifier::Majority;
        knn.method = Classifier::Knn;
        majority.group = knn.group = outer;
        majority.training_counts = knn.training_counts = training.class_counts;
        knn.scaler = training.scaler;
        majority.tuning_status = "training-frequency";
        knn.tuning_status = selected ? "selected-by-inner-groups" : fallback;
        knn.k = selected ? kKnnCandidates[*selected] : std::min(kKnnFallback, training.sample_indices.size());
        knn.failure = training.failure;

        const auto baseline = Majority(training.class_counts);
        majority.failure = baseline.failure;
        for (const auto sample_index : fold.outer.test)
            majority.predictions.push_back(EligibleFeatures(dataset, sample_index) ? baseline : Failed("feature-or-source-ineligible"));
        std::vector<KnnNeighbors> neighbors;
        if (knn.failure.empty())
        {
            const auto model = FitKnn(training, timings);
            std::vector<std::optional<std::size_t>> diagnostic_labels;
            if (diagnostics)
                for (const auto & query : queries)
                    diagnostic_labels.push_back(ClassIndex(run.classes, dataset.samples[query.sample_index].element));
            const auto search_k = diagnostics ? std::min(kKnnCandidates.front(), training.features.size()) : knn.k;
            neighbors = SearchKnn(model, queries, search_k, jobs, timings, diagnostic_labels);
            knn.predictions = VoteKnn(model, neighbors, knn.k, timings);
        }
        for (auto * result : {&majority, &knn})
        {
            SetMetrics(*result, dataset, run.classes, fold.outer);
            run.results.push_back(std::move(*result));
        }

        auto statistics = training.failure.empty() ? FitStatistics(training, timings) : DiscriminantStatistics{};
        std::map<std::pair<double, double>, RegularizedDiscriminantClassifier> fitted;
        for (const auto & default_config : {DiscriminantParameters{Classifier::Lda, 0., .1},
            DiscriminantParameters{Classifier::Qda, 1., .1}, DiscriminantParameters{Classifier::Rda, .5, .1}})
        {
            for (std::size_t prior = 0; prior < kDiscriminantPriors.size(); ++prior)
            {
                std::vector<std::vector<std::optional<double>>> comparable;
                std::vector<std::size_t> configs;
                for (std::size_t i = 0; i < grid.size(); ++i)
                    if (grid[i].method == default_config.method)
                    {
                        configs.push_back(i);
                        comparable.push_back(rda_scores[prior][i]);
                    }
                const auto best = SelectGroupedCandidate(comparable, fold.inner.size());
                const auto & config = best ? grid[configs[*best]] : default_config;
                FoldEvaluation result;
                result.method = config.method;
                result.group = outer;
                result.alpha = config.alpha;
                result.lambda = config.lambda;
                result.prior = kDiscriminantPriors[prior];
                result.training_counts = training.class_counts;
                result.scaler = training.scaler;
                result.tuning_status = best ? "selected-by-inner-groups" : fallback;
                result.failure = training.failure;
                if (result.failure.empty())
                {
                    const auto key = std::pair{config.alpha, config.lambda};
                    auto model = fitted.find(key);
                    if (model == fitted.end())
                        model = fitted.emplace(key, FitDiscriminant(statistics, config, timings)).first;
                    const auto & discriminant = model->second;
                    result.failure = discriminant.Failure();
                    result.covariance = discriminant.Diagnostics();
                    if (result.failure.empty())
                    {
                        const auto prediction_start = Clock::now();
                        result.predictions.resize(queries.size());
                        ForQueries(queries.size(), jobs, [&](std::size_t i) {
                            const auto & query = queries[i];
                            result.predictions[i] = query.features ?
                                discriminant.Predict(*query.features, *result.prior) : Failed(query.failure);
                        });
                        timings.discriminant_prediction_seconds += Elapsed(prediction_start);
                    }
                }
                SetMetrics(result, dataset, run.classes, fold.outer);
                run.results.push_back(std::move(result));
            }
        }
        if (diagnostics)
            run.diagnostics.push_back({std::move(training), std::move(queries), std::move(neighbors),
                std::move(statistics), std::move(fitted)});
    }
    timings.total_seconds = Elapsed(start);
    return run;
}

} // namespace rhbm_gem::core::classifier

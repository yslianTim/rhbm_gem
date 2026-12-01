#include "core/classifier/ClassificationEvaluation.hpp"
#include "core/classifier/KnnClassifier.hpp"

#include <algorithm>
#include <chrono>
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
    std::size_t k, int jobs, EvaluationTimings & timings)
{
    const auto start = Clock::now();
    std::vector<KnnNeighbors> result(queries.size());
    ForQueries(queries.size(), jobs, [&](std::size_t i) {
        result[i] = queries[i].features ? model.Nearest(*queries[i].features, k) : KnnNeighbors{{}, queries[i].failure};
    });
    timings.knn_prediction_seconds += Elapsed(start);
    return result;
}

void ScoreCandidate(CandidateResult & candidate, const ClassificationMetrics & metrics)
{
    if (!metrics.eligible) candidate.failure = "no-eligible-validation-rows";
    else if (metrics.eligible != metrics.predicted) candidate.failure = "incomplete-validation-predictions";
    else candidate.balanced_accuracy = metrics.balanced_accuracy;
}

} // namespace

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
        rows.push_back({ClassIndex(classes, sample.element), sample.HasCompleteFeatures(),
            EligibleFeatures(dataset, index), &predictions[i]});
    }
    return rows;
}

ClassificationEvaluation EvaluateClassification(const ClassificationDataset & dataset,
    std::vector<Element> classes, int jobs)
{
    if (jobs < 1 || jobs > 4) throw std::invalid_argument("Evaluation jobs must be between one and four.");
    const auto start = Clock::now();
    ClassificationEvaluation run;
    run.classes = CanonicalClasses(std::move(classes));
    run.groups = BuildIndependentGroups(dataset);
    run.folds = BuildGroupedFolds(run.groups);
    auto & timings = run.timings;
    for (const auto & fold : run.folds)
    {
        const auto outer = fold.outer.held_out_group;
        std::vector<std::vector<std::optional<double>>> scores(kKnnCandidates.size());
        for (const auto & inner : fold.inner)
        {
            const auto training = PrepareFoldTraining(dataset, inner.training, run.classes);
            timings.scaling_seconds += training.scaling_seconds;
            std::optional<KnnClassifier> model;
            std::vector<KnnNeighbors> neighbors;
            if (training.failure.empty())
            {
                model = FitKnn(training, timings);
                const auto queries = PrepareFoldQueries(dataset, inner.test, training.scaler);
                neighbors = SearchKnn(*model, queries, std::min(kKnnCandidates.front(), training.features.size()), jobs, timings);
            }
            for (std::size_t i = 0; i < kKnnCandidates.size(); ++i)
            {
                const auto k = kKnnCandidates[i];
                CandidateResult candidate{Classifier::Knn, outer, inner.held_out_group, k, {}, training.failure};
                if (candidate.failure.empty() && k > training.features.size()) candidate.failure = "k-exceeds-training-size";
                if (candidate.failure.empty())
                {
                    std::vector<ClassificationPrediction> predictions;
                    predictions.reserve(neighbors.size());
                    const auto vote_start = Clock::now();
                    for (const auto & result : neighbors) predictions.push_back(model->Vote(result, k));
                    timings.knn_prediction_seconds += Elapsed(vote_start);
                    const auto rows = EvaluationObservations(dataset, run.classes, inner.test, predictions);
                    ScoreCandidate(candidate, ComputeClassificationMetrics(rows, run.classes.size()));
                }
                scores[i].push_back(candidate.balanced_accuracy);
                run.candidates.push_back(std::move(candidate));
            }
        }
        const auto selected = SelectGroupedCandidate(scores, fold.inner.size());
        const auto training = PrepareFoldTraining(dataset, fold.outer.training, run.classes);
        timings.scaling_seconds += training.scaling_seconds;
        FoldEvaluation majority, knn;
        majority.method = Classifier::Majority;
        knn.method = Classifier::Knn;
        majority.group = knn.group = outer;
        majority.training_counts = knn.training_counts = training.class_counts;
        knn.scaler = training.scaler;
        majority.tuning_status = "training-frequency";
        knn.tuning_status = selected ? "selected-by-inner-groups" :
            fold.inner.empty() ? "fallback-insufficient-independent-groups" : "fallback-no-valid-inner-candidate";
        knn.k = selected ? kKnnCandidates[*selected] : std::min(kKnnFallback, training.sample_indices.size());
        knn.failure = training.failure;

        const auto baseline = Majority(training.class_counts);
        majority.failure = baseline.failure;
        for (const auto sample_index : fold.outer.test)
            majority.predictions.push_back(EligibleFeatures(dataset, sample_index) ? baseline : Failed("feature-or-source-ineligible"));
        if (knn.failure.empty())
        {
            const auto model = FitKnn(training, timings);
            const auto query_start = Clock::now();
            const auto queries = PrepareFoldQueries(dataset, fold.outer.test, training.scaler);
            timings.scaling_seconds += Elapsed(query_start);
            const auto neighbors = SearchKnn(model, queries, knn.k, jobs, timings);
            const auto vote_start = Clock::now();
            for (const auto & result : neighbors) knn.predictions.push_back(model.Vote(result, knn.k));
            timings.knn_prediction_seconds += Elapsed(vote_start);
        }
        else knn.predictions.assign(fold.outer.test.size(), Failed(knn.failure));
        for (auto * result : {&majority, &knn})
        {
            const auto rows = EvaluationObservations(dataset, run.classes, fold.outer.test, result->predictions);
            result->metrics = ComputeClassificationMetrics(rows, run.classes.size());
            run.results.push_back(std::move(*result));
        }
    }
    timings.total_seconds = Elapsed(start);
    return run;
}

} // namespace rhbm_gem::core::classifier

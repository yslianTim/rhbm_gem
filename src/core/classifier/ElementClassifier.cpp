#include "core/classifier/ElementClassifier.hpp"

#include <algorithm>
#include <chrono>
#include <exception>
#include <numeric>

namespace rhbm_gem::core::classifier {
namespace {

using Clock = std::chrono::steady_clock;

} // namespace

ElementClassifier::ElementClassifier(FittedClassificationModel model) : m_model(std::move(model))
{
    const auto identities = m_model.Identities();
    std::vector<std::size_t> order(identities.size());
    std::iota(order.begin(), order.end(), 0u);
    m_labels.reserve(identities.size());
    for (const auto & identity : identities) m_labels.push_back(identity.label);
    m_geometry = KnnClassifier::Fit(m_model.Integrated().references, m_labels, order, 2, kClassificationClasses.size());
}

ElementPrediction ElementClassifier::Predict(const ClassificationFeatures & features, ClassificationPredictionTimings * timing) const
{
    ElementPrediction result{.serial = features.serial, .geometry_available = features.geometry.has_value(),
        .signal_available = features.own_signal.has_value()};
    if (!features.geometry || !features.own_signal)
    {
        result.failure_reason = features.geometry ? "query-signal-unavailable" : "query-geometry-unavailable";
        return result;
    }

    const auto & integrated = m_model.Integrated();
    const auto transform_start = Clock::now();
    const auto coordinates = integrated.Transform(*features.geometry, *features.own_signal);
    const auto search_start = Clock::now();
    const auto candidates = m_geometry.Nearest(coordinates, kClassificationCandidates);
    if (!candidates.failure.empty())
        throw std::runtime_error("Classification Geometry candidate search failed: " + candidates.failure);

    const auto rerank_start = Clock::now();
    const auto neighbors = RerankKnnCandidates(candidates.rows, kClassificationNeighbors, coordinates,
        integrated.references, integrated.metric_scales);
    if (!neighbors.failure.empty())
        throw std::runtime_error("Classification Integrated reranking failed: " + neighbors.failure);

    const auto vote_start = Clock::now();
    const auto votes = m_geometry.Vote(neighbors, kClassificationNeighbors);
    if (!votes.predicted_class) throw std::runtime_error("Classification voting failed: " + votes.failure);
    std::ranges::copy(votes.proportions, result.raw_votes.begin());
    result.adjusted_scores = result.raw_votes;
    AdjustKnnPriors(result.adjusted_scores, integrated.priors, kClassificationPriorAlpha);
    result.candidate = static_cast<std::size_t>(std::ranges::max_element(result.adjusted_scores) - result.adjusted_scores.begin());

    const auto rejection_start = Clock::now();
    if (const auto & legacy = m_model.LegacyGeometryCalibration())
    {
        const auto scores = ScoreLegacyDualView(coordinates, integrated.references, m_labels);
        result.integrated_nonconformity = scores.integrated;
        result.legacy_geometry_nonconformity = scores.geometry;
        result.rejection = DecideLegacyDualView(scores, *result.candidate, m_model.IntegratedCalibration(), *legacy);
    }
    else
    {
        result.integrated_nonconformity = ScoreIntegratedRejection(coordinates, integrated.references, m_labels);
        result.rejection = DecideIntegratedRejection(result.integrated_nonconformity, *result.candidate,
            m_model.IntegratedCalibration());
    }
    result.status = result.rejection.status;
    if (result.status == PredictionStatus::Predicted) result.element = result.candidate;
    else if (result.status == PredictionStatus::Unknown) result.failure_reason = "no-compatible-class";
    else result.failure_reason = "candidate-not-compatible";

    if (timing)
    {
        timing->transformation += std::chrono::duration<double>(search_start - transform_start).count();
        timing->candidate_search += std::chrono::duration<double>(rerank_start - search_start).count();
        timing->reranking += std::chrono::duration<double>(vote_start - rerank_start).count();
        timing->voting += std::chrono::duration<double>(rejection_start - vote_start).count();
        timing->rejection += std::chrono::duration<double>(Clock::now() - rejection_start).count();
    }
    return result;
}

std::vector<ElementPrediction> ElementClassifier::Predict(std::span<const ClassificationFeatures> features,
    int jobs, ClassificationPredictionTimings * timing) const
{
    if (jobs < 1) throw std::invalid_argument("Classification jobs must be positive.");
    std::vector<ElementPrediction> results(features.size());
    std::vector<std::exception_ptr> errors(features.size());
    std::vector<ClassificationPredictionTimings> timings(timing ? features.size() : 0);
#ifdef USE_OPENMP
    #pragma omp parallel for num_threads(jobs) schedule(static)
#endif
    for (std::size_t i = 0; i < results.size(); ++i)
    {
        try { results[i] = Predict(features[i], timing ? &timings[i] : nullptr); }
        catch (...) { errors[i] = std::current_exception(); }
    }
    for (const auto & error : errors)
        if (error) std::rethrow_exception(error);
    if (timing)
    {
        *timing = {};
        for (const auto & row : timings)
        {
            timing->transformation += row.transformation;
            timing->candidate_search += row.candidate_search;
            timing->reranking += row.reranking;
            timing->rejection += row.rejection;
            timing->voting += row.voting;
        }
    }
    return results;
}

} // namespace rhbm_gem::core::classifier

#include "core/classifier/ElementClassifier.hpp"

#include <algorithm>
#include <chrono>
#include <exception>
#include <numeric>

namespace rhbm_gem::core::classifier {
namespace {

using Clock = std::chrono::steady_clock;

KnnClassifier LoadGeometryIndex(const FittedClassificationState & state,
    std::span<const ClassificationReferenceIdentity> identities)
{
    std::vector<std::size_t> order(identities.size()), labels;
    std::iota(order.begin(), order.end(), 0u);
    labels.reserve(identities.size());
    for (const auto & id : identities) labels.push_back(id.label);
    return KnnClassifier::Fit(state.references, labels, order, state.dimensions,
        kClassificationClasses.size(), std::span(state.metric_scales).first(state.dimensions));
}

} // namespace

bool AllowsGeometryFallback(std::string_view failure)
{
    return failure == "query-signal-unavailable" || failure == "missing-geometry-candidate" ||
        failure == "insufficient-eligible-geometry-candidates" || failure == "missing-training-class";
}

ElementClassifier::ElementClassifier(FittedClassificationModel model) :
    m_model(std::move(model)),
    m_full_geometry(LoadGeometryIndex(m_model.FullGeometry(), m_model.Identities())),
    m_qualified_geometry(LoadGeometryIndex(m_model.QualifiedGeometry(), m_model.Identities()))
{
}

ElementPrediction ElementClassifier::Predict(const ClassificationFeatures & features,
    ClassificationTrace * trace, ClassificationPredictionTimings * timing) const
{
    if (trace) *trace = {};
    ElementPrediction result{.serial = features.serial, .geometry_available = features.geometry.has_value(),
        .signal_available = features.own_signal.has_value()};
    if (!features.geometry)
    {
        result.failure_reason = "query-geometry-unavailable";
        return result;
    }

    const auto & geometry = *features.geometry;
    const auto & integrated = m_model.Integrated();
    const auto & full = m_model.FullGeometry();
    const auto & qualified = m_model.QualifiedGeometry();
    const auto * index = &m_qualified_geometry;
    const auto * state = &qualified;
    KnnNeighbors neighbors;
    if (features.own_signal)
    {
        const auto start = Clock::now();
        const auto scaled_geometry = qualified.Transform(geometry);
        auto candidates = index->Nearest(scaled_geometry, kClassificationCandidates);
        if (!candidates.failure.empty())
            throw std::runtime_error("Classification Geometry candidate search failed: " + candidates.failure);
        const auto rerank_start = Clock::now();
        const auto scoped = integrated.Transform(geometry, *features.own_signal);
        constexpr std::array<std::size_t, 5> axes{0, 1, 2, 3, 4};
        neighbors = RerankKnnCandidates(candidates.rows, kClassificationNeighbors, scoped, integrated.references,
            {}, axes, integrated.metric_scales);
        if (timing)
        {
            timing->candidate_search += std::chrono::duration<double>(rerank_start - start).count();
            timing->reranking += std::chrono::duration<double>(Clock::now() - rerank_start).count();
        }
        if (trace)
        {
            trace->qualified_geometry = scaled_geometry;
            trace->integrated = scoped;
            trace->candidates = std::move(candidates.rows);
        }
    }
    else neighbors.failure = "query-signal-unavailable";

    if (neighbors.failure.empty()) result.branch = ClassificationBranch::Integrated;
    else
    {
        if (!AllowsGeometryFallback(neighbors.failure))
            throw std::runtime_error("Classification Signal reranking failed: " + neighbors.failure);
        const auto start = Clock::now();
        result.failure_reason = neighbors.failure;
        result.branch = ClassificationBranch::GeometryFallback;
        index = &m_full_geometry;
        state = &full;
        const auto scoped = full.Transform(geometry);
        neighbors = index->Nearest(scoped, kClassificationNeighbors);
        if (timing) timing->fallback += std::chrono::duration<double>(Clock::now() - start).count();
        if (trace) trace->full_geometry = scoped;
    }

    const auto vote_start = Clock::now();
    const auto votes = index->Vote(neighbors, kClassificationNeighbors);
    if (!votes.predicted_class) throw std::runtime_error("Classification voting failed: " + votes.failure);
    std::ranges::copy(votes.probabilities, result.raw_votes.begin());
    result.adjusted_scores = result.raw_votes;
    AdjustKnnPriors(result.adjusted_scores, state->priors, kClassificationPriorAlpha);
    result.element = static_cast<std::size_t>(
        std::ranges::max_element(result.adjusted_scores) - result.adjusted_scores.begin());
    if (timing) timing->voting += std::chrono::duration<double>(Clock::now() - vote_start).count();
    if (trace) trace->neighbors = std::move(neighbors.rows);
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
        try { results[i] = Predict(features[i], nullptr, timing ? &timings[i] : nullptr); }
        catch (...) { errors[i] = std::current_exception(); }
    }
    for (const auto & error : errors)
        if (error) std::rethrow_exception(error);
    if (timing)
    {
        *timing = {};
        for (const auto & row : timings)
        {
            timing->candidate_search += row.candidate_search;
            timing->reranking += row.reranking;
            timing->fallback += row.fallback;
            timing->voting += row.voting;
        }
    }
    return results;
}

} // namespace rhbm_gem::core::classifier

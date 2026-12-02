#pragma once

#include "KnnNeighborhoodStudy.hpp"

#include <algorithm>
#include <ostream>

namespace rhbm_gem::core::classifier::study {

inline void AuditNeighborhood(std::ostream & output, const ClassificationDataset & train,
    const ClassificationDataset & test, std::span<const std::size_t> training, std::span<const std::size_t> targets,
    std::span<const Element> classes, std::string_view prefix, int jobs)
{
    const auto fit = PrepareFoldTraining(train, training, classes);
    const auto metric = PackedMetric(fit.scaler, {1.,1.});
    const auto model = FitBlockKnn(fit, metric);
    if (!model) return;
    const auto queries = PrepareFoldQueries(test, targets, fit.scaler, fit.transformation);
    const auto pooled = SearchBlockKnn(*model, metric, queries, kKnnCandidates.front(), jobs);
    std::vector<std::array<std::optional<double>, 4>> by_class(queries.size());
#ifdef USE_OPENMP
    #pragma omp parallel for num_threads(jobs) schedule(static)
#endif
    for (std::size_t i = 0; i < queries.size(); ++i)
    {
        if (!pooled[i].failure.empty() || !queries[i].features) continue;
        // A successful pooled search certifies the distances to all training points.
        const auto & query = *queries[i].features;
        auto & closest = by_class[i];
        for (std::size_t row = 0; row < fit.features.size(); ++row)
        {
            double squared{};
            for (std::size_t axis = 0; axis < fit.scaler.dimensions; ++axis)
            {
                const auto gap = query[axis] - fit.features[row][axis];
                squared += gap * gap;
            }
            auto & distance = closest[fit.labels[row]];
            if (!distance || squared < *distance) distance = squared;
        }
        for (auto & distance : closest) if (distance) *distance = std::sqrt(*distance);
    }
    for (std::size_t i = 0; i < queries.size(); ++i)
    {
        const auto & sample = test.samples[queries[i].sample_index];
        const auto truth = ClassIndex(classes, sample.element);
        if (!truth) continue;
        const auto & source = test.sources[sample.source_index];
        const auto & nearest = pooled[i];
        const auto & distances = by_class[i];
        std::optional<double> other;
        for (std::size_t c = 0; c < classes.size(); ++c)
        {
            const auto distance = distances[c];
            if (distance && c != *truth && (!other || *distance < *other)) other = distance;
        }
        const auto first_same = std::ranges::find(nearest.rows, *truth, &KnnNeighbor::label);
        for (const auto k : kKnnCandidates)
        {
            const auto vote = model->Vote(nearest, k);
            std::array<std::size_t, 4> count{};
            double entropy{}, margin{};
            if (vote.predicted_class)
            {
                for (const auto & neighbor : std::span(nearest.rows).first(k)) ++count[neighbor.label];
                auto ordered = vote.probabilities;
                std::ranges::sort(ordered, std::greater<>{});
                margin = ordered[0] - ordered[1];
                for (const auto p : ordered) if (p > 0.) entropy -= p * std::log(p);
            }
            output << prefix << ',' << source.validation_group << ',' << source.model_key << ','
                << sample.local_features.serial_id << ',' << "CNOS"[*truth] << ',' << k << ',';
            if (vote.predicted_class) output << "CNOS"[*vote.predicted_class];
            for (const auto n : count) output << ',' << n;
            output << ',';
            if (first_same != nearest.rows.end()) output << first_same - nearest.rows.begin() + 1;
            for (const auto d : distances)
            {
                output << ',';
                if (d) output << *d;
            }
            output << ',';
            if (other) output << *other;
            output << ',';
            if (other && distances[*truth] && (*other > 0. || *distances[*truth] > 0.))
                output << *distances[*truth] / (*distances[*truth] + *other);
            output << ',';
            if (vote.predicted_class) output << entropy << ',' << margin;
            else output << ',';
            output << ',' << vote.failure << '\n';
        }
    }
}

} // namespace rhbm_gem::core::classifier::study

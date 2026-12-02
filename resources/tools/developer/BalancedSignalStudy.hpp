#pragma once

#include "KnnNeighborhoodStudy.hpp"
#include "ConditionalKnnStudy.hpp"

#include <boost/json.hpp>
#include <map>
#include <numeric>
#include <ostream>
#include <random>
#include <set>

namespace rhbm_gem::core::classifier::study {

struct VoteMeasure
{
    std::vector<double> class_prior;
    std::vector<double> row_weight;
    std::map<std::string, std::size_t> group_count;
};

inline VoteMeasure FitVoteMeasure(const ClassificationDataset & data, const FoldTraining & fit, bool grouped)
{
    VoteMeasure result;
    result.class_prior.assign(fit.class_counts.size(), 0.);
    result.row_weight.resize(data.samples.size());
    for (const auto row : fit.sample_indices)
        ++result.group_count[data.sources[data.samples[row].source_index].validation_group];
    for (std::size_t i = 0; i < fit.sample_indices.size(); ++i)
    {
        const auto row = fit.sample_indices[i];
        const auto & group = data.sources[data.samples[row].source_index].validation_group;
        const auto count = static_cast<double>(grouped ? result.group_count.at(group) : fit.sample_indices.size());
        const auto weight = grouped ? 1. / (count * static_cast<double>(result.group_count.size())) : 1. / count;
        result.row_weight[row] = weight;
    }
    // Sum group/class counts in fixed order so row ordering cannot change tie decisions.
    std::map<std::pair<std::string, std::size_t>, std::size_t> counts;
    for (std::size_t i = 0; i < fit.sample_indices.size(); ++i)
        ++counts[{data.sources[data.samples[fit.sample_indices[i]].source_index].validation_group, fit.labels[i]}];
    const bool equal_counts = result.group_count.empty() || std::ranges::all_of(result.group_count, [&](const auto & row) {
        return row.second == result.group_count.begin()->second;
    });
    if (grouped && !equal_counts)
        for (const auto & [key, n] : counts)
            result.class_prior[key.second] += static_cast<double>(n) / (static_cast<double>(result.group_count.at(key.first))
                * static_cast<double>(result.group_count.size()));
    else if (!fit.sample_indices.empty())
        for (std::size_t i = 0; i < fit.class_counts.size(); ++i)
            result.class_prior[i] = static_cast<double>(fit.class_counts[i]) / static_cast<double>(fit.sample_indices.size());
    return result;
}

struct AdjustedVote
{
    ClassificationPrediction raw;
    std::vector<double> local_mass, scores;
};

inline AdjustedVote BalanceVotes(const KnnClassifier & model, const KnnNeighbors & neighbors, std::size_t k,
    const VoteMeasure & measure, bool grouped, double alpha)
{
    if (!std::isfinite(alpha) || alpha < 0.) throw std::invalid_argument("Invalid prior correction");
    AdjustedVote result;
    result.raw = model.Vote(neighbors, k);
    if (!result.raw.predicted_class) return result;
    if (std::ranges::any_of(measure.class_prior, [](auto p) { return !std::isfinite(p) || p <= 0.; }))
    {
        result.raw = {};
        result.raw.failure = "missing-training-prior";
        return result;
    }
    result.local_mass = result.raw.probabilities;
    if (grouped)
    {
        const auto first = measure.row_weight.at(neighbors.rows[0].sample_index);
        const auto relevant = std::span(neighbors.rows).first(k);
        if (std::ranges::any_of(relevant, [&](const auto & n) { return measure.row_weight.at(n.sample_index) != first; }))
        {
            std::vector<long double> weighted(result.local_mass.size());
            for (const auto & n : relevant) weighted[n.label] += measure.row_weight.at(n.sample_index);
            const auto sum = std::accumulate(weighted.begin(), weighted.end(), 0.L);
            for (std::size_t i = 0; i < weighted.size(); ++i)
                result.local_mass[i] = static_cast<double>(weighted[i] / sum);
        }
    }
    result.scores = result.local_mass;
    if (alpha > 0.)
    {
        const auto apply = [&](std::size_t i) {
            return result.local_mass[i] > 0. ? std::log(result.local_mass[i]) -
                alpha * std::log(measure.class_prior[i]) : -std::numeric_limits<double>::infinity();
        };
        for (std::size_t i = 0; i < result.scores.size(); ++i) result.scores[i] = apply(i);
        const double largest = *std::ranges::max_element(result.scores);
        double sum{};
        for (auto & score : result.scores) { score = std::exp(score - largest); sum += score; }
        for (auto & score : result.scores) score /= sum;
    }
    return result;
}

inline ClassificationPrediction AdjustedDecision(const AdjustedVote & vote)
{
    auto result = vote.raw;
    if (!vote.scores.empty())
    {
        const auto winner = std::ranges::max_element(vote.scores);
        result.predicted_class = static_cast<std::size_t>(winner - vote.scores.begin());
        result.tie = std::ranges::count(vote.scores, *winner) > 1;
        // Prediction probabilities remain the raw empirical vote proportions.
    }
    return result;
}

inline std::vector<std::size_t> EqualGroupSample(const ClassificationDataset & data,
    const FoldTraining & fit, std::uint64_t seed)
{
    std::map<std::string, std::vector<std::vector<std::size_t>>> groups;
    for (std::size_t i = 0; i < fit.sample_indices.size(); ++i)
    {
        const auto row = fit.sample_indices[i];
        auto & by_class = groups[data.sources[data.samples[row].source_index].validation_group];
        by_class.resize(fit.class_counts.size());
        by_class[fit.labels[i]].push_back(row);
    }
    if (groups.empty()) return {};
    const auto size = [](const auto & entries) {
        return std::accumulate(entries.begin(), entries.end(), std::size_t{},
            [](auto n, const auto & rows) { return n + rows.size(); });
    };
    std::size_t budget = fit.sample_indices.size();
    for (const auto & [group, cells] : groups) { (void)group; budget = std::min(budget, size(cells)); }
    std::vector<std::size_t> result;
    std::uint64_t group_index{};
    for (auto & [group, cells] : groups)
    {
        (void)group;
        const auto total = size(cells);
        std::vector<std::size_t> quotas(cells.size());
        std::vector<double> targets(cells.size());
        std::size_t assigned{};
        for (std::size_t c = 0; c < cells.size(); ++c)
        {
            if (cells[c].empty()) continue;
            quotas[c] = std::max(std::size_t{1}, (cells[c].size() * budget) / total);
            targets[c] = static_cast<double>(cells[c].size() * budget) / static_cast<double>(total);
            assigned += quotas[c];
        }
        while (assigned != budget)
        {
            const bool add = assigned < budget;
            std::optional<std::size_t> best;
            double gap = -std::numeric_limits<double>::infinity();
            for (std::size_t c = 0; c < cells.size(); ++c)
            {
                if (add ? quotas[c] >= cells[c].size() : quotas[c] <= 1) continue;
                const auto error = targets[c] - static_cast<double>(quotas[c]);
                const auto gain = add ? error : -error;
                if (gain > gap) { gap = gain; best = c; }
            }
            if (!best) return {};
            if (add) { ++quotas[*best]; ++assigned; }
            else { --quotas[*best]; --assigned; }
        }
        for (std::size_t c = 0; c < cells.size(); ++c)
        {
            auto & rows = cells[c];
            std::ranges::sort(rows);
            std::seed_seq state{static_cast<unsigned>(seed), static_cast<unsigned>(seed >> 32),
                static_cast<unsigned>(group_index), static_cast<unsigned>(c)};
            std::mt19937_64 random(state);
            std::vector<std::pair<std::uint64_t, std::size_t>> order;
            for (const auto row : rows) order.emplace_back(random(), row);
            std::ranges::sort(order);
            for (std::size_t i = 0; i < quotas[c]; ++i) result.push_back(order[i].second);
        }
        ++group_index;
    }
    std::ranges::sort(result);
    return result;
}

struct BalancePolicy
{
    std::string_view name;
    bool grouped;
    std::uint64_t seed;
    double alpha;
};

inline std::vector<BalancePolicy> BalancePolicies()
{
    std::vector<BalancePolicy> result{{"K0",false,0,0.},{"K1",false,0,.5},{"K1",false,0,1.},
        {"K2-A",true,0,0.},{"K3-A",true,0,.5},{"K3-A",true,0,1.}};
    for (const auto seed : {20261201u,20261202u,20261203u})
        for (const auto alpha : {0.,.5,1.})
            result.push_back({alpha == 0. ? "K2-B" : "K3-B",false,seed,alpha});
    return result;
}

inline auto BalanceState(const VoteMeasure & plain, const VoteMeasure & grouped)
{
    namespace json = boost::json;
    return json::object{{"group_counts",json::value_from(plain.group_count)},
        {"pooled_priors",json::value_from(plain.class_prior)},{"group_weighted_priors",json::value_from(grouped.class_prior)}};
}

struct BalanceFoldResult
{
    ClassificationMetrics metrics;
    CorrectionCounts effects;
    std::optional<double> site_excluded_ba;
    std::size_t site_excluded_predicted{};
};

inline std::vector<BalanceFoldResult> EvaluateBalancedFold(const ClassificationDataset & data,
    const GroupedFold & fold, std::span<const Element> classes, std::span<const BalancePolicy> policies,
    std::span<const std::string> sites, int jobs, std::ostream & states, std::string_view fold_id,
    const std::set<std::size_t> * selected = nullptr, std::ostream * decisions = nullptr)
{
    namespace json = boost::json;
    const auto pooled = PrepareFoldTraining(data, fold.training, classes);
    const auto columns = kKnnCandidates.size();
    std::vector<std::vector<std::optional<std::size_t>>> baseline(columns);
    std::vector<BalanceFoldResult> scores(policies.size() * columns);
    for (const auto seed : {0u,20261201u,20261202u,20261203u})
    {
        if (std::ranges::none_of(policies, [&](const auto & policy) { return policy.seed == seed; })) continue;
        // The fold's held-out identity participates in the deterministic RNG state.
        const auto derived = static_cast<std::uint64_t>(seed) |
            (static_cast<std::uint64_t>(fold.held_out_group + 1) << 32);
        const auto subset = seed && pooled.failure.empty() ? EqualGroupSample(data, pooled, derived) :
            std::vector<std::size_t>{};
        const auto fit = seed ? PrepareFoldTraining(data, subset, classes) : pooled;
        const auto empirical = FitVoteMeasure(data, fit, false);
        const auto equal_group = FitVoteMeasure(data, fit, true);
        auto state = BalanceState(empirical, equal_group);
        state["fold"] = fold_id;
        state["seed"] = seed;
        state["derived_seed"] = seed ? derived : 0;
        state["rows"] = fit.sample_indices.size();
        state["failure"] = fit.failure;
        if (seed)
        {
            json::array selected_atoms;
            for (const auto index : fit.sample_indices)
            {
                const auto & sample = data.samples[index];
                selected_atoms.push_back(json::array{data.sources[sample.source_index].model_key, sample.local_features.serial_id});
            }
            state["selected_atoms"] = std::move(selected_atoms);
        }
        states << json::serialize(state) << '\n';
        const auto metric = PackedMetric(fit.scaler, {1.,1.});
        const auto model = FitBlockKnn(fit, metric);
        const auto queries = model ? PrepareFoldQueries(data, fold.test, fit.scaler, fit.transformation) : std::vector<FoldQuery>{};
        std::size_t extra{};
        if (!sites.empty())
        {
            std::map<std::string_view, std::size_t> occurrences;
            for (const auto index : fit.sample_indices)
                if (!sites[index].empty()) extra = std::max(extra, ++occurrences[sites[index]]);
        }
        const auto nearest = model ? SearchBlockKnn(*model, metric, queries,
            std::min(fit.features.size(), kKnnCandidates.front() + extra), jobs) : std::vector<KnnNeighbors>{};
        std::vector<KnnNeighbors> excluded;
        if (extra)
        {
            excluded = nearest;
            for (std::size_t i = 0; i < queries.size(); ++i)
            {
                const auto & site = sites[queries[i].sample_index];
                if (!site.empty())
                    std::erase_if(excluded[i].rows, [&](const auto & n) { return sites[n.sample_index] == site; });
            }
        }
        for (std::size_t p = 0; p < policies.size(); ++p)
        {
            const auto policy = policies[p];
            if (policy.seed != seed) continue;
            const auto & measure = policy.grouped ? equal_group : empirical;
            for (std::size_t kc = 0; kc < columns; ++kc)
            {
                const auto k = kKnnCandidates[kc];
                const auto candidate = p * columns + kc;
                const bool save = selected && selected->contains(candidate);
                auto & result = scores[p * columns + kc];
                std::vector<ClassificationPrediction> predicted(fold.test.size()), site_predicted;
                if (selected && p == 0) baseline[kc].resize(fold.test.size());
                if (!excluded.empty()) site_predicted.resize(fold.test.size());
                for (std::size_t i = 0; model && i < queries.size(); ++i)
                {
                    const auto truth = ClassIndex(classes, data.samples[queries[i].sample_index].element);
                    if (!truth) continue;
                    const auto vote = BalanceVotes(*model, nearest[i], k, measure, policy.grouped, policy.alpha);
                    predicted[i] = AdjustedDecision(vote);
                    if (selected)
                    {
                        if (p == 0) baseline[kc][i] = predicted[i].predicted_class;
                        result.effects.Add(*truth, baseline[kc][i], predicted[i].predicted_class);
                    }
                    if (save && decisions)
                    {
                        const auto & sample = data.samples[queries[i].sample_index];
                        *decisions << fold_id << ',' << policy.name << ',' << seed << ',' << policy.alpha << ','
                            << k << ',' << data.sources[sample.source_index].model_key << ','
                            << sample.local_features.serial_id << ',' << "CNOS"[*truth] << ',';
                        if (predicted[i].predicted_class) *decisions << "CNOS"[*predicted[i].predicted_class];
                        for (const auto * vector : {&vote.raw.probabilities, &vote.local_mass, &vote.scores})
                            for (std::size_t c = 0; c < 4; ++c)
                            {
                                *decisions << ',';
                                if (c < vector->size()) *decisions << (*vector)[c];
                            }
                        *decisions << '\n';
                    }
                    if (!excluded.empty())
                        site_predicted[i] = AdjustedDecision(BalanceVotes(
                            *model, excluded[i], k, measure, policy.grouped, policy.alpha));
                }
                const auto observations = EvaluationObservations(data, classes, fold.test, predicted);
                result.metrics = ComputeClassificationMetrics(observations, classes.size());
                if (!excluded.empty())
                {
                    const auto reduced = EvaluationObservations(data, classes, fold.test, site_predicted);
                    const auto metrics = ComputeClassificationMetrics(reduced, classes.size());
                    result.site_excluded_ba = metrics.end_to_end_balanced_accuracy;
                    result.site_excluded_predicted = metrics.predicted;
                }
            }
        }
    }
    return scores;
}

} // namespace rhbm_gem::core::classifier::study

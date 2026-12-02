#include "core/classifier/GroupedValidation.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>

namespace rhbm_gem::core::classifier {
namespace {

GroupedFold MakeFold(std::span<const IndependentGroup> groups, std::size_t held_out,
    std::optional<std::size_t> outer = std::nullopt)
{
    GroupedFold fold{held_out, {}, groups[held_out].samples};
    for (std::size_t i = 0; i < groups.size(); ++i)
        if (i != held_out && i != outer)
            fold.training.insert(fold.training.end(), groups[i].samples.begin(), groups[i].samples.end());
    std::ranges::sort(fold.training);
    return fold;
}

} // namespace

std::vector<IndependentGroup> BuildIndependentGroups(const ClassificationDataset & dataset)
{
    std::vector<std::size_t> parent(dataset.sources.size());
    std::iota(parent.begin(), parent.end(), 0u);
    const auto root = [&parent](std::size_t index)
    {
        while (parent[index] != index)
        {
            parent[index] = parent[parent[index]];
            index = parent[index];
        }
        return index;
    };
    std::array<std::map<std::string, std::size_t>, 4> relationships;
    for (std::size_t i = 0; i < dataset.sources.size(); ++i)
    {
        const auto & source = dataset.sources[i];
        const auto link = [&](auto & relationship, const std::string & key)
        {
            if (key.empty()) return;
            const auto [previous, inserted] = relationship.emplace(key, i);
            if (inserted) return;
            auto first = root(previous->second);
            auto second = root(i);
            parent[std::max(first, second)] = std::min(first, second);
        };
        link(relationships[0], source.validation_group);
        link(relationships[1], source.map_family);
        if (source.metadata)
        {
            if (source.metadata->model_sha256) link(relationships[2], *source.metadata->model_sha256);
            if (source.metadata->map_sha256) link(relationships[3], *source.metadata->map_sha256);
        }
    }
    std::vector<IndependentGroup> groups;
    std::map<std::size_t, std::size_t> group_for_root;
    std::vector<std::size_t> group_for_source(parent.size());
    for (std::size_t i = 0; i < parent.size(); ++i)
    {
        const auto [group, inserted] = group_for_root.emplace(root(i), groups.size());
        const auto & declared = dataset.sources[i].validation_group;
        if (inserted) groups.push_back({declared, {}, {}});
        auto & result = groups[group->second];
        result.id = std::min(result.id, declared);
        result.sources.push_back(i);
        group_for_source[i] = group->second;
    }
    for (std::size_t i = 0; i < dataset.samples.size(); ++i)
        groups[group_for_source.at(dataset.samples[i].source_index)].samples.push_back(i);
    return groups;
}

std::vector<NestedGroupedFold> BuildGroupedFolds(std::span<const IndependentGroup> groups)
{
    std::vector<NestedGroupedFold> folds;
    for (std::size_t outer = 0; outer < groups.size(); ++outer)
    {
        NestedGroupedFold nested{MakeFold(groups, outer), {}};
        if (groups.size() > 2)
            for (std::size_t inner = 0; inner < groups.size(); ++inner)
                if (inner != outer) nested.inner.push_back(MakeFold(groups, inner, outer));
        folds.push_back(std::move(nested));
    }
    return folds;
}

std::vector<Element> CanonicalClasses(std::vector<Element> classes)
{
    std::ranges::sort(classes);
    if (classes.size() < 2 || classes.front() <= Element::HYDROGEN ||
        classes.back() > Element::THORIUM || std::ranges::adjacent_find(classes) != classes.end())
        throw std::invalid_argument("Choose at least two distinct, known non-hydrogen Elements.");
    return classes;
}

std::optional<std::size_t> ClassIndex(std::span<const Element> classes, Element element)
{
    const auto item = std::ranges::lower_bound(classes, element);
    if (item == classes.end() || *item != element) return std::nullopt;
    return static_cast<std::size_t>(item - classes.begin());
}

bool CompleteFeatures(const ClassificationDataset & dataset, std::size_t index)
{
    return dataset.research ? dataset.research->rows.at(index).has_value() :
        dataset.samples.at(index).HasCompleteFeatures();
}

bool EligibleFeatures(const ClassificationDataset & dataset, std::size_t index)
{
    if (!CompleteFeatures(dataset, index)) return false;
    const auto & sample = dataset.samples.at(index);
    if (dataset.population == ClassificationDataset::Population::ReferenceFeatures)
        return true;
    using Status = JointCheckStatus;
    return dataset.sources.at(sample.source_index).exclusions.empty() &&
        sample.quality.role == FittingRole::OutputTarget &&
        sample.quality.joint_qualification == Status::Passed &&
        sample.quality.local_convergence == Status::Passed &&
        sample.quality.parameter_validity == Status::Passed &&
        sample.quality.reconstruction == Status::Passed && !sample.joint_run_id.empty();
}

static const FeatureVector & RawFeatures(const ClassificationDataset & dataset, std::size_t index)
{
    return dataset.research ? dataset.research->rows.at(index).value() :
        dataset.samples.at(index).local_features.features;
}

static void ApplyPerturbationFloor(const ClassificationDataset::ResearchFeatures & research,
    std::span<const std::size_t> indices, std::span<const FeatureVector> clean,
    const FittedFeatureTransformation & transformation, FeatureScaler & scaler)
{
    using Wide = boost::multiprecision::cpp_bin_float_quad;
    std::array<std::vector<Wide>, kLocalFittingFeatureCount> differences;
    for (std::size_t i = 0; i < indices.size(); ++i)
    {
        const auto & paired = research.perturbations.at(indices[i]);
        if (!paired) continue;
        FeatureVector moved{};
        try { moved = TransformRawFeatures(*paired, transformation); }
        catch (const FeatureTransformationError &) { continue; }
        for (const auto j : ScalerFeatureIndices(scaler))
            differences[j].emplace_back(abs(Wide{moved[j]} - clean[i][j]));
    }
    for (const auto j : ScalerFeatureIndices(scaler))
    {
        auto & values = differences[j];
        auto & column = scaler.columns[j];
        if (!column.active || values.empty()) continue;
        const auto middle = values.begin() + static_cast<std::ptrdiff_t>(values.size() / 2);
        std::nth_element(values.begin(), middle, values.end());
        const Wide lower = values.size() % 2 ? *middle : *std::max_element(values.begin(), middle);
        const Wide scale = ldexp((lower + *middle) * Wide{1.4826} / 2, -column.exponent);
        if (scale <= 0.) continue;
        if (scale > std::numeric_limits<long double>::max())
            throw MadScalingError("paired perturbation scale exceeds the finite range in scaled coordinates");
        const auto denominator = static_cast<long double>(scale);
        if (denominator == 0.) continue;
        column.perturbation_scale = denominator;
        column.denominator_before_floor = column.denominator;
        column.denominator = std::max(column.denominator, denominator);
    }
}

FoldTraining PrepareFoldTraining(const ClassificationDataset & dataset,
    std::span<const std::size_t> training, std::span<const Element> classes, FeatureRepresentation representation,
    TransformationPolicy policy)
{
    FoldTraining result;
    result.scaler.representation = representation;
    result.transformation.representation = representation;
    result.transformation.policy = policy;
    result.class_counts.resize(classes.size());
    std::vector<FeatureVector> raw;
    for (const auto i : training)
    {
        const auto & sample = dataset.samples.at(i);
        const auto label = ClassIndex(classes, sample.element);
        if (!label || !EligibleFeatures(dataset, i)) continue;
        result.sample_indices.push_back(i);
        raw.push_back(RawFeatures(dataset, i));
        result.labels.push_back(*label);
        ++result.class_counts[*label];
    }
    if (std::ranges::find(result.class_counts, 0u) != result.class_counts.end())
    {
        result.failure = "missing-training-class";
        return result;
    }
    using Clock = std::chrono::steady_clock;
    const auto elapsed = [](Clock::time_point start) {
        return std::chrono::duration<double>(Clock::now() - start).count();
    };
    if (policy != TransformationPolicy::T0 || (dataset.research && dataset.research->asinh_columns.any()))
    {
        auto start = Clock::now();
        try
        {
            result.transformation = dataset.research ?
                FitResearchFeatureTransformation(raw, dataset.research->asinh_columns) :
                FitFeatureTransformation(raw, representation, policy);
            result.transformation_fit_seconds = elapsed(start);
            start = Clock::now();
            for (auto & row : raw) row = TransformRawFeatures(row, result.transformation);
            result.transformation_application_seconds = elapsed(start);
        }
        catch (const FeatureTransformationError & error)
        {
            result.failure = error.what();
            return result;
        }
    }
    const auto start = Clock::now();
    try
    {
        result.scaler = FitFeatureScaler(raw, representation, dataset.research ? dataset.research->names.size() : 0);
        if (dataset.research && !dataset.research->perturbations.empty())
            ApplyPerturbationFloor(*dataset.research, result.sample_indices, raw, result.transformation, result.scaler);
        result.features.reserve(raw.size());
        for (const auto & features : raw)
            result.features.push_back(TransformFeatures(features, result.scaler));
    }
    catch (const MadScalingError & error)
    {
        result.failure = error.what();
        result.features.clear();
    }
    result.scaling_seconds = elapsed(start);
    return result;
}

std::vector<FoldQuery> PrepareFoldQueries(const ClassificationDataset & dataset,
    std::span<const std::size_t> samples, const FeatureScaler & scaler,
    const FittedFeatureTransformation & transformation, double * nonlinear_seconds)
{
    if (!scaler.dimensions) throw std::invalid_argument("Prediction requires a fitted feature scaler.");
    std::vector<FoldQuery> queries;
    queries.reserve(samples.size());
    for (const auto i : samples)
    {
        FoldQuery query{i, std::nullopt, {}};
        if (!EligibleFeatures(dataset, i)) query.failure = "feature-or-source-ineligible";
        else
        {
            const auto & raw = RawFeatures(dataset, i);
            try
            {
                if (transformation.policy == TransformationPolicy::T0 && !transformation.research)
                    query.features = TransformFeatures(raw, scaler);
                else
                {
                    auto values = raw;
                    const auto start = std::chrono::steady_clock::now();
                    try
                    {
                        for (const auto index : ScalerFeatureIndices(scaler))
                        {
                            const auto & column = transformation.columns[index];
                            if (scaler.columns[index].active && column.function != NonlinearFunction::Identity)
                                values[index] = *TransformNonlinearValue(raw[index], column);
                        }
                    }
                    catch (const FeatureTransformationError & error) { query.failure = error.what(); }
                    if (nonlinear_seconds)
                        *nonlinear_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
                    if (query.failure.empty()) query.features = TransformFeatures(values, scaler);
                }
            }
            catch (const MadScalingError & error) { query.failure = error.what(); }
        }
        queries.push_back(std::move(query));
    }
    return queries;
}

std::optional<std::size_t> SelectGroupedCandidate(
    std::span<const std::vector<std::optional<double>>> scores, std::size_t inner_groups)
{
    if (inner_groups < 2) return std::nullopt;
    std::optional<std::size_t> best;
    long double best_score{};
    for (std::size_t i = 0; i < scores.size(); ++i)
    {
        const auto & candidate = scores[i];
        if (candidate.size() != inner_groups || !std::ranges::all_of(candidate, [](const auto & score)
            { return score && std::isfinite(*score) && *score >= 0 && *score <= 1; })) continue;
        long double sum{};
        for (const auto score : candidate) sum += *score;
        if (!best || sum > best_score)
        {
            best = i;
            best_score = sum;
        }
    }
    return best;
}

} // namespace rhbm_gem::core::classifier

#pragma once

#include "core/classifier/ClassificationDataset.hpp"
#include "core/classifier/FeatureTransformation.hpp"

namespace rhbm_gem::core::classifier {

struct IndependentGroup
{
    std::string id;
    std::vector<std::size_t> sources;
    std::vector<std::size_t> samples;
};

struct GroupedFold
{
    std::size_t held_out_group;
    std::vector<std::size_t> training;
    std::vector<std::size_t> test;
};

struct NestedGroupedFold
{
    GroupedFold outer;
    std::vector<GroupedFold> inner;
};

std::vector<IndependentGroup> BuildIndependentGroups(const ClassificationDataset & dataset);
std::vector<NestedGroupedFold> BuildGroupedFolds(std::span<const IndependentGroup> groups);

std::vector<Element> CanonicalClasses(std::vector<Element> classes);
std::optional<std::size_t> ClassIndex(std::span<const Element> classes, Element element);
bool EligibleFeatures(const ClassificationDataset & dataset, std::size_t sample_index);
bool CompleteFeatures(const ClassificationDataset & dataset, std::size_t sample_index);

struct FoldTraining
{
    FeatureScaler scaler;
    FittedFeatureTransformation transformation;
    std::vector<FeatureVector> features;
    std::vector<std::size_t> labels, sample_indices, class_counts;
    std::string failure;
    double scaling_seconds{};
    double transformation_fit_seconds{}, transformation_application_seconds{};
};

FoldTraining PrepareFoldTraining(const ClassificationDataset & dataset,
    std::span<const std::size_t> training, std::span<const Element> classes,
    FeatureRepresentation representation = FeatureRepresentation::F6,
    TransformationPolicy policy = TransformationPolicy::T0);

struct FoldQuery
{
    std::size_t sample_index;
    std::optional<FeatureVector> features;
    std::string failure;
};

std::vector<FoldQuery> PrepareFoldQueries(const ClassificationDataset & dataset,
    std::span<const std::size_t> samples, const FeatureScaler & scaler,
    const FittedFeatureTransformation & transformation = {}, double * nonlinear_seconds = nullptr);

// One score per inner group is required. Candidates are supplied in tie-break
// preference order. A missing score disqualifies the candidate.
std::optional<std::size_t> SelectGroupedCandidate(
    std::span<const std::vector<std::optional<double>>> scores, std::size_t inner_groups);

} // namespace rhbm_gem::core::classifier

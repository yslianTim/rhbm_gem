#pragma once

#include "core/features/JointSignalFeatures.hpp"
#include "core/embedding/AtomEmbeddingTypes.hpp"

#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>

#include <span>

namespace rhbm_gem { class ModelObject; }

namespace rhbm_gem::core::embedding {

struct AtomEmbeddingFeatureDefinition
{
    std::string_view name, semantics;
    bool include_in_umap;
};

struct AtomEmbeddingFeatureAvailability
{
    std::size_t unavailable{};
    std::map<std::string, std::size_t> reasons;
};

struct PreparedAtomEmbeddingInput
{
    std::vector<AtomEmbeddingFeatureRow> feature_rows;
    std::vector<std::optional<std::size_t>> configured_spot_indices;
    std::vector<Element> elements;
    AtomEmbeddingFeatureMatrix features;
    std::vector<std::string_view> constant_features;
    int effective_neighbors{};
    std::array<AtomEmbeddingFeatureAvailability, kAtomEmbeddingFeatureCount> availability;
    std::optional<JointMapNormalization> map_normalization;
    std::string reconstruction_contract, reconstruction_donor_policy;
    std::size_t reconstruction_donors{}, reconstructed_halos{};
    features::JointSignalStatistics joint_statistics;
    std::string joint_run_id;
    std::size_t fixed_halo{}, excluded_rows{};
    bool accepted_population_complete{};
};

std::optional<PreparedAtomEmbeddingInput> BuildAtomEmbeddingInput(
    const ModelObject & model, std::string_view model_key_tag,
    int requested_neighbors, std::string & error_message);

std::optional<PreparedAtomEmbeddingInput> BuildAndStandardizeInput(
    const ModelObject & model, std::vector<AtomEmbeddingFeatureRow> source_rows,
    std::string_view model_key_tag, int requested_neighbors, std::string & error_message);

void PopulateBinFeatureMedians(const std::vector<AtomEmbeddingFeatureRow> & rows, UmapBinning & binning);
std::span<const AtomEmbeddingFeatureDefinition, kAtomEmbeddingFeatureCount> GetAtomEmbeddingFeatureDefinitions();
std::vector<std::string_view> GetAtomEmbeddingFeatureNames();

} // namespace rhbm_gem::core::embedding

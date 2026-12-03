#pragma once

#include "core/classifier/ClassificationSignal.hpp"
#include "core/classifier/UmapEmbeddingTypes.hpp"

#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>

#include <span>

namespace rhbm_gem { class ModelObject; }

namespace rhbm_gem::core::classifier {

struct UmapFeatureDefinition
{
    std::string_view name, semantics;
    bool include_in_umap;
};

struct UmapFeatureAvailability
{
    std::size_t unavailable{};
    std::map<std::string, std::size_t> reasons;
};

struct PreparedUmapInput
{
    std::vector<UmapFeatureRow> feature_rows;
    std::vector<std::optional<std::size_t>> configured_spot_indices;
    std::vector<Element> elements;
    UmapFeatureMatrix features;
    std::vector<std::string_view> constant_features;
    int effective_neighbors{};
    std::array<UmapFeatureAvailability, kUmapFeatureCount> availability;
    std::optional<JointMapNormalization> map_normalization;
    std::string reconstruction_contract, reconstruction_donor_policy;
    std::size_t reconstruction_donors{}, reconstructed_halos{};
    JointSignalStatistics joint_statistics;
    std::string joint_run_id;
    std::size_t fixed_halo{}, excluded_rows{};
    bool accepted_population_complete{};
};

std::optional<PreparedUmapInput> BuildUmapInput(
    const ModelObject & model, std::string_view model_key_tag,
    int requested_neighbors, std::string & error_message);

std::optional<PreparedUmapInput> BuildAndStandardizeInput(
    const ModelObject & model, std::vector<UmapFeatureRow> source_rows,
    std::string_view model_key_tag, int requested_neighbors, std::string & error_message);

void PopulateUmapBinFeatureMedians(const std::vector<UmapFeatureRow> & rows, UmapBinning & binning);
std::span<const UmapFeatureDefinition, kUmapFeatureCount> GetUmapFeatureDefinitions();
std::vector<std::string_view> GetUmapFeatureNames();

} // namespace rhbm_gem::core::classifier

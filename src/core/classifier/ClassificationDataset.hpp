#pragma once

#include "core/classifier/LocalFittingFeatures.hpp"
#include "core/estimator/joint_component/WidthBounds.hpp"
#include <rhbm_gem/data/object/JointAnalysisResult.hpp>
#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>

#include <bitset>
#include <filesystem>
#include <functional>
#include <optional>

namespace rhbm_gem {

class ModelObject;

namespace core::classifier {

inline constexpr std::string_view kClassificationFeatureContract{"local-fitting-f6-v1"};

struct ClassificationSource
{
    std::filesystem::path database;
    std::string model_key;
    std::string validation_group;
    std::string map_family;
    std::optional<JointAnalysisMetadata> metadata;
    std::string joint_parameterization;
    std::optional<std::string> reconstruction_contract;
    std::vector<std::string> exclusions;

    // The canonical path and key identify a source, even when fingerprints are absent.
    std::string Identity() const;
};

struct ClassificationQuality
{
    FittingRole role{FittingRole::NotRecorded};
    JointCheckStatus joint_qualification{JointCheckStatus::Unavailable};
    JointCheckStatus local_convergence{JointCheckStatus::Unavailable};
    JointCheckStatus parameter_validity{JointCheckStatus::Unavailable};
    JointCheckStatus reconstruction{JointCheckStatus::Unavailable};
    joint_component::WidthBoundaryStatus width_boundary{joint_component::WidthBoundaryStatus::Unavailable};
    std::string local_conditioning{"Unavailable"};
    std::string point_quality{"Unavailable"};
    std::string joint_reason;
};

struct ClassificationSample
{
    LocalFittingFeatureRow local_features;
    std::size_t source_index{};
    std::string joint_run_id;
    Element element{Element::UNK};
    ClassificationQuality quality;
    std::bitset<kLocalFittingFeatureCount> missing;
    std::vector<std::string> exclusions;

    bool HasLabel() const;
    bool HasCompleteFeatures() const { return missing.none(); }
};

struct ClassificationDataset
{
    enum class Population { FittedOutputs, ReferenceFeatures };

    std::string manifest_sha256;
    std::vector<ClassificationSource> sources;
    std::vector<ClassificationSample> samples;
    double loading_seconds{};
    double reconstruction_seconds{};
    Population population{Population::FittedOutputs};
    struct ResearchFeatures
    {
        std::vector<std::optional<std::array<double, kLocalFittingFeatureCount>>> rows;
        std::vector<std::string_view> names;
        std::bitset<kLocalFittingFeatureCount> asinh_columns;
        // Optional paired, same-identity perturbation values for training-only studies.
        std::vector<std::optional<std::array<double, kLocalFittingFeatureCount>>> perturbations;
    };
    std::optional<ResearchFeatures> research;
};

// Reconstruct one model's Output inventory. The source is updated with provenance.
std::vector<ClassificationSample> BuildClassificationSamples(
    const ModelObject & model, ClassificationSource & source, std::size_t source_index);

// Manifest paths are relative to the manifest directory. Rows are sorted by
// canonical database path, model key, then numeric serial ID.
ClassificationDataset LoadClassificationDataset(const std::filesystem::path & manifest_path,
    const std::function<void(const ModelObject &, std::size_t)> & inspect_model = {});

} // namespace core::classifier
} // namespace rhbm_gem

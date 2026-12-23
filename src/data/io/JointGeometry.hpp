#pragma once

#include <filesystem>
#include <memory>
#include <string>

namespace rhbm_gem {

class ModelObject;
struct JointAnalysisMetadata;

// Chain IDs are retained only to resolve the requested Output selection.
std::unique_ptr<ModelObject> ReadJointGeometry(
    const std::filesystem::path & path, JointAnalysisMetadata * metadata = nullptr);
std::string JointGeometrySha256(const ModelObject & model);
std::string JointSelectionSha256(const ModelObject & model);
std::unique_ptr<ModelObject> ReadJointAnnotations(
    const ModelObject & source, const std::filesystem::path & override_path = {});

} // namespace rhbm_gem

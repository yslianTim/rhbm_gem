#pragma once

#include <rhbm_gem/core/CommandTypes.hpp>
#include <rhbm_gem/data/object/JointAnalysisResult.hpp>
#include <memory>

namespace rhbm_gem {
class ModelObject;
class MapObject;

namespace core::command_internal {

std::unique_ptr<ModelObject> LoadAnnotatedJoint(const ModelObject & source,
    const std::filesystem::path & override_path = {});
std::unique_ptr<MapObject> LoadPotentialMap(JointAnalysisMetadata & metadata);
CommandOutcome PotentialOutcome(const JointAnalysisResult & fit);
CommandOutcome FitPotentialModel(ModelObject & model, MapObject & map, JointAnalysisMetadata metadata,
    int jobs, bool quiet);

} // namespace core::command_internal
} // namespace rhbm_gem

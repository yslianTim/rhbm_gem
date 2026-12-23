#pragma once

#include <rhbm_gem/core/CommandTypes.hpp>
#include <rhbm_gem/data/object/JointAnalysisResult.hpp>
#include <memory>
#include <utility>

namespace rhbm_gem {
class ModelObject;
class MapObject;

namespace core { class JointProblem; }

namespace core::command_internal {

#ifdef RHBM_GEM_TEST_INSTRUMENTATION
inline thread_local std::size_t potential_map_loads{}, standard_qscore_calls{};
#endif

std::pair<std::unique_ptr<ModelObject>, std::string> LoadJointParent(
    const std::filesystem::path & database, const std::string & key, const std::filesystem::path & output);
std::unique_ptr<ModelObject> LoadAnnotatedJoint(const ModelObject & source,
    const std::filesystem::path & override_path = {});
std::unique_ptr<MapObject> LoadPotentialMap(JointAnalysisMetadata & metadata);
std::unique_ptr<MapObject> VerifiedMap(const JointAnalysisMetadata &, const std::filesystem::path &);
void CheckJointDomain(const JointProblem &, const JointAnalysisResult &);
void CheckJointProblem(const JointProblem &, const JointAnalysisResult &);
void ComputeStandardQScores(ModelObject &, const MapObject &);
CommandOutcome PotentialOutcome(const JointAnalysisResult & fit);
CommandOutcome FitPotentialModel(ModelObject & model, MapObject & map, JointAnalysisMetadata metadata,
    int jobs, bool quiet);

} // namespace core::command_internal
} // namespace rhbm_gem

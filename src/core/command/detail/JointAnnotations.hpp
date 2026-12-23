#pragma once

#include "PotentialAnalysis.hpp"
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

namespace rhbm_gem::core::command_internal {

// Optional labels are used only for presentation. An explicit relocation,
// training, evaluation or a label-based selection must fail on any mismatch.
inline bool LoadOptionalJointAnnotations(std::unique_ptr<ModelObject> & model)
{
    try
    {
        model = LoadAnnotatedJoint(*model);
        return true;
    }
    catch (const std::exception & error)
    {
        Logger::Log(LogLevel::Warning, "Joint annotations unavailable. " + std::string(error.what()));
        return false;
    }
}

} // namespace rhbm_gem::core::command_internal

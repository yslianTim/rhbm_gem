#pragma once

#include <string>
#include <vector>

namespace rhbm_gem {

class ModelObject;

namespace painter_internal {

void DrawSamplingValueComparison(
    const std::string & file_path, ModelObject * model_object,
    const std::vector<ModelObject *> & references, int minimum_points);

} // namespace painter_internal
} // namespace rhbm_gem

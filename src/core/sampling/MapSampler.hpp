#pragma once

#include <string_view>
#include <vector>

#include <rhbm_gem/utils/domain/SamplingTypes.hpp>

namespace rhbm_gem {

class AtomObject;
class MapObject;
class ModelObject;

namespace core {

LocalPotentialSampleList BuildAtomInterpolatedMapSamples(
    const MapObject & map_object,
    const AtomObject & atom);

LocalPotentialSampleList BuildAtomInterpolatedMapSamples(
    const MapObject & map_object,
    const AtomObject & atom,
    SphereSamplingMethod sampling_method);

void RunPotentialSamplingWorkflow(
    MapObject & map_object,
    ModelObject & model_object,
    const std::vector<AtomObject *> & atoms,
    int thread_count,
    std::string_view progress_label = {},
    bool quiet_mode = false);

void RunPotentialSamplingWorkflow(
    MapObject & map_object,
    ModelObject & model_object,
    const std::vector<AtomObject *> & atoms,
    int thread_count,
    std::string_view progress_label,
    bool quiet_mode,
    SphereSamplingMethod sampling_method);

void RunPotentialSamplingWorkflow(
    MapObject & map_object,
    ModelObject & model_object,
    int thread_count);

} // namespace core

} // namespace rhbm_gem

#pragma once

#include <array>
#include <vector>

namespace rhbm_gem {

class AtomObject;
class ModelObject;
struct LocalStageEstimate;

namespace painter_internal {

struct SignalPlotPoint
{
    const AtomObject * atom;
    std::array<double, 3> values;
};

const LocalStageEstimate * GetJointOutputEstimate(const AtomObject & atom);
std::vector<SignalPlotPoint> CollectJointParameterPlotPoints(const ModelObject & model);
std::vector<SignalPlotPoint> CollectNormalizedSignalPlotPoints(const ModelObject & model);

} // namespace painter_internal
} // namespace rhbm_gem

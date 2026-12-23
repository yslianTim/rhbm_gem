#include "core/sampling/MapSampler.hpp"

#include <string_view>
#include <type_traits>
#include <vector>

using ExplicitAtomSampler = LocalPotentialSampleList (*)(
    const rhbm_gem::MapObject &, const rhbm_gem::AtomObject &,
    SphereSamplingMethod);
using ExplicitAtomDomainWorkflow = void (*)(
    rhbm_gem::MapObject &, rhbm_gem::ModelObject &,
    const std::vector<rhbm_gem::AtomObject *> &, int, std::string_view, bool, SphereSamplingMethod);

static_assert(std::is_same_v<decltype(&rhbm_gem::core::BuildAtomInterpolatedMapSamples), ExplicitAtomSampler>);
static_assert(std::is_same_v<decltype(&rhbm_gem::core::RunPotentialSamplingWorkflow), ExplicitAtomDomainWorkflow>);

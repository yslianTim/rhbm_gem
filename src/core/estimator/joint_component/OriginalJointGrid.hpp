#pragma once

#include <rhbm_gem/data/object/JointAnalysisResult.hpp>
#include <rhbm_gem/utils/hrl/GaussianEstimationTypes.hpp>
#include <unordered_map>

namespace rhbm_gem {
class ModelObject;
class MapObject;
namespace core { struct JointProblemInput; }

namespace core::detail {

std::vector<PostJointGridObservation> CollectPostJointGridObservations(
    const MapObject &, const JointProblemInput &, std::size_t target,
    const std::array<double,3> & target_position);

// Borrows the snapshot. Indices and values refer to Original rows, including
// observations excluded from the fitting domain by External Halo support.
class OriginalJointGrid
{
public:
    explicit OriginalJointGrid(const JointAnalysisResult & joint, const ModelObject * legacy = nullptr);
    std::vector<PostJointGridObservation> Collect(const std::array<double, 3> & center) const;

private:
    const JointAnalysisResult & m_joint;
    std::vector<std::size_t> m_indices;
    std::unordered_map<std::size_t, double> m_legacy_values;
};

} // namespace core::detail
} // namespace rhbm_gem

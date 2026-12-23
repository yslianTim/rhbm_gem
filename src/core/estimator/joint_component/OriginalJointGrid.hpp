#pragma once

#include <rhbm_gem/data/object/JointAnalysisResult.hpp>
#include <rhbm_gem/utils/hrl/GaussianEstimationTypes.hpp>
#include <unordered_map>

namespace rhbm_gem {
class ModelObject;
class MapObject;
namespace core { struct JointProblemInput; }

namespace core::detail {

// Borrows either the live map or the saved Original observations. In a snapshot
// the row number refers to the sorted Output union, never to a dense array.
class JointGridView
{
public:
    JointGridView(const MapObject &);
    JointGridView(const JointAnalysisResult &);
    std::array<int, 3> GridIndex(std::size_t index) const;
    std::array<double, 3> GridPosition(std::size_t index) const;
    double Observation(std::size_t row, std::size_t index) const;
    void CheckRowCount(std::size_t count) const;

    const std::array<int, 3> size;
    const std::array<double, 3> spacing, origin;
    const std::size_t voxel_count;

private:
    const MapObject * m_map{};
    const JointAnalysisResult * m_snapshot{};
};

std::vector<PostJointGridObservation> CollectPostJointGridObservations(
    const JointGridView &, const JointProblemInput &, std::size_t target,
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

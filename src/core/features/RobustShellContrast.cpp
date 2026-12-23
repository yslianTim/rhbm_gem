#include "core/features/RobustShellContrast.hpp"
#include "core/features/JointSignalFeatures.hpp"

#include "core/estimator/joint_component/OriginalJointGrid.hpp"

#include <cmath>
#include <unordered_map>
#include <vector>

namespace rhbm_gem::core::features {
namespace {

// The grid statistic uses the fixed factor from the model contract, independently
// of the subsequent frozen MAD scaling fitted across training atoms.
constexpr double kShellMadFactor = 1.4826;

constexpr bool IsInContrastShell(double squared_distance)
{
    constexpr double inner_radius = 1.0;
    return squared_distance > inner_radius * inner_radius &&
        squared_distance <= PostJointCandidateRadius * PostJointCandidateRadius;
}

} // namespace

RobustShellContrast::RobustShellContrast(const JointAnalysisResult & joint, std::span<const OriginalShell> output,
    const ModelObject * legacy)
{
    const detail::OriginalJointGrid grid(joint, legacy);
    std::unordered_map<std::size_t, double> voxels;
    for (const auto & [serial, center] : output)
    {
        const auto observations = grid.Collect(center);
        if (observations.empty())
        {
            m_reason = "incomplete-grid";
            return;
        }
        std::vector<double> values;
        for (const auto & observation : observations)
        {
            if (!IsInContrastShell(observation.squared_distance)) continue;
            voxels.emplace(observation.global_grid_index, observation.map_value);
            values.push_back(observation.map_value);
        }
        if (const auto median = SignalMedian(std::move(values))) m_local.emplace(serial, *median);
    }

    std::vector<double> values;
    values.reserve(voxels.size());
    for (const auto & entry : voxels) values.push_back(entry.second);
    m_median = SignalMedian(values);
    if (!m_median) return;
    for (auto & value : values) value = std::abs(value - *m_median);
    m_mad = SignalMedian(std::move(values));
}

std::optional<double> RobustShellContrast::ForAtom(int serial, std::string & reason) const
{
    const double scale = kShellMadFactor * m_mad.value_or(0.);
    if (!m_median)
        reason = m_reason.empty() ? "empty-output-shell" : m_reason;
    else if (!(scale > 0.) || !std::isfinite(scale))
        reason = "invalid-output-mad";
    else if (const auto it = m_local.find(serial); it == m_local.end())
        reason = "empty-atom-shell";
    else
    {
        const double delta = it->second - *m_median;
        const double contrast = delta / scale;
        if (std::isfinite(contrast) && (contrast != 0. || delta == 0.)) return contrast;
        reason = "unrepresentable-shell-contrast";
    }
    return {};
}

} // namespace rhbm_gem::core::features

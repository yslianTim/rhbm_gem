#include "core/features/RobustShellContrast.hpp"
#include "core/features/JointSignalFeatures.hpp"

#include <rhbm_gem/utils/hrl/GaussianEstimationTypes.hpp>

#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>

namespace rhbm_gem::core::features {
namespace {

// Snapshot validation checks each stored observation. Also check that no voxel
// from the original 2 A sphere was omitted before using it for normalization.
bool HasCompleteOriginalGrid(const PostFitPeelingResult & peeling,
    const JointAnalysisMetadata & grid, const std::array<double, 3> & center)
{
    constexpr auto radius = PostJointCandidateRadius;
    std::array<int, 3> lo, hi;
    const auto & size = grid.grid_size;
    for (std::size_t i = 0; i < 3; ++i)
    {
        const double step = grid.grid_spacing[i];
        const double offset = center[i] - grid.origin[i];
        if (!(step > 0.) || !std::isfinite(step) || !std::isfinite(offset) || size[i] <= 0) return false;
        lo[i] = static_cast<int>(std::clamp(std::floor((offset - radius) / step), 0., double(size[i])));
        hi[i] = static_cast<int>(std::clamp(std::ceil((offset + radius) / step), -1., double(size[i] - 1)));
    }
    const auto square = [&](std::size_t i, int index) {
        const double d = grid.origin[i] + index * grid.grid_spacing[i] - center[i];
        return d * d;
    };
    std::vector<std::size_t> indices;
    indices.reserve(peeling.samples.size());
    for (const auto & sample : peeling.samples)
    {
        const auto & observation = sample.observation;
        if (!(observation.squared_distance >= 0. && observation.squared_distance <= radius * radius) ||
            !std::isfinite(observation.map_value)) return false;
        indices.push_back(observation.global_grid_index);
    }
    std::ranges::sort(indices);
    auto next = indices.begin();
    for (int z = lo[2]; z <= hi[2]; ++z)
        for (int y = lo[1]; y <= hi[1]; ++y)
            for (int x = lo[0]; x <= hi[0]; ++x)
            {
                if (square(0, x) + square(1, y) + square(2, z) > radius * radius) continue;
                const auto row = std::size_t(z) * std::size_t(size[1]) + std::size_t(y);
                const auto index = row * std::size_t(size[0]) + std::size_t(x);
                if (next == indices.end() || *next++ != index) return false;
            }
    return !indices.empty() && next == indices.end();
}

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

RobustShellContrast::RobustShellContrast(const JointAnalysisMetadata & grid, std::span<const OriginalShell> output)
{
    std::unordered_map<std::size_t, double> voxels;
    for (const auto & [serial, peeling, center] : output)
    {
        if (!peeling || !HasCompleteOriginalGrid(*peeling, grid, center))
        {
            m_reason = peeling ? "incomplete-grid" : "missing-grid";
            return;
        }
        std::vector<double> values;
        for (const auto & sample : peeling->samples)
        {
            const auto & observation = sample.observation;
            if (!IsInContrastShell(observation.squared_distance)) continue;
            // Raw observations remain usable even when peeling has no response.
            const auto [it, inserted] = voxels.emplace(observation.global_grid_index, observation.map_value);
            if (!inserted && it->second != observation.map_value)
            {
                m_reason = "conflicting-voxel-value";
                return;
            }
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

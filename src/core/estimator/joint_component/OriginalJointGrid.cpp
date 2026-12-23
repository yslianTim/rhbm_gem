#include "OriginalJointGrid.hpp"
#include "JointComponentEstimator.hpp"
#include "core/command/detail/SimulationGeometry.hpp"

#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>

#include <algorithm>
#include <charconv>
#include <limits>
#include <stdexcept>

namespace rhbm_gem::core::detail {
namespace {
double SquaredDistance(const std::array<double, 3> & left, const std::array<double, 3> & right)
{
    double square{};
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
        const double delta = left[axis] - right[axis];
        square += delta * delta;
    }
    return square;
}

std::size_t VoxelCount(const std::array<int, 3> & dimensions,
    const std::array<double, 3> & spacing, const std::array<double, 3> & origin)
{
    std::size_t size = 1;
    for (std::size_t i = 0; i < 3; ++i)
    {
        const auto count = static_cast<std::size_t>(dimensions[i]);
        if (dimensions[i] <= 0 || size > std::numeric_limits<std::size_t>::max() / count ||
            !std::isfinite(origin[i]) || !std::isfinite(spacing[i]) || spacing[i] <= 0.)
            throw std::invalid_argument("Invalid Original grid geometry.");
        size *= count;
    }
    return size;
}
}

JointGridView::JointGridView(const MapObject & map)
    : size(map.GetGridSize()), spacing(map.GetGridSpacing()), origin(map.GetOrigin()),
      voxel_count(VoxelCount(size, spacing, origin)), m_map(&map)
{
    if (voxel_count != map.GetMapValueArraySize())
        throw std::invalid_argument("Map dimensions do not match the voxel count.");
}

JointGridView::JointGridView(const JointAnalysisResult & snapshot)
    : size(snapshot.metadata.grid_size), spacing(snapshot.metadata.grid_spacing), origin(snapshot.metadata.origin),
      voxel_count(VoxelCount(size, spacing, origin)), m_snapshot(&snapshot)
{}

std::array<int, 3> JointGridView::GridIndex(std::size_t index) const
{
    const auto width = static_cast<std::size_t>(size[0]);
    const auto plane = width * static_cast<std::size_t>(size[1]);
    return {static_cast<int>(index % width), static_cast<int>(index % plane / width),
        static_cast<int>(index / plane)};
}

std::array<double, 3> JointGridView::GridPosition(std::size_t index) const
{
    // Published sample coordinates use MapObject::GetGridPosition arithmetic.
    // Support distances are evaluated separately using simulation::GridPosition.
    const auto xyz = GridIndex(index);
    return {xyz[0] * spacing[0] + origin[0], xyz[1] * spacing[1] + origin[1], xyz[2] * spacing[2] + origin[2]};
}

void JointGridView::CheckRowCount(std::size_t count) const
{
    if (m_snapshot && (m_snapshot->row_ids.size() != count || m_snapshot->original_observations.size() != count))
        throw std::invalid_argument("Joint snapshot observations do not match the Output grid union.");
}

double JointGridView::Observation(std::size_t row, std::size_t index) const
{
    if (m_map) return m_map->GetMapValue(index);
    if (m_snapshot->row_ids.at(row) != std::to_string(index))
        throw std::invalid_argument("Joint snapshot row differs from the Output grid union.");
    return m_snapshot->original_observations.at(row);
}

std::vector<PostJointGridObservation> CollectPostJointGridObservations(
    const JointGridView & map, const JointProblemInput & input, std::size_t target,
    const std::array<double,3> & target_position)
{
    auto support = input.support.at(target);
    std::sort(support.begin(), support.end(), [](const auto & a, const auto & b) { return a.row < b.row; });
    std::vector<PostJointGridObservation> samples;
    std::optional<std::size_t> previous;
    for (const auto & entry : support)
    {
        if (previous == entry.row) throw std::invalid_argument("Duplicate Original support row.");
        previous = entry.row;
        if (entry.row >= input.row_ids.size() || entry.row >= input.observations.size() ||
            !std::isfinite(entry.squared_distance) || entry.squared_distance < 0.0 || entry.squared_distance > 6.25)
            throw std::invalid_argument("Invalid Original support identity.");
        const auto grid = std::stoull(input.row_ids[entry.row]);
        if (std::to_string(grid) != input.row_ids[entry.row] || grid >= map.voxel_count)
            throw std::invalid_argument("Invalid grid identity.");
        const auto position = map.GridPosition(grid);
        const double square = SquaredDistance(position, target_position);
        if (!std::isfinite(square) || std::abs(square - entry.squared_distance) > 1.0e-12 * std::max(1.0,square))
            throw std::invalid_argument("Original support geometry mismatch.");
        if (entry.squared_distance > PostJointCandidateRadius * PostJointCandidateRadius) continue;
        const double map_value = input.observations[entry.row];
        const auto expected = map.Observation(entry.row, grid);
        if (!std::isfinite(map_value) || !std::isfinite(expected))
            throw std::invalid_argument("missing-original-observation");
        if (map_value != expected)
            throw std::invalid_argument("Original observation differs from current map.");
        samples.push_back({entry.row,grid,entry.squared_distance,map_value,position});
    }
    return samples;
}

OriginalJointGrid::OriginalJointGrid(const JointAnalysisResult & joint, const ModelObject * legacy)
    : m_joint(joint)
{
    const auto & grid = joint.metadata;
    const auto size = VoxelCount(grid.grid_size, grid.grid_spacing, grid.origin);
    m_indices.reserve(joint.row_ids.size());
    for (const auto & id : joint.row_ids)
    {
        std::size_t index{};
        const auto end = id.data() + id.size();
        const auto [ptr, error] = std::from_chars(id.data(), end, index);
        if (error != std::errc{} || ptr != end || (id.size() > 1 && id.front() == '0') || index >= size ||
            (!m_indices.empty() && index <= m_indices.back()))
            throw std::invalid_argument("Invalid Original grid row identity or order.");
        m_indices.push_back(index);
    }
    if (joint.original_observations.size() == m_indices.size()) return;
    if (!legacy || !grid.geometry_sha256.empty() || !joint.original_observations.empty())
        throw std::invalid_argument("Original grid observations do not match the Joint row inventory.");

    // Read-only v28 archives have only per-Output voxel values. Never infer
    // missing rows or use the derived peeled response as a grid observation.
    for (const auto * atom : legacy->GetSelectedAtoms())
    {
        if (atom->GetElement() == Element::HYDROGEN) continue;
        const auto & peeling = AtomLocalPotentialView::For(*atom).GetPostFitPeeling();
        if (!peeling || peeling->mode != PostFitPeelingContract || peeling->source.run_id != joint.joint_run_id)
            throw std::invalid_argument("Missing verified Original grid in legacy snapshot.");
        for (const auto & sample : peeling->samples)
        {
            const auto & obs = sample.observation;
            if (m_indices.at(obs.original_row_index) != obs.global_grid_index)
                throw std::invalid_argument("Legacy Original grid row identity mismatch.");
            const auto [it, inserted] = m_legacy_values.emplace(obs.original_row_index, obs.map_value);
            if (!inserted && it->second != obs.map_value)
                throw std::invalid_argument("Conflicting legacy Original grid voxel values.");
        }
        const auto expected = Collect(atom->GetPosition());
        if (expected.size() != peeling->samples.size() ||
            !std::ranges::equal(expected, peeling->samples, [](const auto & obs, const auto & sample) {
                return obs.global_grid_index == sample.observation.global_grid_index &&
                    obs.squared_distance == sample.observation.squared_distance;
            }))
            throw std::invalid_argument("Incomplete or inconsistent legacy Output grid.");
    }
}

std::vector<PostJointGridObservation> OriginalJointGrid::Collect(const std::array<double, 3> & center) const
{
    constexpr double radius = PostJointCandidateRadius;
    const auto & grid = m_joint.metadata;
    const auto & size = grid.grid_size;
    std::array<int, 3> lo, hi;
    for (std::size_t i = 0; i < 3; ++i)
    {
        const double step = grid.grid_spacing[i];
        const double offset = center[i] - grid.origin[i];
        if (!std::isfinite(offset)) throw std::invalid_argument("Invalid Original grid center.");
        lo[i] = static_cast<int>(std::clamp(std::floor((offset - radius) / step), 0., double(size[i])));
        hi[i] = static_cast<int>(std::clamp(std::ceil((offset + radius) / step), -1., double(size[i] - 1)));
    }
    std::vector<PostJointGridObservation> observations;
    for (int z = lo[2]; z <= hi[2]; ++z)
        for (int y = lo[1]; y <= hi[1]; ++y)
            for (int x = lo[0]; x <= hi[0]; ++x)
            {
                const auto position = simulation::GridPosition({x, y, z}, grid.grid_spacing, grid.origin);
                const auto square = simulation::SupportSquare(position, center);
                if (square > radius * radius) continue;
                const auto index = std::size_t(x) + std::size_t(size[0]) *
                    (std::size_t(y) + std::size_t(size[1]) * std::size_t(z));
                const auto it = std::lower_bound(m_indices.begin(), m_indices.end(), index);
                if (it == m_indices.end() || *it != index)
                    throw std::invalid_argument("Incomplete Original grid at voxel " + std::to_string(index));
                const auto row = static_cast<std::size_t>(it - m_indices.begin());
                const auto value = m_joint.original_observations.empty() ?
                    m_legacy_values.at(row) : m_joint.original_observations[row];
                if (!std::isfinite(value)) throw std::invalid_argument("Nonfinite Original grid observation.");
                observations.push_back({row, index, square, value, position});
            }
    return observations;
}

} // namespace rhbm_gem::core::detail

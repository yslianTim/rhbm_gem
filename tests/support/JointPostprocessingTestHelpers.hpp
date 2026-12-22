#pragma once

#include "core/estimator/joint_component/PostFitPeeling.hpp"

#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <gtest/gtest.h>

#include <bit>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <utility>

namespace joint_component_test::postprocessing {
using rhbm_gem::core::detail::JointPostprocessingContext;
using rhbm_gem::core::detail::JointPostprocessingMetrics;
using rhbm_gem::core::JointProblem;
using rhbm_gem::MapObject;
using rhbm_gem::ModelObject;
using rhbm_gem::core::detail::PostJointLocalSamples;
using rhbm_gem::JointAnalysisResult;
using rhbm_gem::PostFitPeelingResult;

// Compare grid evidence across independent fits or reloads without requiring the same run ID.
inline void ExpectSameGridPeeling(const PostFitPeelingResult & expected,
    const rhbm_gem::AtomLocalPotentialView & view)
{
    const auto & actual = view.GetPostFitPeeling();
    ASSERT_TRUE(actual);
    EXPECT_EQ(actual->mode, expected.mode);
    EXPECT_EQ(actual->neighbor_count, expected.neighbor_count);
    ASSERT_FALSE(expected.samples.empty());
    ASSERT_EQ(actual->samples.size(), expected.samples.size());
    const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
    for (std::size_t i = 0; i < expected.samples.size(); ++i)
    {
        SCOPED_TRACE(i);
        const auto & a = expected.samples[i];
        const auto & b = actual->samples[i];
        EXPECT_EQ(a.observation.original_row_index, b.observation.original_row_index);
        EXPECT_EQ(a.observation.global_grid_index, b.observation.global_grid_index);
        EXPECT_EQ(a.observation.position, b.observation.position);
        EXPECT_EQ(bits(a.observation.squared_distance), bits(b.observation.squared_distance));
        EXPECT_EQ(bits(a.observation.map_value), bits(b.observation.map_value));
        ASSERT_EQ(a.response.has_value(), b.response.has_value());
        if (a.response)
        {
            EXPECT_EQ(bits(*a.response), bits(*b.response));
        }
        EXPECT_EQ(a.reason, b.reason);
    }
}

// Synthetic line-grid observations for editor/eligibility fixtures without a map.
// Map integration tests use the Original support collector instead.
inline rhbm_gem::PostJointGridObservation MakeGridObservation(
    std::size_t row, std::size_t grid, double distance, double map_value,
    const std::array<double,3> & center = {})
{
    auto position=center;
    position[0]+=distance;
    return {row,grid,distance*distance,map_value,position};
}

inline JointPostprocessingContext MakeJointPostprocessingContext(
    const MapObject & geometry, const ModelObject & model, const JointProblem & problem,
    const JointAnalysisResult & snapshot, JointPostprocessingMetrics * metrics = nullptr,
    const rhbm_gem::core::detail::ContributorReconstructionBuildResult * halo_medians = nullptr)
{
    return JointPostprocessingContext(geometry,model,problem,snapshot,metrics,halo_medians,
        rhbm_gem::core::detail::BuildJointPeelingContributorUniverse(model,problem,snapshot));
}

inline std::map<int, PostFitPeelingResult> BuildPostFitPeelingSamples(
    const JointPostprocessingContext & context,
    std::span<const std::size_t> outputs)
{
    std::map<int, PostFitPeelingResult> result;
    for (auto & [id, peeling] : context.BuildPostFitPeelingBatch(outputs))
        result.emplace(id, std::move(peeling));
    return result;
}

inline std::map<int, PostFitPeelingResult> BuildPostFitPeelingSamples(
    const MapObject & geometry, const ModelObject & model, const JointProblem & problem,
    std::optional<std::span<const std::size_t>> outputs = std::nullopt,
    const JointAnalysisResult * snapshot = nullptr)
{
    if (!snapshot)
        throw std::invalid_argument("Pure Exclusion peeling requires a Pure Exclusion snapshot.");
    auto context=MakeJointPostprocessingContext(geometry,model,problem,*snapshot);
    const auto & selection=problem.OriginalInput().selection_domain;
    if (!outputs && !selection)
        throw std::invalid_argument("Pure Exclusion peeling requires a target selection.");
    const std::span<const std::size_t> selected=outputs ? *outputs :
        std::span<const std::size_t>(selection->output_indices);
    return BuildPostFitPeelingSamples(context,selected);
}

inline PostJointLocalSamples BuildPostJointLocalSamples(
    const MapObject & geometry, const ModelObject & model, const JointProblem & problem,
    int atom_id, const PostFitPeelingResult & peeling, const JointAnalysisResult & snapshot)
{
    return MakeJointPostprocessingContext(geometry,model,problem,snapshot)
        .BuildPostJointLocalSamples(atom_id,peeling);
}
}

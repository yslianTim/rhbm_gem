#pragma once

#include "ContributorReconstruction.hpp"
#include <rhbm_gem/data/object/PostJointQScoreResult.hpp>

namespace rhbm_gem::core::detail {

struct QScoreMetrics
{
    std::size_t qscore_targets{}, qscore_available{}, qscore_unavailable{}, qscore_samples{};
    std::size_t qscore_contributions{}, qscore_halos{}, qscore_extra_halos{}, qscore_unavailable_halos{};
    std::size_t estimated_qscore_peak_bytes{};
    double qscore_seconds{};
};

std::vector<std::pair<int, PostJointQScoreResult>> BuildPostJointQScores(
    const MapObject &, const ModelObject &, const JointProblem &, const JointAnalysisResult &,
    const ContributorReconstructionBuildResult *, QScoreMetrics &);

} // namespace rhbm_gem::core::detail

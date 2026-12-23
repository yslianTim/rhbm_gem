#pragma once

#include "core/classifier/ClassificationEvaluation.hpp"
#include <boost/json/object.hpp>
#include <functional>
#include <iosfwd>

namespace rhbm_gem::core::command_internal {

struct SensitivityRun
{
    int exit_code{};
    bool legacy_donor_unavailable{};
    std::string reason, sweeps, csv_sha256;
    double seconds{};
    classifier::StratifiedClassificationEvaluation evaluation;
};

boost::json::object EvaluateSensitivitySchedule(std::ostream & runs, std::ostream & summary,
    const SensitivityRun & baseline, const classifier::StratifiedClassificationEvaluation & unavailable,
    const std::function<SensitivityRun(int seed, int step)> & refit);

} // namespace rhbm_gem::core::command_internal

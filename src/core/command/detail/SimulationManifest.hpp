#pragma once

#include "MapSimulation.hpp"

#include <filesystem>
#include <string>

namespace rhbm_gem::core::simulation {

struct SimulationSource
{
    std::string pdb_id;
    std::string model_sha256;
};

double ReadVerifiedBlurringWidth(const std::filesystem::path & manifest,
    const std::string & map_sha256, const std::string & model_sha256);

void WriteSimulationArtifacts(const std::filesystem::path & output, const MapObject & map,
    const SimulationAtomPreparationResult & atoms, const MapSimulationRequest & request,
    double blurring_width, int actual_job_count, const SimulationSource & source);

} // namespace rhbm_gem::core::simulation

#pragma once

#include "core/embedding/AtomEmbeddingTypes.hpp"

#include <filesystem>
#include <string>

namespace rhbm_gem::core::embedding {

struct PreparedAtomEmbeddingInput;

bool WriteEmbeddingPlots(
    const std::filesystem::path & output_path,
    const PreparedAtomEmbeddingInput & prepared,
    const AtomEmbeddingResult & result,
    std::string & error_message);

} // namespace rhbm_gem::core::embedding

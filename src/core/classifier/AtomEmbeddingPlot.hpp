#pragma once

#include "core/classifier/AtomEmbeddingTypes.hpp"

#include <filesystem>
#include <string>

namespace rhbm_gem::core::classifier {

struct PreparedAtomEmbeddingInput;

bool WriteEmbeddingPlots(
    const std::filesystem::path & output_path,
    const PreparedAtomEmbeddingInput & prepared,
    const AtomEmbeddingResult & result,
    std::string & error_message);

} // namespace rhbm_gem::core::classifier

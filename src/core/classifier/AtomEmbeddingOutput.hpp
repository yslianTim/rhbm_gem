#pragma once

#include "core/classifier/AtomEmbeddingTypes.hpp"

#include <filesystem>
#include <string>

namespace rhbm_gem::core { struct AtomFeatureEmbeddingRequest; }

namespace rhbm_gem::core::classifier {

struct PreparedAtomEmbeddingInput;

std::filesystem::path GetEmbeddingOutputPath(
    const std::filesystem::path & output_dir,
    const std::string & model_key_tag);

bool WriteEmbeddingOutputs(
    const std::filesystem::path & output_path,
    const PreparedAtomEmbeddingInput & prepared,
    const AtomEmbeddingResult & result,
    const AtomFeatureEmbeddingRequest & request,
    std::string & error_message);

} // namespace rhbm_gem::core::classifier

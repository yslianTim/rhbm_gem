#pragma once

#include <filesystem>
#include <string>

namespace rhbm_gem {
class ModelObject;
namespace qscore_storage {

void Save(const std::filesystem::path & output,const std::string & key,const ModelObject & model,
    const std::string & source_sha256,const std::string & run_id);
void Load(const std::filesystem::path & database,const std::string & key,ModelObject & model);

} // namespace qscore_storage
} // namespace rhbm_gem

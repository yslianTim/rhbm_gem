#pragma once

#include <string>
#include <filesystem>

namespace rhbm_gem {
namespace path_helper {

std::string GetExtension(const std::filesystem::path & path);
std::string EnsureTrailingSlash(const std::filesystem::path & path);
std::string EnsureSanitizedTag(const std::string & tag);

} // namespace path_helper
} // namespace rhbm_gem

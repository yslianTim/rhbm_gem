#include <rhbm_gem/utils/domain/FilePathHelper.hpp>
#include <rhbm_gem/utils/domain/StringHelper.hpp>

#include <cctype>
#include <string_view>

namespace rhbm_gem {
namespace {

constexpr bool IsEndedWithSeparator(std::string_view file_path)
{
    if (file_path.empty()) return false;
    const char c{ file_path.back() };
    return c == '/' || c == '\\' || c == std::filesystem::path::preferred_separator;
}

} // namespace

namespace path_helper {

std::string GetExtension(const std::filesystem::path & path)
{
    const std::string filename{ path.filename().string() };
    std::string extension;
    if (!filename.empty() && filename.front() == '.' && filename.find('.', 1) == std::string::npos)
    {
        extension = filename;
    }
    else if (path.has_extension())
    {
        extension = path.extension().string();
    }

    string_helper::ToLowerCase(extension);
    return extension;
}

std::string EnsureTrailingSlash(const std::filesystem::path & path)
{
    std::string result(path.string());
    if (!result.empty() && IsEndedWithSeparator(result) == false)
    {
        result.push_back(std::filesystem::path::preferred_separator);
    }
    return result;
}

std::string EnsureSanitizedTag(const std::string & tag)
{
    std::string sanitized_tag;
    sanitized_tag.reserve(tag.size());
    for (const char raw_character : tag)
    {
        const auto character{ static_cast<unsigned char>(raw_character) };
        const bool is_ascii_alphanumeric{
            (character >= '0' && character <= '9')
            || (character >= 'A' && character <= 'Z')
            || (character >= 'a' && character <= 'z')
        };
        sanitized_tag.push_back(
            is_ascii_alphanumeric || character == '.' || character == '_' || character == '-'
            ? static_cast<char>(character) : '_');
    }
    return sanitized_tag;
}

} // namespace path_helper
} // namespace rhbm_gem

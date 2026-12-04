#pragma once

#include <charconv>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace rhbm_gem::core::command_internal {

inline std::vector<int> ReadTargetSerials(const std::filesystem::path & path)
{
    if (path.empty()) return {};
    std::ifstream stream(path);
    if (!stream) throw std::invalid_argument("Cannot read atom serial inventory: " + path.string());
    std::vector<int> ids;
    std::string line;
    while (std::getline(stream, line))
    {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        int serial{};
        const auto [end, error] = std::from_chars(line.data(), line.data() + line.size(), serial);
        if (error != std::errc{} || end != line.data() + line.size() || std::to_string(serial) != line)
            throw std::invalid_argument("Expected one canonical atom serial per line at line " +
                std::to_string(ids.size() + 1) + ".");
        ids.push_back(serial);
    }
    if (!stream.eof() || ids.empty()) throw std::invalid_argument("Atom serial inventory is empty or unreadable.");
    return ids;
}

} // namespace rhbm_gem::core::command_internal

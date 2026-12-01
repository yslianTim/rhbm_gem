#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <random>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace rhbm_gem::core::classifier::study {

// Reuses geometry-study's seed_seq {seed, source_index, role}; role 0 is
// the single replay domain used for every within-source clean/perturbed pair.
inline std::size_t WritePerturbedCif(const std::filesystem::path & input, const std::filesystem::path & output,
    double sigma, unsigned seed, unsigned source_index)
{
    if (!std::isfinite(sigma) || sigma <= 0.)
        throw std::invalid_argument("The coordinate writer requires a positive finite sigma.");
    if (std::filesystem::exists(output) && std::filesystem::equivalent(input, output))
        throw std::invalid_argument("The coordinate writer requires a separate output path.");
    std::ifstream in(input);
    if (!in) throw std::runtime_error("Cannot read input mmCIF.");
    std::ofstream out(output);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    std::string line;
    std::vector<std::string> fields;
    std::map<std::pair<int, int>, std::array<double, 3>> shifts;
    std::seed_seq derived{seed, source_index, 0u};
    std::mt19937_64 generator(derived);
    std::normal_distribution<double> normal(0., sigma);
    const std::regex token{R"re('[^']*'|"[^"]*"|[^\s]+)re"};
    bool atom_loop{}, atom_rows{};
    while (std::getline(in, line))
    {
        if (line.starts_with("_atom_site."))
        {
            if (atom_rows) throw std::invalid_argument("Multiple atom_site loops are unsupported.");
            atom_loop = true;
            fields.push_back(line.substr(0, line.find_first_of(" \t\r")));
        }
        else if (atom_loop && !line.empty() && line.front() != '#')
        {
            const auto col = [&](std::string_view name) -> std::size_t {
                const auto it = std::find(fields.begin(), fields.end(), std::string(name));
                if (it == fields.end()) throw std::invalid_argument("Required atom_site column is missing.");
                return static_cast<std::size_t>(it - fields.begin());
            };
            const auto id = col("_atom_site.id"), symbol = col("_atom_site.type_symbol");
            const auto model = std::ranges::find(fields, "_atom_site.pdbx_PDB_model_num");
            const std::array xyz{col("_atom_site.Cartn_x"), col("_atom_site.Cartn_y"), col("_atom_site.Cartn_z")};
            const auto original = line;
            const std::vector<std::smatch> values{std::sregex_iterator(original.begin(), original.end(), token), {}};
            if (values.size() != fields.size())
                throw std::invalid_argument("Coordinate replay expects one complete atom_site row per line.");
            const auto element = values[symbol].str();
            if (element != "H" && element != "D" && element != "T")
            {
                const int model_num = model == fields.end() ? 1 :
                    std::stoi(values.at(static_cast<std::size_t>(model - fields.begin())).str());
                const auto [iterator, inserted] = shifts.try_emplace({model_num, std::stoi(values[id].str())});
                if (inserted)
                    for (auto & delta : iterator->second) delta = normal(generator);
                std::array<std::size_t, 3> order{0,1,2};
                std::ranges::sort(order, [&](auto a, auto b) { return xyz[a] > xyz[b]; });
                for (const auto axis : order)
                {
                    const auto & value = values[xyz[axis]];
                    // Positions refer to the original line. Higher offsets are edited first.
                    const auto position = static_cast<std::size_t>(value.position());
                    const auto length = static_cast<std::size_t>(value.length());
                    std::ostringstream coordinate;
                    coordinate << std::setprecision(17) << std::stod(original.substr(position, length)) + iterator->second[axis];
                    line.replace(position, length, coordinate.str());
                }
            }
            atom_rows = true;
        }
        else if (atom_rows) atom_loop = false;
        out << line << '\n';
    }
    if (!atom_rows || shifts.empty()) throw std::runtime_error("No non-hydrogen atom_site rows were perturbed.");
    return shifts.size();
}

} // namespace rhbm_gem::core::classifier::study

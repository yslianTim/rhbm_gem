#include "CoordinateReplay.hpp"

#include <rhbm_gem/core/CommandSystem.hpp>
#include <rhbm_gem/data/io/ModelMapFileIO.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include "utils/domain/FileFingerprint.hpp"

#include <boost/json.hpp>

#include <chrono>
#include <iostream>
#include <optional>
#if defined(__APPLE__) || defined(__linux__)
#include <sys/resource.h>
#endif

namespace {

using namespace rhbm_gem;
namespace fs = std::filesystem;
namespace json = boost::json;
using Clock = std::chrono::steady_clock;

std::size_t VerifyImportedModel(const fs::path & original, const fs::path & perturbed)
{
    const auto clean = ReadModel(original), shifted = ReadModel(perturbed);
    if (clean->GetNumberOfAtom() != shifted->GetNumberOfAtom() || clean->GetResolution() != shifted->GetResolution())
        throw std::runtime_error("Coordinate replay changed the imported population or resolution.");
    std::size_t moved{};
    for (const auto & atom : clean->GetAtomList())
    {
        const auto * other = shifted->FindAtomPtr(atom->GetSerialID());
        if (!other || atom->GetAtomID() != other->GetAtomID() || atom->GetChainID() != other->GetChainID() ||
            atom->GetComponentID() != other->GetComponentID() || atom->GetElement() != other->GetElement())
            throw std::runtime_error("Coordinate replay changed an imported atom identity.");
        const bool different = atom->GetPositionRef() != other->GetPositionRef();
        if (different == (atom->GetElement() == Element::HYDROGEN))
            throw std::runtime_error("Coordinate replay did not preserve the hydrogen exclusion.");
        moved += different;
    }
    return moved;
}

} // namespace

int main(int argc, char ** argv)
{
    try
    {
        if (argc != 12)
            throw std::invalid_argument("Usage: classification_geometry_replay CIF MAP CHAINS DATABASE KEY OUTPUT_CIF "
                "SIGMA SEED SOURCE_INDEX JOBS SIMULATION");
        const fs::path clean = argv[1], output_cif = argv[6];
        const double sigma = std::stod(argv[7]);
        const auto seed = static_cast<unsigned>(std::stoul(argv[8]));
        const auto source_index = static_cast<unsigned>(std::stoul(argv[9]));
        const int jobs = std::stoi(argv[10]);
        if (!std::isfinite(sigma) || sigma < 0. || jobs < 1 || jobs > 4)
            throw std::invalid_argument("Expected nonnegative finite sigma and 1–4 jobs.");

        const auto start = Clock::now();
        std::size_t written{}, moved{};
        if (sigma > 0.)
        {
            written = core::classifier::study::WritePerturbedCif(clean, output_cif, sigma, seed, source_index);
            moved = VerifyImportedModel(clean, output_cif);
        }
        core::PotentialAnalysisRequest request;
        request.model_file_path = sigma > 0. ? output_cif : clean;
        request.map_file_path = argv[2];
        request.database_path = argv[4];
        request.saved_key_tag = argv[5];
        request.job_count = jobs;
        request.verbosity = 0;
        request.simulation_flag = std::string_view(argv[11]) == "1";
        if (request.simulation_flag) request.simulated_map_resolution = 1.5;
        std::istringstream chains(argv[3]);
        for (std::string chain; std::getline(chains, chain, ',');)
            if (!chain.empty()) request.selected_chain_ids.push_back(std::move(chain));
        const auto map_hash = FileSha256(request.map_file_path);
        const auto fit_start = Clock::now();
        const auto result = core::RunCommand(request);
        const auto end = Clock::now();
        if (FileSha256(request.map_file_path) != map_hash) throw std::runtime_error("Fixed Map fingerprint changed.");
        for (const auto & issue : result.issues) std::cerr << issue.message << '\n';
        std::optional<std::size_t> rss;
#if defined(__APPLE__) || defined(__linux__)
        rusage usage{};
        if (getrusage(RUSAGE_SELF, &usage) == 0 && usage.ru_maxrss > 0)
        {
            rss = static_cast<std::size_t>(usage.ru_maxrss);
#ifdef __linux__
            *rss *= 1024;
#endif
        }
#endif
        std::cout << json::serialize(json::object{{"key",request.saved_key_tag},{"map_sha256",map_hash},
            {"model_sha256",FileSha256(request.model_file_path)},{"original_model_sha256",FileSha256(clean)},
            {"sigma",sigma},{"seed",seed},{"source_index",source_index},{"role",0},{"jobs",jobs},
            {"outcome",static_cast<int>(result.outcome)},{"selected_chains",json::value_from(request.selected_chain_ids)},
            {"written_nonhydrogen",written},{"moved_imported_nonhydrogen",moved},{"peak_rss_bytes",json::value_from(rss)},
            {"fit_seconds",std::chrono::duration<double>(end - fit_start).count()},
            {"total_seconds",std::chrono::duration<double>(Clock::now() - start).count()}}) << '\n';
        return result.succeeded ? 0 : 1;
    }
    catch (const std::exception & error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

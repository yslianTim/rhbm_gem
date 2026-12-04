#include "core/embedding/AtomEmbeddingOutput.hpp"
#include "core/embedding/AtomEmbeddingFeatures.hpp"
#include "core/features/FeatureScaler.hpp"
#include "core/embedding/UmapSpotCategories.hpp"
#include "data/io/detail/PersistenceSchema.hpp"
#include <rhbm_gem/core/CommandTypes.hpp>

#include <rhbm_gem/utils/domain/FilePathHelper.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>
#include <rhbm_gem/utils/hrl/GaussianEstimationTypes.hpp>

#include <boost/json.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <system_error>
#include <utility>

namespace rhbm_gem::core::embedding {

namespace {

constexpr std::string_view kOutputPrefix{"atom_feature_embedding_"};

void WriteCsvField(std::ostream & output, std::string_view value)
{
    if (value.find_first_of(",\"\r\n") == std::string_view::npos)
    {
        output << value;
        return;
    }
    output << '"';
    for (const char character : value)
    {
        if (character == '"') output << '"';
        output << character;
    }
    output << '"';
}

bool WriteEmbedding(
    const std::filesystem::path & output_path,
    const PreparedAtomEmbeddingInput & prepared,
    const AtomEmbeddingResult & result,
    const AtomFeatureEmbeddingRequest & request,
    std::string & error_message)
{
    std::ofstream output{ output_path, std::ios::out | std::ios::trunc };
    if (!output.is_open())
    {
        error_message = "Failed to open UMAP output file '"
            + output_path.string() + "'.";
        return false;
    }

    output << "serial id,residue,spot";
    for (const auto & definition : GetAtomEmbeddingFeatureDefinitions()) output << ',' << definition.name;
    output << ",umap x,umap y,mean shift x,mean shift y,bin number\n";
    output << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (std::size_t observation = 0;
        observation < prepared.feature_rows.size();
        ++observation)
    {
        const auto & row{ prepared.feature_rows[observation] };
        output << row.serial_id << ',';
        WriteCsvField(output, row.residue);
        output << ',';
        WriteCsvField(output, row.spot);
        for (std::size_t feature = 0;
            feature < kAtomEmbeddingFeatureCount;
            ++feature)
        {
            output << ',';
            if (!std::isfinite(row.features[feature])) continue;
            output << row.features[feature];
        }
        const auto offset{ observation * kOutputDimensionCount };
        output << ',' << result.coordinates[offset] << ',' << result.coordinates[offset + 1]
            << ',' << result.mean_shift_coordinates[offset] << ',' << result.mean_shift_coordinates[offset + 1]
            << ',' << result.binning.point_bin_numbers[observation];
        output << '\n';
    }
    output.close();
    boost::json::array output_features;
    boost::json::object semantics, feature_exclusions, unavailable_reasons;
    const auto definitions = GetAtomEmbeddingFeatureDefinitions();
    for (std::size_t index = 0; index < definitions.size(); ++index)
    {
        const auto & definition = definitions[index];
        const auto & availability = prepared.availability[index];
        output_features.emplace_back(definition.name);
        semantics[definition.name] = definition.semantics;
        feature_exclusions[definition.name] = definition.include_in_umap ? availability.unavailable : 0;
        boost::json::object reasons;
        for (const auto & [reason, count] : availability.reasons) reasons[reason] = count;
        unavailable_reasons[definition.name] = std::move(reasons);
    }
    boost::json::value map_normalization;
    if (const auto & normalization{ prepared.map_normalization }; normalization)
    {
        map_normalization = boost::json::object{
            { "requested", normalization->requested },
            { "applied", normalization->applied },
            { "divisor", normalization->divisor }
        };
    }
    boost::json::value reconstruction;
    if (!prepared.reconstruction_contract.empty())
    {
        reconstruction = boost::json::object{
            { "contract", prepared.reconstruction_contract },
            { "donor_policy", prepared.reconstruction_donor_policy },
            { "qualified_donors", prepared.reconstruction_donors },
            { "reconstructed_halos", prepared.reconstructed_halos },
        };
    }
    const auto & statistics = prepared.joint_statistics;

    const auto region_metadata = [](PeelingRegion region)
    {
        const auto bounds = GetPeelingRegionBounds(region);
        return boost::json::object{
            { "min_distance", bounds.min_distance },
            { "max_distance", bounds.max_distance },
            { "min_inclusive", bounds.min_inclusive },
            { "max_inclusive", bounds.max_inclusive }
        };
    };
    std::ofstream metadata(output_path.string() + ".metadata.json");
    boost::json::object metadata_fields{
        { "output_format_version", 2 },
        { "feature_contract", "geometry-peeling-relative-joint-v1" },
        { "embedding_count", 1 },
        { "estimator", "joint-components" },
        { "output_features", std::move(output_features) },
        { "feature_values", "before UMAP MAD standardization" },
        { "features", boost::json::value_from(GetAtomEmbeddingFeatureNames()) },
        { "joint_run_id", prepared.joint_run_id.empty() ? boost::json::value{} : boost::json::value{prepared.joint_run_id} },
        { "joint_population", boost::json::object{
            { "complete", prepared.accepted_population_complete },
            { "accepted_output", statistics.accepted_output },
            { "accepted_buffer", statistics.accepted_buffer },
            { "fixed_halo", prepared.fixed_halo },
            { "median_amplitude", boost::json::value_from(statistics.median_amplitude) },
            { "median_width_angstrom", boost::json::value_from(statistics.median_width) },
            { "median_integrated_magnitude", boost::json::value_from(statistics.median_magnitude) } } },
        { "model_response_features", boost::json::object{
            { "parameter_source", "qualified accepted Joint component points" },
            { "charge_semantics", "C is a signed charge-kernel coefficient; derived ratios describe the fitted model response" },
            { "signal_radius_angstrom", GetPeelingRegionBounds(PeelingRegion::Signal).max_distance },
            { "integral_measure", "spherical volume (4*pi*r^2 dr)" } } },
        { "peeling_mode", PostFitPeelingContract },
        { "contributor_reconstruction", std::move(reconstruction) },
        { "sqlite_schema_version", persistence_schema::SQLite },
        { "peeling_ratio_definition", PeelingRatioDefinition },
        { "peeling_ratio_range", boost::json::array{ 0, 1 } },
        { "peeling_ratio_regions", boost::json::object{
            { "signal", region_metadata(PeelingRegion::Signal) },
            { "tail", region_metadata(PeelingRegion::Tail) } } },
        { "map_normalization", map_normalization },
        { "column_semantics", std::move(semantics) },
        { "standardization", "mad-robust-scaling" },
        { "standardization_parameters", boost::json::object{
            { "center", "median" },
            { "scale", "normalized-mad" },
            { "normal_consistency_factor", features::kMadNormalConsistencyFactor },
            { "zero_mad_policy", "nonzero-deviation-median" },
            { "constant_feature_policy", "zero" } } },
        { "constant_features", boost::json::value_from(prepared.constant_features) },
        { "zero_mad_fallback_features", boost::json::value_from(prepared.features.zero_mad_fallback_features) },
        { "included_rows", prepared.feature_rows.size() },
        { "excluded_rows", prepared.excluded_rows },
        { "feature_exclusions", std::move(feature_exclusions) },
        { "unavailable_reasons", std::move(unavailable_reasons) },
        { "effective_neighbors", prepared.effective_neighbors },
        { "umap_parameters", boost::json::object{
            { "requested_neighbors", request.num_neighbors },
            { "min_dist", request.min_dist },
            { "epochs", request.num_epochs },
            { "seed", request.random_seed },
            { "jobs", request.job_count } } }
    };
    metadata << boost::json::serialize(metadata_fields);
    metadata.close();
    if (!metadata)
    {
        error_message = "Failed to write UMAP metadata.";
        return false;
    }
    if (!output)
    {
        error_message = "Failed while writing UMAP output file '"
            + output_path.string() + "'.";
        return false;
    }
    return true;
}

bool WriteMeanShiftBins(
    const PreparedAtomEmbeddingInput & prepared,
    const UmapBinning & binning,
    const std::filesystem::path & output_path,
    std::string & error_message)
{
    std::ofstream output{ output_path };
    if (!output.is_open())
    {
        error_message = "Failed to open UMAP mean shift bin output file '" + output_path.string() + "'.";
        return false;
    }
    output << "bin number,bin x,bin y,point count";
    for (const auto & definition : GetAtomEmbeddingFeatureDefinitions())
        output << ',' << definition.name << " median of bin";
    output << ",spot class count,1st dominate spot,1st dominate spot count,1st dominate spot count ratio,"
        "2nd dominate spot,2nd dominate spot count,2nd dominate spot count ratio,"
        "3rd dominate spot,3rd dominate spot count,3rd dominate spot count ratio";
    output << '\n' << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (const auto & [index, bin] : binning.bins)
    {
        std::map<std::string, std::size_t> spot_counts;
        for (const auto point : bin.points)
        {
            const auto element{ prepared.elements[point] };
            const auto spot_index{ prepared.configured_spot_indices[point] };
            const auto label{ spot_index ? std::string(kConfiguredUmapSpots[*spot_index].label)
                : GetOtherUmapSpotLabel(element) };
            ++spot_counts[label];
        }
        output << bin.number << ',' << index[0] << ',' << index[1] << ',' << bin.points.size();
        for (const auto & median : bin.feature_medians)
        {
            output << ',';
            if (median) output << *median;
        }
        std::vector<std::pair<std::string_view, std::size_t>> ranked_spots(
            spot_counts.begin(), spot_counts.end());
        std::sort(ranked_spots.begin(), ranked_spots.end(), [](const auto & lhs, const auto & rhs)
        {
            if (lhs.second != rhs.second) return lhs.second > rhs.second;
            return lhs.first < rhs.first;
        });
        output << ',' << ranked_spots.size();
        for (std::size_t rank = 0; rank < 3; ++rank)
        {
            if (rank >= ranked_spots.size())
            {
                output << ",,0,0";
                continue;
            }
            const auto & [label, count]{ ranked_spots[rank] };
            output << ',';
            WriteCsvField(output, label);
            output << ',' << count << ','
                << static_cast<double>(count) / static_cast<double>(bin.points.size());
        }
        output << '\n';
    }
    output.close();
    if (!output)
    {
        error_message = "Failed while writing UMAP mean shift bin output file '" + output_path.string() + "'.";
        return false;
    }
    return true;
}

} // namespace

std::filesystem::path GetEmbeddingOutputPath(
    const std::filesystem::path & output_dir,
    const std::string & model_key_tag)
{
    return output_dir / (std::string(kOutputPrefix) + path_helper::EnsureSanitizedTag(model_key_tag) + ".csv");
}

bool WriteEmbeddingOutputs(
    const std::filesystem::path & output_path,
    const PreparedAtomEmbeddingInput & prepared,
    const AtomEmbeddingResult & result,
    const AtomFeatureEmbeddingRequest & request,
    std::string & error_message)
{
    if (!WriteEmbedding(output_path, prepared, result, request, error_message)) return false;
    Logger::Log(LogLevel::Info, "UMAP embedding written to: " + output_path.string());

    const auto output_stem{ output_path.parent_path() / output_path.stem() };
    if (!WriteMeanShiftBins(prepared, result.binning,
        output_stem.string() + "_mean_shift_bins.csv", error_message))
    {
        return false;
    }
    Logger::Log(LogLevel::Info,
        "UMAP mean shift bin count: " + std::to_string(result.binning.bins.size()));

    auto previous_name = output_stem.filename().string();
    if (previous_name.starts_with(kOutputPrefix))
    {
        previous_name.replace(0, kOutputPrefix.size(), "umap_embedding_");
        for (const auto suffix : {"_second_umap_mean_shift_bins.csv", "_second_umap.pdf", "_second_umap_mean_shift.pdf"})
        {
            const auto previous = output_stem.parent_path() / (previous_name + suffix);
            std::error_code error;
            if (std::filesystem::exists(std::filesystem::symlink_status(previous, error)))
                Logger::Log(LogLevel::Warning, "Previous UMAP output remains in this folder: " + previous.string());
        }
    }
    return true;
}

} // namespace rhbm_gem::core::embedding

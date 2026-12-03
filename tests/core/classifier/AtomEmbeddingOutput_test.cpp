#include <gtest/gtest.h>

#include "core/classifier/UmapEmbeddingAlgorithm.hpp"
#include "core/classifier/AtomEmbeddingFeatures.hpp"
#include "core/classifier/AtomEmbeddingOutput.hpp"
#include "support/CommandTestHelpers.hpp"

#include <algorithm>
#include <fstream>
#include <limits>

namespace rhbm_gem::core::classifier {

TEST(AtomEmbeddingOutputTest, WritesEmptyUnavailableValuesAndLeavesPreviousArtifactsInPlace)
{
    const command_test::ScopedTempDir dir{ "umap_unavailable_output_features" };
    const auto output_path = GetEmbeddingOutputPath(dir.path(), "model");
    const auto bins_path = dir.path() / "atom_feature_embedding_model_mean_shift_bins.csv";
    const auto previous = dir.path() / "umap_embedding_model_second_umap_mean_shift_bins.csv";
    const auto legacy_csv = dir.path() / "umap_embedding_model.csv";
    std::ofstream(previous) << "previous summary\n";
    std::ofstream(legacy_csv) << "legacy output\n";

    PreparedAtomEmbeddingInput prepared;
    prepared.feature_rows.resize(3);
    prepared.configured_spot_indices = {1, 1, 1};
    prepared.elements = {Element::CARBON, Element::CARBON, Element::CARBON};
    for (std::size_t index = 0; index < prepared.feature_rows.size(); ++index)
    {
        auto & row = prepared.feature_rows[index];
        row.serial_id = static_cast<int>(index + 1);
        row.residue = "ALA";
        row.spot = "C,\"A";
        row.features[4] = std::numeric_limits<double>::quiet_NaN();
        row.features[5] = 4.0;
        row.features[6] = -2.0;
        row.features[7] = std::numeric_limits<double>::infinity();
        row.features[8] = -0.5;
    }
    AtomEmbeddingResult result;
    result.coordinates = {-1.0, 1.0, 0.0, 0.0, 1.0, -1.0};
    result.mean_shift_coordinates = result.coordinates;
    result.binning = BinMeanShiftEmbedding(
        prepared.feature_rows, result.mean_shift_coordinates, GetUmapSpatialScale(result.coordinates));
    PopulateBinFeatureMedians(prepared.feature_rows, result.binning);

    std::string error;
    testing::internal::CaptureStderr();
    const auto written = WriteEmbeddingOutputs(output_path, prepared, result, AtomFeatureEmbeddingRequest{}, error);
    const auto diagnostics = testing::internal::GetCapturedStderr();
    ASSERT_TRUE(written) << error;
    EXPECT_NE(diagnostics.find(previous.string()), std::string::npos);
    std::string line;
    ASSERT_TRUE(std::getline(std::ifstream(previous), line));
    EXPECT_EQ(line, "previous summary");
    ASSERT_TRUE(std::getline(std::ifstream(legacy_csv), line));
    EXPECT_EQ(line, "legacy output");

    std::ifstream points(output_path);
    ASSERT_TRUE(std::getline(points, line));
    EXPECT_EQ(std::count(line.begin(), line.end(), ','), 16);
    for (std::size_t index = 0; index < prepared.feature_rows.size(); ++index)
    {
        ASSERT_TRUE(std::getline(points, line));
        EXPECT_NE(line.find(",ALA,\"C,\"\"A\",0,0,0,0,,4,-2,,-0.5,"), std::string::npos);
    }
    EXPECT_FALSE(std::getline(points, line));

    std::ifstream bins(bins_path);
    ASSERT_TRUE(std::getline(bins, line));
    EXPECT_EQ(std::count(line.begin(), line.end(), ','), 22);
    for (std::size_t index = 0; index < prepared.feature_rows.size(); ++index)
    {
        ASSERT_TRUE(std::getline(bins, line));
        EXPECT_TRUE(line.ends_with(",1,0,0,0,0,,4,-2,,-0.5,1,CA,1,1,,0,0,,0,0")) << line;
    }
    EXPECT_FALSE(std::getline(bins, line));
}

} // namespace rhbm_gem::core::classifier

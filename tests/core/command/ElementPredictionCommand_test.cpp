#include "support/CommandTestHelpers.hpp"
#include "utils/domain/FileFingerprint.hpp"

#include <boost/json.hpp>
#include <gtest/gtest.h>

#include <fstream>

namespace rhbm_gem::core {
namespace {

namespace fs = std::filesystem;
namespace json = boost::json;

void SaveClassificationFixture(const fs::path & path, const std::string & key)
{
    std::vector<std::unique_ptr<AtomObject>> atoms;
    for (const auto serial : {1, 2, 3})
    {
        auto atom = std::make_unique<AtomObject>();
        atom->SetSerialID(serial);
        atom->SetPosition(static_cast<double>(serial), 0., 0.);
        atom->SetElement(Element::CARBON);
        atom->SetAtomID("C");
        atom->SetComponentID("ALA");
        atom->SetChainID("A");
        atom->SetSequenceID(1);
        atoms.push_back(std::move(atom));
    }
    ModelObject model(std::move(atoms));
    model.SelectAllAtoms();
    DataRepository(path).SaveModel(model, key);
}

TEST(ElementPredictionCommand, CliDefaultsToOpenSetAndWritesVerifiedReadOnlyResults)
{
    const command_test::ScopedTempDir sandbox("element_prediction");
    const auto database = sandbox.path() / "input.sqlite";
    const auto results = sandbox.path() / "results";
    const auto inventory = sandbox.path() / "ids.txt";
    SaveClassificationFixture(database, "query");
    std::ofstream(inventory) << "2\n";
    const auto before = FileSha256(database);
    const auto state = fs::last_write_time(database);
#ifndef _WIN32
    fs::permissions(database, fs::perms::owner_read, fs::perm_options::replace);
#endif
    std::vector<std::string> args{"RHBM-GEM","element_prediction","-d",database.string(),
        "-k","query","-o",results.string(),"--atom-ids",inventory.string(),"-v","0"};
    const auto run = [&] {
        std::vector<char *> argv;
        for (auto & arg : args) argv.push_back(arg.data());
        return RunCommandCLI(static_cast<int>(argv.size()), argv.data());
    };
    ASSERT_EQ(run(), 0);
    const auto csv = results / "query_element_prediction.csv";
    ASSERT_TRUE(fs::is_regular_file(csv));
    std::ifstream sidecar(results / "query_element_prediction_metadata.json");
    const auto metadata = json::parse(sidecar).as_object();
    EXPECT_EQ(metadata.at("output_format_version").to_number<int>(), 4);
    EXPECT_EQ(metadata.at("model_format_version").to_number<int>(), 13);
    const auto & rejection = metadata.at("rejection").as_object();
    EXPECT_EQ(rejection.at("calibration_method").as_string(), "leave-one-reconstruction-out");
    EXPECT_EQ(rejection.at("provenance").as_object().at("integrated").as_array().size(), 34u);
    EXPECT_EQ(metadata.at("feature_contract").as_string(), "local-geometry-integrated-own-signal-robust-shell-contrast-weighted-angular-cosine-dispersion-mad-v1");
    const auto & classifier = metadata.at("classifier").as_object();
    EXPECT_EQ(classifier.at("geometry").as_string(), "normalized-distance-sum-neighbor-means-and-weighted-angular-cosine-dispersion");
    EXPECT_EQ(classifier.at("signal").as_string(), "integrated-jce-own-signal");
    const json::array feature_names{"normalized_neighbor_distance_sum", "mean_4nn_distance",
        "mean_3nn_distance", "mean_2nn_distance",
        "relative_integrated_magnitude", "relative_width", "signed_integrated_charge_fraction",
        "robust_shell_contrast_1_2a", "weighted_angular_cosine_dispersion"};
    EXPECT_EQ(classifier.at("angular_weight_center").as_string(), "third-nearest-distance");
    EXPECT_EQ(classifier.at("angular_transition_width_angstrom").to_number<double>(), 1.);
    EXPECT_EQ(classifier.at("feature_names").as_array(), feature_names);
    EXPECT_EQ(metadata.at("target_scope").as_string(), "explicit-output-serials");
    EXPECT_EQ(metadata.at("target_count").to_number<int>(), 1);
    EXPECT_EQ(metadata.at("status_counts").as_object().at("unavailable").to_number<int>(), 1);
    EXPECT_EQ(metadata.at("csv_sha256").as_string(), FileSha256(csv));
    EXPECT_EQ(FileSha256(database), before);
    EXPECT_EQ(fs::last_write_time(database), state);
    std::ifstream rows(csv);
    std::string line;
    ASSERT_TRUE(std::getline(rows, line));
    EXPECT_EQ(line.find("geometry_nonconformity"), std::string::npos);
    ASSERT_TRUE(std::getline(rows, line));
    EXPECT_TRUE(line.starts_with("2,"));
    EXPECT_FALSE(std::getline(rows, line));
}

TEST(ElementPredictionCommand, RejectsOutOfScopeAndPreservesResultsOnPublicationFailure)
{
    const command_test::ScopedTempDir sandbox("element_prediction_errors");
    ElementPredictionRequest request;
    request.database_path = sandbox.path() / "input.sqlite";
    request.model_key_tag = "../query";
    request.output_dir = sandbox.path();
    request.atom_ids_path = sandbox.path() / "ids.txt";
    SaveClassificationFixture(request.database_path, request.model_key_tag);
    const auto csv = sandbox.path() / "..%2Fquery_element_prediction.csv";
    const auto metadata = sandbox.path() / "..%2Fquery_element_prediction_metadata.json";
    const auto previous_csv = sandbox.path() / "..%2Fquery_atom_classification.csv";
    const auto previous_metadata = sandbox.path() / "..%2Fquery_atom_classification_metadata.json";
    std::ofstream(previous_csv) << "previous predictions\n";
    std::ofstream(previous_metadata) << "previous metadata\n";
    const auto previous_csv_digest = FileSha256(previous_csv);
    const auto previous_metadata_digest = FileSha256(previous_metadata);
    std::ofstream(request.atom_ids_path) << "99\n";
    EXPECT_FALSE(RunCommand(request).succeeded);
    EXPECT_FALSE(fs::exists(csv));
    EXPECT_FALSE(fs::exists(metadata));

    std::ofstream(request.atom_ids_path) << "1\n";
    ASSERT_TRUE(RunCommand(request).succeeded);
    const auto digest = FileSha256(csv);
    ASSERT_TRUE(fs::remove(metadata));
    ASSERT_TRUE(fs::create_directory(metadata));
    request.atom_ids_path.clear();
    EXPECT_FALSE(RunCommand(request).succeeded);
    EXPECT_EQ(FileSha256(csv), digest);
    EXPECT_TRUE(fs::is_directory(metadata));
    EXPECT_EQ(FileSha256(previous_csv), previous_csv_digest);
    EXPECT_EQ(FileSha256(previous_metadata), previous_metadata_digest);
}

} // namespace
} // namespace rhbm_gem::core

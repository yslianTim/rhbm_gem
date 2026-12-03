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

TEST(AtomClassificationCommand, CliRequiresExplicitScopeAndWritesVerifiedReadOnlyResults)
{
    const command_test::ScopedTempDir sandbox("atom_classification");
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
    std::vector<std::string> args{"RHBM-GEM","atom_classification","-d",database.string(),
        "-k","query","-o",results.string(),"--atom-ids",inventory.string(),"-v","0"};
    const auto run = [&] {
        std::vector<char *> argv;
        for (auto & arg : args) argv.push_back(arg.data());
        return RunCommandCLI(static_cast<int>(argv.size()), argv.data());
    };
    EXPECT_NE(run(), 0);
    EXPECT_FALSE(fs::exists(results));
    args.emplace_back("--assume-cnos");
    ASSERT_EQ(run(), 0);
    const auto csv = results / "query_atom_classification.csv";
    ASSERT_TRUE(fs::is_regular_file(csv));
    std::ifstream sidecar(results / "query_atom_classification_metadata.json");
    const auto metadata = json::parse(sidecar).as_object();
    EXPECT_EQ(metadata.at("target_scope").as_string(), "explicit-output-serials");
    EXPECT_EQ(metadata.at("target_count").to_number<int>(), 1);
    EXPECT_EQ(metadata.at("fallback_count").to_number<int>(), 1);
    EXPECT_EQ(metadata.at("csv_sha256").as_string(), FileSha256(csv));
    EXPECT_EQ(FileSha256(database), before);
    EXPECT_EQ(fs::last_write_time(database), state);
    std::ifstream rows(csv);
    std::string line;
    ASSERT_TRUE(std::getline(rows, line));
    ASSERT_TRUE(std::getline(rows, line));
    EXPECT_TRUE(line.starts_with("2,"));
    EXPECT_FALSE(std::getline(rows, line));
}

TEST(AtomClassificationCommand, RejectsOutOfScopeAndPreservesResultsOnPublicationFailure)
{
    const command_test::ScopedTempDir sandbox("atom_classification_errors");
    AtomClassificationRequest request;
    request.database_path = sandbox.path() / "input.sqlite";
    request.model_key_tag = "../query";
    request.assume_cnos = true;
    request.output_dir = sandbox.path();
    request.atom_ids_path = sandbox.path() / "ids.txt";
    SaveClassificationFixture(request.database_path, request.model_key_tag);
    const auto csv = sandbox.path() / "..%2Fquery_atom_classification.csv";
    const auto metadata = sandbox.path() / "..%2Fquery_atom_classification_metadata.json";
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
}

} // namespace
} // namespace rhbm_gem::core

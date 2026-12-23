#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "support/CommandTestHelpers.hpp"
#include "core/command/detail/PotentialAnalysisDiagnostics.hpp"
#include <rhbm_gem/core/CommandSystem.hpp>
#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/io/ModelMapFileIO.hpp>
#include <rhbm_gem/data/object/JointAnalysisResult.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>

using namespace rhbm_gem;
using namespace rhbm_gem::core;

namespace {

bool HasDiagnosticForOption(
    const std::vector<CommandDiagnostic> & issues,
    std::string_view option_name)
{
    return std::any_of(
        issues.begin(),
        issues.end(),
        [option_name](const CommandDiagnostic & issue)
        {
            return issue.option_name == option_name;
        });
}

MapObject MakeConstantMapObject()
{
    std::array<int, 3> grid_size{ 2, 2, 2 };
    std::array<double, 3> grid_spacing{ 1.0, 1.0, 1.0 };
    std::array<double, 3> origin{ 0.0, 0.0, 0.0 };
    auto values{ std::make_unique<double[]>(8) };
    for (size_t i = 0; i < 8; ++i)
    {
        values[i] = 1.0;
    }
    return MapObject{ grid_size, grid_spacing, origin, std::move(values) };
}

std::filesystem::path WriteConstantMapFixture(const std::filesystem::path & output_dir)
{
    std::filesystem::create_directories(output_dir);
    const auto map_path{ output_dir / "constant.map" };
    auto map_object{ MakeConstantMapObject() };
    WriteMap(map_path, map_object);
    return map_path;
}

std::filesystem::path WriteCarbonHydrogenModelFixture(const std::filesystem::path & output_dir)
{
    std::filesystem::create_directories(output_dir);
    const auto model_path{ output_dir / "carbon_hydrogen.cif" };
    std::ofstream outfile{ model_path };
    outfile
        << "data_carbon_hydrogen\n"
        << "#\n"
        << "loop_\n"
        << "_atom_type.symbol\n"
        << "C\n"
        << "H\n"
        << "#\n"
        << "loop_\n"
        << "_atom_site.group_PDB\n"
        << "_atom_site.id\n"
        << "_atom_site.type_symbol\n"
        << "_atom_site.label_atom_id\n"
        << "_atom_site.label_alt_id\n"
        << "_atom_site.label_comp_id\n"
        << "_atom_site.label_asym_id\n"
        << "_atom_site.label_seq_id\n"
        << "_atom_site.Cartn_x\n"
        << "_atom_site.Cartn_y\n"
        << "_atom_site.Cartn_z\n"
        << "_atom_site.occupancy\n"
        << "_atom_site.B_iso_or_equiv\n"
        << "_atom_site.pdbx_PDB_model_num\n"
        << "ATOM 1 C CA . ALA A 1 0.0 0.0 0.0 1.0 0.0 1\n"
        << "ATOM 2 H H . ALA A 1 1.0 0.0 0.0 1.0 0.0 1\n"
        << "#\n";
    return model_path;
}

std::filesystem::path WriteBackboneSideChainModelFixture(const std::filesystem::path & output_dir)
{
    std::filesystem::create_directories(output_dir);
    const auto model_path{ output_dir / "backbone_side_chain.cif" };
    std::ofstream outfile{ model_path };
    outfile
        << "data_backbone_side_chain\n"
        << "#\n"
        << "loop_\n"
        << "_atom_type.symbol\n"
        << "C\n"
        << "#\n"
        << "loop_\n"
        << "_atom_site.group_PDB\n"
        << "_atom_site.id\n"
        << "_atom_site.type_symbol\n"
        << "_atom_site.label_atom_id\n"
        << "_atom_site.label_alt_id\n"
        << "_atom_site.label_comp_id\n"
        << "_atom_site.label_asym_id\n"
        << "_atom_site.label_seq_id\n"
        << "_atom_site.Cartn_x\n"
        << "_atom_site.Cartn_y\n"
        << "_atom_site.Cartn_z\n"
        << "_atom_site.occupancy\n"
        << "_atom_site.B_iso_or_equiv\n"
        << "_atom_site.pdbx_PDB_model_num\n"
        << "ATOM 1 C CA . ALA A 1 0.0 0.0 0.0 1.0 0.0 1\n"
        << "ATOM 2 C CB . ALA A 1 3.0 0.0 0.0 1.0 0.0 1\n"
        << "#\n";
    return model_path;
}

std::filesystem::path FindGeneratedMapPath(const std::filesystem::path & output_dir)
{
    for (const auto & entry : std::filesystem::directory_iterator(output_dir))
    {
        if (entry.is_regular_file() && entry.path().extension() == ".map")
        {
            return entry.path();
        }
    }
    return {};
}

int RunCli(std::vector<std::string> args)
{
    std::vector<char *> argv;
    argv.reserve(args.size());
    for (auto & arg : args)
    {
        argv.push_back(arg.data());
    }
    return RunCommandCLI(static_cast<int>(argv.size()), argv.data());
}

std::vector<int> SelectedSerialIds(const ModelObject & model)
{
    std::vector<int> serial_ids;
    for (const auto * atom : model.GetSelectedAtoms())
    {
        serial_ids.push_back(atom->GetSerialID());
    }
    return serial_ids;
}

PotentialJointRequest MakeNormalizationScenarioRequest(
    const std::filesystem::path & temp_dir,
    const std::filesystem::path & map_path)
{
    PotentialJointRequest request{};
    request.database_path = temp_dir / "analysis.sqlite";
    request.model_file_path = command_test::TestDataPath("test_model.cif");
    request.map_file_path = map_path;
    return request;
}

} // namespace

TEST(CommandScenariosTest, MapSimulationRejectsAllInvalidBlurringWidthsAtPrepare)
{
    MapSimulationRequest request{};
    request.model_file_path = command_test::TestDataPath("test_model.cif");
    request.blurring_width_list = { -1.0, 0.0 };

    const auto result{ RunCommand(request) };

    EXPECT_FALSE(result.succeeded);
    EXPECT_TRUE(HasDiagnosticForOption(result.issues, "request"));
}

TEST(CommandScenariosTest, PotentialJointRequiresManifestWhenSimulationEnabled)
{
    command_test::ScopedTempDir temp_dir{ "potential_joint_missing_manifest" };
    auto request{ MakeNormalizationScenarioRequest(temp_dir.path(), WriteConstantMapFixture(temp_dir.path())) };
    request.simulation_flag = true;

    const auto result{ RunCommand(request) };

    EXPECT_FALSE(result.succeeded);
    EXPECT_TRUE(HasDiagnosticForOption(result.issues, "-m,--map"));
    EXPECT_FALSE(std::filesystem::exists(request.database_path));
}

TEST(CommandScenariosTest, PotentialJointDefaultsToAllChains)
{
    PotentialJointRequest request{};

    EXPECT_TRUE(request.selected_chain_ids.empty());
}

TEST(CommandScenariosTest, MapSimulationDefaultsToIncludingHydrogen)
{
    MapSimulationRequest request{};

    EXPECT_FALSE(request.exclude_hydrogen);
}

TEST(CommandScenariosTest, MapSimulationDefaultsToAllAtoms)
{
    MapSimulationRequest request{};

    EXPECT_FALSE(request.only_backbone);
}

TEST(CommandScenariosTest, PotentialJointRejectsEmptySavedKeyAtParse)
{
    PotentialJointRequest request{};
    request.saved_key_tag = "";

    const auto result{ RunCommand(request) };

    EXPECT_FALSE(result.succeeded);
    EXPECT_TRUE(HasDiagnosticForOption(result.issues, "-k,--save-key"));
}

TEST(CommandScenariosTest, PotentialJointSkipsStandardQScoreOutsideMap)
{
    command_test::ScopedTempDir temp_dir{ "potential_joint_qscore_boundary_failure" };
    const auto map_path{ WriteConstantMapFixture(temp_dir.path() / "maps") };
    auto request{ MakeNormalizationScenarioRequest(temp_dir.path(), map_path) };

    const auto result{ RunCommand(request) };

    EXPECT_TRUE(result.succeeded);
    EXPECT_TRUE(std::filesystem::exists(request.database_path));
}

TEST(CommandScenariosTest, PotentialJointSelectsAllChainsAndExcludesHydrogen)
{
    command_test::ScopedTempDir temp_dir{ "potential_joint_all_chains" };
    const auto model_path{ command_test::TestDataPath("potential_analysis_multichain.cif") };
    const auto map_path{
        command_test::GenerateMapFile(temp_dir.path() / "maps", model_path)
    };
    const auto database_path{ temp_dir.path() / "analysis.sqlite" };

    PotentialJointRequest include_request{};
    include_request.output_dir = temp_dir.path() / "analysis_output";
    include_request.database_path = database_path;
    include_request.model_file_path = model_path;
    include_request.map_file_path = map_path;
    include_request.saved_key_tag = "all_chains";
    include_request.verbosity = 0;
    const auto result = RunCommand(include_request);
    ASSERT_TRUE(result.succeeded);
    EXPECT_EQ(result.outcome, CommandOutcome::JointNotConverged);

    DataRepository repository{ database_path };
    auto model{ repository.LoadModel("all_chains") };
    ASSERT_NE(model, nullptr);
    ASSERT_EQ(model->GetNumberOfAtom(), 8u);
    ASSERT_EQ(model->GetSelectedAtomCount(), 6u);
    std::vector<int> selected_ids;
    for (const auto * atom : model->GetSelectedAtoms())
    {
        EXPECT_NE(atom->GetElement(), Element::HYDROGEN);
        selected_ids.push_back(atom->GetSerialID());
    }
    EXPECT_EQ(selected_ids, (std::vector<int>{ 1, 2, 3, 4, 5, 6 }));
}

TEST(CommandScenariosTest, PotentialJointSelectsBackboneAndSideChainAtoms)
{
    command_test::ScopedTempDir temp_dir{ "potential_joint_backbone_and_sidechain" };
    const auto model_path{ WriteBackboneSideChainModelFixture(temp_dir.path() / "models") };
    const auto map_path{
        command_test::GenerateMapFile(temp_dir.path() / "maps", model_path)
    };
    const auto database_path{ temp_dir.path() / "analysis.sqlite" };

    PotentialJointRequest all_atom_request{};
    all_atom_request.output_dir = temp_dir.path() / "analysis_output";
    all_atom_request.database_path = database_path;
    all_atom_request.model_file_path = model_path;
    all_atom_request.map_file_path = map_path;
    all_atom_request.saved_key_tag = "all_atoms";
    all_atom_request.verbosity = 0;
    const auto result = RunCommand(all_atom_request);
    ASSERT_TRUE(result.succeeded);
    EXPECT_EQ(result.outcome, CommandOutcome::JointNotConverged);

    DataRepository repository{ database_path };
    auto all_atom_model{ repository.LoadModel("all_atoms") };
    ASSERT_NE(all_atom_model, nullptr);
    ASSERT_EQ(all_atom_model->GetSelectedAtomCount(), 2u);
    EXPECT_EQ(SelectedSerialIds(*all_atom_model), (std::vector<int>{1,2}));
    EXPECT_TRUE(std::isnan(all_atom_model->GetStandardAverageQScore()));
    EXPECT_TRUE(std::isnan(all_atom_model->GetReferenceHeight()));
    EXPECT_TRUE(std::isnan(all_atom_model->GetReferenceOffset()));
    for (const auto & atom : all_atom_model->GetAtomList())
    {
        EXPECT_EQ(atom->GetElement(), Element::UNK);
        EXPECT_EQ(atom->GetSpot(), Spot::UNK);
        EXPECT_TRUE(std::isnan(atom->GetStandardQScore()));
    }
}

TEST(CommandScenariosTest, PotentialJointCliSelectsCommaSeparatedTargetChains)
{
    command_test::ScopedTempDir temp_dir{ "potential_joint_cli_chain_selection" };
    const auto model_path{ command_test::TestDataPath("potential_analysis_multichain.cif") };
    const auto map_path{
        command_test::GenerateMapFile(temp_dir.path() / "maps", model_path)
    };
    const auto database_path{ temp_dir.path() / "analysis.sqlite" };
    testing::internal::CaptureStderr();
    const auto result{ RunCli({
        "RHBM-GEM", "potential_joint",
        "--model", model_path.string(), "--map", map_path.string(),
        "--database", database_path.string(), "--folder", (temp_dir.path() / "out").string(),
        "--save-key", "cli", "--select-chain", "C, A", "--verbose", "2" }) };
    const auto warnings{ testing::internal::GetCapturedStderr() };
    ASSERT_EQ(result, 3);
    EXPECT_EQ(warnings.find("low_pass_filter.py"), std::string::npos);

    DataRepository repository{ database_path };
    const auto model{ repository.LoadModel("cli") };
    ASSERT_NE(model, nullptr);
    EXPECT_EQ(model->GetNumberOfAtom(), 8u);
    EXPECT_EQ(SelectedSerialIds(*model), (std::vector<int>{ 1, 2, 5, 6 }));

    EXPECT_TRUE(std::isnan(model->GetStandardAverageQScore()));
    for (const auto & atom : model->GetAtomList())
        EXPECT_TRUE(std::isnan(atom->GetStandardQScore()));
}

TEST(CommandScenariosTest, PotentialJointAdvisesLowPassForRecordedDonorShortages)
{
    JointAnalysisResult fit;
    fit.initialization.valid=true;
    fit.metadata.map_normalization=JointMapNormalization{true,true,1};
    fit.metadata.map_path="input.map";
    fit.evidence.push_back({"global-width-calibration",JointCheckStatus::Unavailable,
        JointEvidenceScope::AssembledGlobal,894,1519,"calibration-unavailable:qualified-initial-stage-target-coverage-below-0.95"});
    const auto advice=rhbm_gem::core::detail::BuildLowPassAdvice(fit);
    EXPECT_NE(advice.find("894 / 1519 (58.85% coverage, 95.00% required)"),std::string::npos);
    EXPECT_NE(advice.find("If the input is an EMDB VA Raw Map"),std::string::npos);
    EXPECT_NE(advice.find("map-model alignment"),std::string::npos);
    EXPECT_NE(advice.find("low_pass_filter.py \"<input-map>\" <EMDB-resolution>"),std::string::npos);

    auto & check=fit.evidence.front();
    check.value=0;
    check.threshold=20;
    check.reason="calibration-unavailable:no-qualified-initial-stage-target-widths";
    EXPECT_NE(rhbm_gem::core::detail::BuildLowPassAdvice(fit).find("0 / 20"),std::string::npos);
    check.value=7;
    check.reason="calibration-unavailable:too-few-qualified-initial-stage-target-widths";
    EXPECT_NE(rhbm_gem::core::detail::BuildLowPassAdvice(fit).find("7 / 20"),std::string::npos);
    check.threshold=19;
    EXPECT_TRUE(rhbm_gem::core::detail::BuildLowPassAdvice(fit).empty());
}

TEST(CommandScenariosTest, PotentialJointOmitsLowPassAdviceOutsideDonorQualification)
{
    JointAnalysisResult fit;
    fit.initialization.valid=true;
    fit.metadata.map_path="input.map";
    fit.metadata.map_normalization=JointMapNormalization{true,true,1};
    fit.evidence.push_back({"global-width-calibration",JointCheckStatus::Unavailable,
        JointEvidenceScope::AssembledGlobal,60,100,"calibration-unavailable:qualified-initial-stage-target-coverage-below-0.95"});
    auto without_advice=[&fit] { EXPECT_TRUE(rhbm_gem::core::detail::BuildLowPassAdvice(fit).empty()); };
    fit.metadata.simulation=true;
    without_advice();
    fit.metadata.simulation=false;
    fit.metadata.map_normalization->applied=false;
    without_advice();
    fit.metadata.map_normalization->applied=true;
    fit.metadata.map_path="input_lpf.MRC";
    without_advice();
    fit.metadata.map_path="input.map";
    fit.initialization.valid=false;
    without_advice();
    fit.initialization.valid=true;

    fit.evidence.front().reason="calibration-unavailable:invalid-global-width-interval";
    without_advice();
    fit.evidence={{"endpoint-verification",JointCheckStatus::Failed,JointEvidenceScope::AssembledGlobal}};
    without_advice();
    fit.search_completed=true;
    fit.runtime_convergence=JointCheckStatus::Passed;
    fit.target_runtime_convergence=JointCheckStatus::Passed;
    fit.evidence.clear();
    without_advice();
    fit.evidence.push_back({std::string(JointContributorReconstructionEvidenceName),JointCheckStatus::Unavailable,
        JointEvidenceScope::AssembledGlobal,{},{},std::string(NoQualifiedReconstructionDonors)});
    without_advice();
}

TEST(CommandScenariosTest, PotentialJointChainSelectionNormalizesAndKeepsModelOrder)
{
    command_test::ScopedTempDir temp_dir{ "potential_joint_chain_selection_order" };
    const auto model_path{ command_test::TestDataPath("potential_analysis_multichain.cif") };
    const auto map_path{
        command_test::GenerateMapFile(temp_dir.path() / "maps", model_path)
    };
    const auto database_path{ temp_dir.path() / "analysis.sqlite" };
    PotentialJointRequest request{};
    request.database_path = database_path;
    request.model_file_path = model_path;
    request.map_file_path = map_path;
    request.verbosity = 0;
    request.selected_chain_ids = { " C ", "A", "C" };
    request.saved_key_tag = "first";
    ASSERT_TRUE(RunCommand(request).succeeded);

    request.selected_chain_ids = { "A", "C" };
    request.saved_key_tag = "reordered";
    ASSERT_TRUE(RunCommand(request).succeeded);

    DataRepository repository{ database_path };
    const auto first{ repository.LoadModel("first") };
    const auto reordered{ repository.LoadModel("reordered") };
    ASSERT_NE(first, nullptr);
    ASSERT_NE(reordered, nullptr);
    EXPECT_EQ(first->GetNumberOfAtom(), 8u);
    EXPECT_EQ(SelectedSerialIds(*first), (std::vector<int>{ 1, 2, 5, 6 }));
    EXPECT_EQ(SelectedSerialIds(*reordered), SelectedSerialIds(*first));
}

TEST(CommandScenariosTest, PotentialJointRejectsInvalidChainSelectionsBeforeFitting)
{
    command_test::ScopedTempDir temp_dir{ "potential_joint_invalid_chain_selection" };
    const auto model_path{ command_test::TestDataPath("potential_analysis_multichain.cif") };
    const auto map_path{
        command_test::GenerateMapFile(temp_dir.path() / "maps", model_path)
    };
    PotentialJointRequest request{};
    request.database_path = temp_dir.path() / "analysis.sqlite";
    request.model_file_path = model_path;
    request.map_file_path = map_path;
    request.verbosity = 0;

    request.selected_chain_ids = { "A", "X" };
    auto result{ RunCommand(request) };
    ASSERT_FALSE(result.succeeded);
    ASSERT_TRUE(HasDiagnosticForOption(result.issues, "--select-chain"));
    EXPECT_NE(result.issues.front().message.find("X"), std::string::npos);

    request.selected_chain_ids = { "a" };
    result = RunCommand(request);
    ASSERT_FALSE(result.succeeded);
    EXPECT_TRUE(HasDiagnosticForOption(result.issues, "--select-chain"));

    request.selected_chain_ids = { "D" };
    result = RunCommand(request);
    ASSERT_FALSE(result.succeeded);
    EXPECT_TRUE(HasDiagnosticForOption(result.issues, "--select-chain"));
    EXPECT_NE(result.issues.back().message.find("non-hydrogen"), std::string::npos);

    request.selected_chain_ids = { "A", "" };
    result = RunCommand(request);
    EXPECT_FALSE(result.succeeded);
    EXPECT_TRUE(HasDiagnosticForOption(result.issues, "--select-chain"));
    EXPECT_FALSE(std::filesystem::exists(request.database_path));
}

TEST(CommandScenariosTest, PotentialJointCliRejectsEmptyChainTokens)
{
    command_test::ScopedTempDir temp_dir{ "potential_joint_empty_chain_tokens" };
    const auto model_path{ command_test::TestDataPath("potential_analysis_multichain.cif") };
    const auto map_path{
        command_test::GenerateMapFile(temp_dir.path() / "maps", model_path)
    };
    const auto database_path{ temp_dir.path() / "analysis.sqlite" };
    const std::vector<std::string> invalid_values{ "", ",", "A,,B", "A,B," };
    for (std::size_t index = 0; index < invalid_values.size(); ++index)
    {
        const auto result{ RunCli({
            "RHBM-GEM", "potential_joint",
            "--model", model_path.string(), "--map", map_path.string(),
            "--database", database_path.string(), "--folder", (temp_dir.path() / "out").string(),
            "--save-key", "invalid", "--select-chain", invalid_values[index], "--verbose", "0" }) };
        EXPECT_NE(result, 0) << index;
        EXPECT_FALSE(std::filesystem::exists(database_path)) << invalid_values[index];
    }
}

TEST(CommandScenariosTest, PotentialJointNoLongerAcceptsRemovedOptions)
{
    command_test::ScopedTempDir temp_dir{ "potential_joint_removed_options" };
    const auto model_path{ command_test::TestDataPath("test_model.cif") };
    const auto map_path{
        command_test::GenerateMapFile(temp_dir.path() / "maps", model_path)
    };
    testing::internal::CaptureStdout();
    testing::internal::CaptureStderr();
    const auto help_result{ RunCli({ "RHBM-GEM", "potential_joint", "--help" }) };
    const auto help_output{ testing::internal::GetCapturedStdout()
        + testing::internal::GetCapturedStderr() };
    ASSERT_EQ(help_result, 0);
    EXPECT_NE(help_output.find("--select-chain"), std::string::npos);
    EXPECT_NE(help_output.find("--simulation"), std::string::npos);
    for (const auto * option : {
        "--sim-resolution", "--estimator", "--map-normalization", "--exclude-hydrogen", "--only-backbone", "--asymmetry",
        "--sampling-method", "--second-stage-failed-only-refinement" })
    {
        EXPECT_EQ(help_output.find(option), std::string::npos) << option;
    }

    const std::vector<std::pair<std::string, std::string>> removed_options{
        { "--sim-resolution", "0.5" },
        { "-r", "0.5" },
        { "--estimator", "two-stage" },
        { "--estimator", "joint-components" },
        { "--map-normalization", "false" },
        { "--exclude-hydrogen", "true" },
        { "--only-backbone", "true" },
        { "--asymmetry", "true" },
        { "--sampling-method", "fibonacci" },
        { "--second-stage-failed-only-refinement", "false" },
    };
    for (std::size_t index = 0; index < removed_options.size(); ++index)
    {
        const auto database_path{ temp_dir.path() / ("removed_" + std::to_string(index) + ".sqlite") };
        const auto result{ RunCli({
            "RHBM-GEM", "potential_joint",
            "--model", model_path.string(), "--map", map_path.string(),
            "--database", database_path.string(), "--folder", (temp_dir.path() / "out").string(),
            "--save-key", "removed", removed_options[index].first, removed_options[index].second,
            "--verbose", "0" }) };
        EXPECT_NE(result, 0) << removed_options[index].first;
        EXPECT_FALSE(std::filesystem::exists(database_path)) << removed_options[index].first;
    }
}

TEST(CommandScenariosTest, PotentialDisplayRejectsMalformedReferenceGroups)
{
    PotentialDisplayRequest request{};
    request.painter_choice = PainterType::GAUS;
    request.model_key_tag_list = { "model_key" };
    request.reference_model_groups[""] = { "invalid" };

    const auto result{ RunCommand(request) };

    EXPECT_FALSE(result.succeeded);
    EXPECT_TRUE(HasDiagnosticForOption(result.issues, "--ref-group"));
}

TEST(CommandScenariosTest, PotentialDisplayAllowsWellFormedReferenceGroupsPastPrepare)
{
    PotentialDisplayRequest request{};
    request.painter_choice = PainterType::GAUS;
    request.model_key_tag_list = { "model_key" };
    request.reference_model_groups = {
        { "with_charge", { "ref_a", "ref_b" } },
        { "no_charge", { "ref_c" } },
    };

    const auto result{ RunCommand(request) };

    EXPECT_FALSE(result.succeeded);
    EXPECT_FALSE(HasDiagnosticForOption(result.issues, "--ref-group"));
}

TEST(CommandScenariosTest, JointDatabaseAssignmentsCoverDisplayReferencesAndRejectUnusedKeys)
{
    command_test::ScopedTempDir dir{ "display_joint_parent_keys" };
    const auto path = dir.path() / "joint source=one.sqlite";
    command_test::SeedSavedModel(path, command_test::TestDataPath("test_model.cif"), "model", "MODEL");
    PotentialDisplayRequest request{};
    request.database_path = path;
    request.output_dir = dir.path();
    request.model_key_tag_list = { "model" };
    request.reference_model_groups = { { "group", { "ref", "model" } } };
    request.joint_databases = { { "model", path } };
    const auto rejected = [&] {
        return HasDiagnosticForOption(RunCommand(request).issues, "--joint-database-for");
    };
    EXPECT_TRUE(rejected());
    request.joint_databases["ref"] = path;
    EXPECT_FALSE(rejected());
    request.joint_databases["extra"] = path;
    EXPECT_TRUE(rejected());
    request.joint_databases.erase("extra");
    request.joint_database = path;
    EXPECT_TRUE(rejected());
    request.joint_database.clear();
    request.joint_databases["ref"].clear();
    EXPECT_TRUE(rejected());
}

TEST(CommandScenariosTest, ResultDumpCliRejectsMalformedAndDuplicateJointDatabaseAssignments)
{
    for (const auto * assignment : { "model", "=path", "model=", "model=another.sqlite" })
    {
        testing::internal::CaptureStderr();
        const int result = RunCli({ "RHBM-GEM", "result_dump", "-k", "model",
            "--joint-database-for", "model=source one=1.sqlite", "--joint-database-for", assignment });
        const auto diagnostic = testing::internal::GetCapturedStderr();
        EXPECT_NE(result, 0);
        EXPECT_NE(diagnostic.find("--joint-database-for"), std::string::npos) << diagnostic;
        EXPECT_NE(diagnostic.find(std::string_view(assignment) == "model=another.sqlite" ?
            "Duplicate Joint database" : "Expected KEY=PATH"), std::string::npos) << diagnostic;
    }
}

TEST(CommandScenariosTest, PotentialDisplayGausDoesNotRequireMapAtPrepare)
{
    PotentialDisplayRequest request{};
    request.painter_choice = PainterType::GAUS;
    request.model_key_tag_list = { "model_key" };

    const auto result{ RunCommand(request) };

    EXPECT_FALSE(result.succeeded);
    EXPECT_FALSE(HasDiagnosticForOption(result.issues, "-m,--map"));
    EXPECT_FALSE(HasDiagnosticForOption(result.issues, "request"));
}

TEST(CommandScenariosTest, ResultDumpRequiresMapFileForMapPrinterAtPrepare)
{
    ResultDumpRequest request{};
    request.printer_choice = PrinterType::MAP_VALUE;
    request.model_key_tag_list = { "model" };

    const auto result{ RunCommand(request) };

    EXPECT_FALSE(result.succeeded);
    EXPECT_TRUE(HasDiagnosticForOption(result.issues, "request"));
}

TEST(CommandScenariosTest, MapSimulationGeneratesMapForEachValidBlurringWidth)
{
    command_test::ScopedTempDir temp_dir{ "map_simulation_valid" };

    MapSimulationRequest request{};
    request.output_dir = temp_dir.path();
    request.map_file_name = "sim_map";
    request.model_file_path = command_test::TestDataPath("test_model.cif");
    request.blurring_width_list = { 1.0, -2.0, 3.0 };

    const auto result{ RunCommand(request) };

    ASSERT_TRUE(result.succeeded);
    EXPECT_EQ(command_test::CountFilesWithExtension(temp_dir.path(), ".map"), 2);

    std::filesystem::path generated_map_path;
    for (const auto & entry : std::filesystem::directory_iterator(temp_dir.path()))
    {
        if (entry.is_regular_file() && entry.path().extension() == ".map")
        {
            generated_map_path = entry.path();
            break;
        }
    }
    ASSERT_FALSE(generated_map_path.empty());

    auto loaded_map{ ReadMap(generated_map_path) };
    ASSERT_NE(loaded_map, nullptr);
    ASSERT_NE(loaded_map->GetMapValueArray(), nullptr);
    bool has_non_zero_value{ false };
    for (size_t i = 0; i < loaded_map->GetMapValueArraySize(); i++)
    {
        if (loaded_map->GetMapValue(i) != 0.0)
        {
            has_non_zero_value = true;
            break;
        }
    }
    EXPECT_TRUE(has_non_zero_value);
}

TEST(CommandScenariosTest, MapSimulationCliAcceptsExcludeHydrogen)
{
    command_test::ScopedTempDir temp_dir{ "map_simulation_exclude_hydrogen_cli" };
    const auto model_path{ WriteCarbonHydrogenModelFixture(temp_dir.path() / "models") };
    const auto output_dir{ temp_dir.path() / "maps" };

    std::vector<std::string> args{
        "RHBM-GEM",
        "map_simulation",
        "--folder",
        output_dir.string(),
        "--model",
        model_path.string(),
        "--name",
        "exclude_hydrogen_cli",
        "--cut-off",
        "2.0",
        "--grid-spacing",
        "1.0",
        "--blurring-width",
        "1.0",
        "--exclude-hydrogen",
        "true",
    };
    std::vector<char *> argv;
    argv.reserve(args.size());
    for (auto & arg : args)
    {
        argv.push_back(arg.data());
    }

    const auto result{ RunCommandCLI(static_cast<int>(argv.size()), argv.data()) };

    EXPECT_EQ(result, 0);
    EXPECT_EQ(command_test::CountFilesWithExtension(output_dir, ".map"), 1);
}

TEST(CommandScenariosTest, MapSimulationCliAcceptsOnlyBackbone)
{
    command_test::ScopedTempDir temp_dir{ "map_simulation_only_backbone_cli" };
    const auto model_path{ WriteBackboneSideChainModelFixture(temp_dir.path() / "models") };
    const auto output_dir{ temp_dir.path() / "maps" };

    std::vector<std::string> args{
        "RHBM-GEM",
        "map_simulation",
        "--folder",
        output_dir.string(),
        "--model",
        model_path.string(),
        "--name",
        "only_backbone_cli",
        "--cut-off",
        "2.0",
        "--grid-spacing",
        "1.0",
        "--blurring-width",
        "1.0",
        "--only-backbone",
        "true",
    };
    std::vector<char *> argv;
    argv.reserve(args.size());
    for (auto & arg : args)
    {
        argv.push_back(arg.data());
    }

    const auto result{ RunCommandCLI(static_cast<int>(argv.size()), argv.data()) };

    EXPECT_EQ(result, 0);
    EXPECT_EQ(command_test::CountFilesWithExtension(output_dir, ".map"), 1);
}

TEST(CommandScenariosTest, MapSimulationExcludeHydrogenFiltersSimulationBounds)
{
    command_test::ScopedTempDir temp_dir{ "map_simulation_exclude_hydrogen_behavior" };
    const auto model_path{ WriteCarbonHydrogenModelFixture(temp_dir.path() / "models") };

    MapSimulationRequest include_request{};
    include_request.output_dir = temp_dir.path() / "include";
    include_request.map_file_name = "include_hydrogen";
    include_request.model_file_path = model_path;
    include_request.cutoff_distance = 2.0;
    include_request.grid_spacing = 1.0;
    include_request.blurring_width_list = { 1.0 };
    include_request.exclude_hydrogen = false;
    ASSERT_TRUE(RunCommand(include_request).succeeded);

    MapSimulationRequest exclude_request{ include_request };
    exclude_request.output_dir = temp_dir.path() / "exclude";
    exclude_request.map_file_name = "exclude_hydrogen";
    exclude_request.exclude_hydrogen = true;
    ASSERT_TRUE(RunCommand(exclude_request).succeeded);

    const auto include_map_path{ FindGeneratedMapPath(include_request.output_dir) };
    const auto exclude_map_path{ FindGeneratedMapPath(exclude_request.output_dir) };
    ASSERT_FALSE(include_map_path.empty());
    ASSERT_FALSE(exclude_map_path.empty());

    auto include_map{ ReadMap(include_map_path) };
    auto exclude_map{ ReadMap(exclude_map_path) };
    ASSERT_NE(include_map, nullptr);
    ASSERT_NE(exclude_map, nullptr);

    EXPECT_EQ(include_map->GetGridSize(), (std::array<int, 3>{ 5, 4, 4 }));
    EXPECT_EQ(exclude_map->GetGridSize(), (std::array<int, 3>{ 4, 4, 4 }));
    EXPECT_EQ(include_map->GetOrigin(), (std::array<double, 3>{ -2.0, -2.0, -2.0 }));
    EXPECT_EQ(exclude_map->GetOrigin(), (std::array<double, 3>{ -2.0, -2.0, -2.0 }));
}

TEST(CommandScenariosTest, MapSimulationOnlyBackboneFiltersSimulationBounds)
{
    command_test::ScopedTempDir temp_dir{ "map_simulation_only_backbone_behavior" };
    const auto model_path{ WriteBackboneSideChainModelFixture(temp_dir.path() / "models") };

    MapSimulationRequest all_atom_request{};
    all_atom_request.output_dir = temp_dir.path() / "all";
    all_atom_request.map_file_name = "all_atoms";
    all_atom_request.model_file_path = model_path;
    all_atom_request.cutoff_distance = 2.0;
    all_atom_request.grid_spacing = 1.0;
    all_atom_request.blurring_width_list = { 1.0 };
    all_atom_request.only_backbone = false;
    ASSERT_TRUE(RunCommand(all_atom_request).succeeded);

    MapSimulationRequest backbone_request{ all_atom_request };
    backbone_request.output_dir = temp_dir.path() / "backbone";
    backbone_request.map_file_name = "only_backbone";
    backbone_request.only_backbone = true;
    ASSERT_TRUE(RunCommand(backbone_request).succeeded);

    const auto all_atom_map_path{ FindGeneratedMapPath(all_atom_request.output_dir) };
    const auto backbone_map_path{ FindGeneratedMapPath(backbone_request.output_dir) };
    ASSERT_FALSE(all_atom_map_path.empty());
    ASSERT_FALSE(backbone_map_path.empty());

    auto all_atom_map{ ReadMap(all_atom_map_path) };
    auto backbone_map{ ReadMap(backbone_map_path) };
    ASSERT_NE(all_atom_map, nullptr);
    ASSERT_NE(backbone_map, nullptr);

    EXPECT_EQ(all_atom_map->GetGridSize(), (std::array<int, 3>{ 7, 4, 4 }));
    EXPECT_EQ(backbone_map->GetGridSize(), (std::array<int, 3>{ 4, 4, 4 }));
    EXPECT_EQ(all_atom_map->GetOrigin(), (std::array<double, 3>{ -2.0, -2.0, -2.0 }));
    EXPECT_EQ(backbone_map->GetOrigin(), (std::array<double, 3>{ -2.0, -2.0, -2.0 }));
}

TEST(CommandScenariosTest, MapSimulationEmptyModelUsesZeroOrigin)
{
    command_test::ScopedTempDir temp_dir{ "map_simulation_empty_model" };

    MapSimulationRequest request{};
    request.output_dir = temp_dir.path();
    request.map_file_name = "sim_map";
    request.model_file_path = command_test::TestDataPath("test_model_no_atoms.cif");
    request.blurring_width_list = { 1.0 };

    ASSERT_TRUE(RunCommand(request).succeeded);
    ASSERT_EQ(command_test::CountFilesWithExtension(temp_dir.path(), ".map"), 1);

    std::filesystem::path map_path;
    for (const auto & entry : std::filesystem::directory_iterator(temp_dir.path()))
    {
        if (entry.is_regular_file() && entry.path().extension() == ".map")
        {
            map_path = entry.path();
            break;
        }
    }
    ASSERT_FALSE(map_path.empty());

    auto loaded_map{ ReadMap(map_path) };
    ASSERT_NE(loaded_map, nullptr);
    EXPECT_EQ(loaded_map->GetGridSize(), (std::array<int, 3>{ 1, 1, 1 }));
    EXPECT_EQ(loaded_map->GetOrigin(), (std::array<double, 3>{ 0.0, 0.0, 0.0 }));
    EXPECT_NE(loaded_map->GetMapValueArray(), nullptr);
}

TEST(CommandScenariosTest, ResultDumpUsesCurrentRequestPaths)
{
    command_test::ScopedTempDir temp_dir{ "result_dump_context_paths" };
    const auto model_path{ command_test::TestDataPath("test_model.cif") };
    const auto database_path_a{ temp_dir.path() / "db_a" / "database.sqlite" };
    const auto database_path_b{ temp_dir.path() / "db_b" / "database.sqlite" };
    const auto output_dir_a{ temp_dir.path() / "output_a" };
    const auto output_dir_b{ temp_dir.path() / "output_b" };

    std::filesystem::create_directories(database_path_a.parent_path());
    std::filesystem::create_directories(database_path_b.parent_path());
    command_test::SeedSavedModel(database_path_a, model_path, "shared_key", "MODEL_FROM_A");
    command_test::SeedSavedModel(database_path_b, model_path, "shared_key", "MODEL_FROM_B");

    ResultDumpRequest request{};
    request.printer_choice = PrinterType::ATOM_POSITION;
    request.model_key_tag_list = { "shared_key" };

    request.database_path = database_path_a;
    request.output_dir = output_dir_a;
    ASSERT_TRUE(RunCommand(request).succeeded);
    EXPECT_TRUE(std::filesystem::exists(output_dir_a / "atom_position_list_MODEL_FROM_A.csv"));
    EXPECT_FALSE(std::filesystem::exists(output_dir_a / "atom_position_list_MODEL_FROM_B.csv"));

    request.database_path = database_path_b;
    request.output_dir = output_dir_b;
    ASSERT_TRUE(RunCommand(request).succeeded);
    EXPECT_TRUE(std::filesystem::exists(output_dir_b / "atom_position_list_MODEL_FROM_B.csv"));
    EXPECT_FALSE(std::filesystem::exists(output_dir_b / "atom_position_list_MODEL_FROM_A.csv"));
    EXPECT_EQ(command_test::CountFilesWithExtension(output_dir_b, ".csv"), 1);
}

TEST(CommandScenariosTest, ResultDumpDatabaseLoadFailureReturnsFailedResult)
{
    command_test::ScopedTempDir temp_dir{ "result_dump_missing_model" };
    const auto model_path{ command_test::TestDataPath("test_model.cif") };
    const auto database_path{ temp_dir.path() / "db" / "database.sqlite" };

    std::filesystem::create_directories(database_path.parent_path());
    command_test::SeedSavedModel(database_path, model_path, "present_key", "MODEL_PRESENT");

    ResultDumpRequest request{};
    request.database_path = database_path;
    request.model_key_tag_list = { "missing_key" };
    request.printer_choice = PrinterType::ATOM_POSITION;

    EXPECT_FALSE(RunCommand(request).succeeded);
}

TEST(CommandScenariosTest, MapSimulationFileLoadFailureReturnsFailedResult)
{
    command_test::ScopedTempDir temp_dir{ "map_simulation_wrong_input_type" };
    const auto model_path{ command_test::TestDataPath("test_model.cif") };
    const auto map_dir{ temp_dir.path() / "map" };
    const auto wrong_input_path{ command_test::GenerateMapFile(map_dir, model_path, "fixture_map") };

    MapSimulationRequest request{};
    request.output_dir = temp_dir.path() / "out";
    request.model_file_path = wrong_input_path;
    request.map_file_name = "sim_map";
    request.blurring_width_list = { 1.0 };

    EXPECT_FALSE(RunCommand(request).succeeded);
}

#ifdef RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE

TEST(CommandScenariosTest, MapVisualizationInvalidAtomIdFailsWithoutWritingOutput)
{
    command_test::ScopedTempDir temp_dir{ "map_visualization_invalid" };
    const auto model_path{
        command_test::TestDataPath("test_model_auth_seq_alnum_struct_conn.cif")
    };
    const auto map_dir{ temp_dir.path() / "map" };
    const auto output_dir{ temp_dir.path() / "out" };
    const auto map_path{ command_test::GenerateMapFile(map_dir, model_path, "fixture_map") };

    MapVisualizationRequest request{};
    request.output_dir = output_dir;
    request.model_file_path = model_path;
    request.map_file_path = map_path;
    request.atom_serial_id = 999;

    EXPECT_FALSE(RunCommand(request).succeeded);
    EXPECT_EQ(command_test::CountFilesWithExtension(output_dir, ".pdf"), 0);
}

#ifdef HAVE_ROOT
TEST(CommandScenariosTest, MapVisualizationWritesPdfToConfiguredFolder)
{
    command_test::ScopedTempDir temp_dir{ "map_visualization_valid" };
    const auto model_path{
        command_test::TestDataPath("test_model_auth_seq_alnum_struct_conn.cif")
    };
    const auto map_dir{ temp_dir.path() / "map" };
    const auto output_dir{ temp_dir.path() / "out" };
    const auto map_path{ command_test::GenerateMapFile(map_dir, model_path, "fixture_map") };

    MapVisualizationRequest request{};
    request.output_dir = output_dir;
    request.model_file_path = model_path;
    request.map_file_path = map_path;
    request.atom_serial_id = 1;

    ASSERT_TRUE(RunCommand(request).succeeded);
    EXPECT_EQ(command_test::CountFilesWithExtension(output_dir, ".pdf"), 1);
}
#endif

TEST(CommandScenariosTest, PositionEstimationDoesNotRequireDatabaseConfiguration)
{
    command_test::ScopedTempDir temp_dir{ "position_estimation" };
    const auto model_path{ command_test::TestDataPath("test_model.cif") };
    const auto map_dir{ temp_dir.path() / "map" };
    const auto output_dir{ temp_dir.path() / "out" };
    const auto map_path{ command_test::GenerateMapFile(map_dir, model_path, "fixture_map") };

    PositionEstimationRequest request{};
    request.output_dir = output_dir;
    request.map_file_path = map_path;

    ASSERT_TRUE(RunCommand(request).succeeded);
    EXPECT_EQ(command_test::CountFilesWithExtension(output_dir, ".cmm"), 1);
}

#endif

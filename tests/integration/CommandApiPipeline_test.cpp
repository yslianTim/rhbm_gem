#include "utils/domain/FileFingerprint.hpp"
#include <gtest/gtest.h>
#include <boost/json.hpp>

#include <algorithm>
#include <cmath>
#include <bit>
#include <cstdint>
#include <rhbm_gem/core/QScoreHelper.hpp>
#include <filesystem>
#include <fstream>
#include <string>
#include <stdexcept>
#include <vector>

#include "support/CommandTestHelpers.hpp"
#include "support/JointPostprocessingTestHelpers.hpp"
#include <rhbm_gem/core/CommandSystem.hpp>
#include "core/estimator/joint_component/JointComponentEstimator.hpp"
#include "core/estimator/PotentialFittingWorkflow.hpp"
#include "core/estimator/InitialStage.hpp"
#include "core/features/RobustShellContrast.hpp"
#include <rhbm_gem/data/io/ModelMapFileIO.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>
#include "data/detail/ModelAnalysisData.hpp"
#include "data/io/detail/JointResultJson.hpp"
#include "data/io/QScoreStorage.hpp"
#include "core/command/detail/PotentialAnalysis.hpp"
#include "core/painter/detail/PotentialPlotBuilder.hpp"
#include "data/io/sqlite/ModelObjectStorage.hpp"
#include "data/io/sqlite/SQLiteWrapper.hpp"
#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisEditor.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

namespace rg = rhbm_gem;
namespace rgc = rhbm_gem::core;

namespace {

std::filesystem::path FindGeneratedMap(const std::filesystem::path & directory)
{
    for (const auto & entry : std::filesystem::directory_iterator(directory))
    {
        if (entry.is_regular_file() && entry.path().extension() == ".map")
        {
            return entry.path();
        }
    }
    return {};
}

std::size_t CountRegularFiles(const std::filesystem::path & directory)
{
    if (!std::filesystem::exists(directory)) return 0;

    std::size_t count{ 0 };
    for (const auto & entry : std::filesystem::directory_iterator(directory))
    {
        if (entry.is_regular_file())
        {
            ++count;
        }
    }
    return count;
}

// Calls the instrumented command entry point in-process. The CLI smoke test runs the production executable.
int RunCli(std::vector<std::string> arguments)
{
    std::vector<char *> argv;
    argv.reserve(arguments.size());
    for (auto & argument : arguments) argv.push_back(argument.data());
    return rgc::RunCommandCLI(static_cast<int>(argv.size()), argv.data());
}

void InjectJointSearchFailure(rg::JointAnalysisResult & fit)
{
    fit.search_completed=false;
    for (auto & component:fit.components)
    {
        component.search_completed=false;
        component.stop_reason="block-recovery-exhausted";
    }
}

void InjectJointNoDonors(rg::JointAnalysisResult & fit)
{
    if (!fit.target_evidence) throw std::runtime_error("Test fixture lacks target evidence.");
    for (auto & point:fit.target_evidence->point_atoms) point.local_conditioning="Warning";
    for (auto & component:fit.components)
        if (component.target_evidence)
            for (auto & point:component.target_evidence->point_atoms)
                point.local_conditioning="Warning";
}

void ExpectJointNumericalResultPreserved(
    const rg::JointAnalysisResult & before,
    const rg::JointAnalysisResult & after)
{
    auto comparable_before=before;
    comparable_before.metadata=after.metadata;
    comparable_before.joint_run_id=after.joint_run_id;
    comparable_before.costs=after.costs;
    comparable_before.contributor_reconstruction=after.contributor_reconstruction;
    ASSERT_EQ(comparable_before.components.size(),after.components.size());
    for(std::size_t i=0;i<after.components.size();++i)
        comparable_before.components[i].local_conditioning_seconds=after.components[i].local_conditioning_seconds;
    EXPECT_EQ(rg::joint_result_io::Encode(comparable_before),rg::joint_result_io::Encode(after));
}

struct ScopedJointPostprocessingSnapshotHook
{
    explicit ScopedJointPostprocessingSnapshotHook(rgc::detail::JointPostprocessingSnapshotHook hook)
    {
        rgc::detail::JointPostprocessingSnapshotHookForTesting()=hook;
    }
    ~ScopedJointPostprocessingSnapshotHook()
    {
        rgc::detail::JointPostprocessingSnapshotHookForTesting()=nullptr;
    }
};

void ExpectSelectedAtomsHaveFiniteNonNegativeAlphaR(const rg::ModelObject & model)
{
    const auto & atom_list{ model.GetSelectedAtoms() };
    ASSERT_GT(atom_list.size(), 0u);
    for (const auto * atom : atom_list)
    {
        const auto alpha_r{
            rg::AtomLocalPotentialView::For(*atom).GetInitialStageAlphaR()
        };
        EXPECT_TRUE(std::isfinite(alpha_r));
        EXPECT_GE(alpha_r, 0.0);
    }
}

} // namespace

TEST(CommandApiPipelineTest, FittingIgnoresPerAtomSimulationTruth)
{
    command_test::ScopedTempDir directory{"production_truth_isolation"};
    rgc::MapSimulationRequest simulation;
    simulation.model_file_path = command_test::TestDataPath("test_model.cif");
    simulation.output_dir = directory.path();
    simulation.potential_model_choice = rgc::PotentialModel::SINGLE_GAUS;
    simulation.blurring_width_list = {0.5};
    simulation.grid_spacing = 0.2;
    simulation.verbosity = 0;
    ASSERT_TRUE(rgc::RunCommand(simulation).succeeded);
    const auto map{FindGeneratedMap(directory.path())};
    const auto manifest{std::filesystem::path(map.string()+".simulation.json")};
    std::vector<double> reference;
    std::optional<rg::JointAnalysisResult> reference_joint;
    for (int variant = 0; variant < 2; ++variant)
    {
        if (variant == 1)
        {
            std::ifstream input(manifest);
            auto record = boost::json::parse(input);
            input.close();
            for (auto & atom : record.at("atoms").as_array())
            {
                atom.at("charge_used") = 99999;
                atom.at("effective_gaussian_width") = 123.456;
            }
            std::ofstream(manifest) << record;
        }
        rgc::PotentialJointRequest request;
        request.database_path = directory.path() / (std::to_string(variant)+".sqlite");
        request.model_file_path = simulation.model_file_path;
        request.map_file_path = map;
        request.simulation_flag = true;
        request.saved_key_tag = "isolation";
        request.verbosity = 3;
        testing::internal::CaptureStdout();
        const auto result{rgc::RunCommand(request)};
        static_cast<void>(testing::internal::GetCapturedStdout());
        ASSERT_TRUE(result.succeeded);
        rg::DataRepository repository{request.database_path};
        auto model{repository.LoadModel("isolation")};
        ASSERT_NE(model, nullptr);
        EXPECT_DOUBLE_EQ(model->GetResolution(), simulation.blurring_width_list.front());
        ASSERT_EQ(result.outcome, rgc::CommandOutcome::JointNotConverged);
        const auto & joint = model->GetAnalysisView().GetJointResult();
        ASSERT_TRUE(joint);
        if (!reference_joint) reference_joint = *joint;
        else ExpectJointNumericalResultPreserved(*reference_joint, *joint);
        std::vector<double> values;
        for (const auto & atom : model->GetAtomList())
        {
            const auto view{rg::AtomLocalPotentialView::For(*atom)};
            const auto fit{view.GetInitialStageGaussianResult()};
            for (const auto & gaussian : {fit.ols.GetModel(), fit.mdpde.GetModel()})
            {
                values.push_back(gaussian.GetAmplitude()); values.push_back(gaussian.GetWidth());
                values.push_back(gaussian.GetOffset());
            }
            values.push_back(view.GetInitialStageAlphaR());
            for (const auto & sample : view.GetSamplingEntriesView())
            { values.push_back(sample.point.distance); values.push_back(sample.response); }
        }
        if (variant == 0) reference = values;
        else EXPECT_EQ(values, reference);
    }
}

TEST(CommandApiPipelineTest, ExecutesSimulationAnalysisAndDumpPipeline)
{
    command_test::ScopedTempDir temp_dir{ "command_executor_pipeline" };
    const auto maps_dir{ temp_dir.path() / "maps" };
    const auto analysis_output_dir{ temp_dir.path() / "analysis_output" };
    const auto dump_output_dir{ temp_dir.path() / "dump_output" };
    const auto database_path{ temp_dir.path() / "pipeline.sqlite" };

    std::filesystem::create_directories(maps_dir);
    std::filesystem::create_directories(analysis_output_dir);
    std::filesystem::create_directories(dump_output_dir);

    rgc::MapSimulationRequest simulation_request;
    simulation_request.output_dir = maps_dir;
    simulation_request.model_file_path = command_test::TestDataPath("test_model.cif");
    simulation_request.map_file_name = "sim_map";
    simulation_request.blurring_width_list = { 1.50 };

    const auto simulation_result{
        rgc::RunCommand(simulation_request)
    };
    ASSERT_TRUE(simulation_result.succeeded);

    const auto generated_map_file{ FindGeneratedMap(maps_dir) };
    ASSERT_FALSE(generated_map_file.empty());
    ASSERT_TRUE(std::filesystem::exists(generated_map_file));

    rgc::PotentialJointRequest analysis_request;
    analysis_request.database_path = database_path;
    analysis_request.output_dir = analysis_output_dir;
    analysis_request.model_file_path = command_test::TestDataPath("test_model.cif");
    analysis_request.map_file_path = generated_map_file;
    analysis_request.saved_key_tag = "pipeline/model test";

    const auto analysis_result{
        rgc::RunCommand(analysis_request)
    };
    ASSERT_TRUE(analysis_result.succeeded);
    EXPECT_FALSE(std::filesystem::exists(
        analysis_output_dir / "local_fitting_result_pipeline_model_test.csv"));

    rg::DataRepository repository{ database_path };
    auto model{ repository.LoadModel("pipeline/model test") };
    ASSERT_NE(model, nullptr);
    ExpectSelectedAtomsHaveFiniteNonNegativeAlphaR(*model);
    ASSERT_EQ(model->GetAtomList().size(), 1u);
    EXPECT_TRUE(std::isnan(model->GetAtomList().front()->GetStandardQScore()));
    EXPECT_TRUE(std::isnan(model->GetStandardAverageQScore()));

    rgc::ResultDumpRequest dump_request;
    dump_request.database_path = database_path;
    dump_request.output_dir = dump_output_dir;
    dump_request.printer_choice = rgc::PrinterType::GAUS_ESTIMATES;
    dump_request.model_key_tag_list = { "pipeline/model test" };

    ASSERT_TRUE(model->GetAnalysisView().GetJointResult());
    EXPECT_EQ(analysis_result.outcome, rgc::CommandOutcome::JointNotConverged);
    EXPECT_FALSE(rgc::RunCommand(dump_request).succeeded);
    EXPECT_EQ(CountRegularFiles(dump_output_dir), 0u);
    dump_request.printer_choice = rgc::PrinterType::JOINT_ESTIMATES;
    ASSERT_TRUE(rgc::RunCommand(dump_request).succeeded);
    EXPECT_GT(CountRegularFiles(dump_output_dir), 0u);
    dump_request.printer_choice = rgc::PrinterType::ATOM_OUTLIER;
    EXPECT_FALSE(rgc::RunCommand(dump_request).succeeded);
}

TEST(CommandApiPipelineTest, DirectPotentialFittingExcludesHydrogenAndKeepsSelectedSubset)
{
    command_test::ScopedTempDir directory{ "direct_hydrogen_free_fitting" };
    const auto model_path{ command_test::TestDataPath("potential_analysis_multichain.cif") };
    const auto map_path{ command_test::GenerateMapFile(directory.path() / "maps", model_path) };
    auto map{ rg::ReadMap(map_path) };
    auto model{ rg::ReadModel(model_path) };
    ASSERT_NE(map, nullptr);
    ASSERT_NE(model, nullptr);
    ASSERT_TRUE(map->MapValueArrayNormalization());
    model->SelectAtoms([](const rg::AtomObject & atom)
    {
        return atom.GetSerialID() == 1 || atom.GetSerialID() == 7;
    });

    rgc::FitOptions options;
    options.thread_size = 1;
    options.quiet_mode = true;
    rgc::RunPotentialFittingWorkflow(*map, *model, options);

    ASSERT_EQ(model->GetSelectedAtomCount(), 1u);
    EXPECT_EQ(model->GetSelectedAtoms().front()->GetSerialID(), 1);
    EXPECT_EQ(model->GetSelectedAtoms().front()->GetElement(), Element::CARBON);
    EXPECT_FALSE(rg::AtomLocalPotentialView::For(*model->FindAtomPtr(7)).IsAvailable());
    const auto & joint = model->GetAnalysisView().GetJointResult();
    ASSERT_TRUE(joint);
    ASSERT_TRUE(joint->selection_domain);
    ASSERT_EQ(joint->selection_domain->output_indices.size(), 1u);
    EXPECT_EQ(joint->atom_ids.at(joint->selection_domain->output_indices.front()), "1");
    EXPECT_TRUE(joint->initialization.valid);
    EXPECT_FALSE(rg::IsQualifiedJointAnalysisResult(*joint));

    auto hydrogen_only_model{ rg::ReadModel(model_path) };
    ASSERT_NE(hydrogen_only_model, nullptr);
    hydrogen_only_model->SelectAtoms([](const rg::AtomObject & atom)
    {
        return atom.GetSerialID() == 7;
    });
    EXPECT_THROW(rgc::RunPotentialFittingWorkflow(*map, *hydrogen_only_model, options),
        std::invalid_argument);
    EXPECT_EQ(hydrogen_only_model->GetSelectedAtomCount(), 0u);
}

TEST(CommandApiPipelineTest, JointPersistsSmallSelectionCalibrationFailureAndExportsWithoutSourceInputs)
{
    command_test::ScopedTempDir directory{"joint_command_pipeline"};
    rgc::MapSimulationRequest simulation;
    simulation.model_file_path=directory.path()/"input.cif";
    std::filesystem::copy_file(
        command_test::TestDataPath("potential_analysis_multichain.cif"), simulation.model_file_path);
    simulation.output_dir=directory.path(); simulation.grid_spacing=.3;
    simulation.potential_model_choice=rgc::PotentialModel::SINGLE_GAUS;
    simulation.blurring_width_list={.5}; simulation.verbosity=0;
    ASSERT_TRUE(rgc::RunCommand(simulation).succeeded);
    const auto map_path=FindGeneratedMap(directory.path()); ASSERT_FALSE(map_path.empty());
    rgc::PotentialJointRequest request;
    request.model_file_path=simulation.model_file_path; request.map_file_path=map_path;
    request.selected_chain_ids={"A"};
    request.database_path=directory.path()/"joint.sqlite"; request.saved_key_tag="joint/model";
    request.verbosity=0;
    const auto api_result=rgc::RunCommand(request);
    ASSERT_TRUE(api_result.succeeded);
    rg::DataRepository repository{request.database_path};
    auto loaded=repository.LoadModel(request.saved_key_tag);
    ASSERT_NE(loaded, nullptr);
    ASSERT_EQ(loaded->GetNumberOfAtom(), 8u);
    EXPECT_EQ(loaded->GetSelectedAtomCount(), 2u);
    ASSERT_TRUE(loaded->GetAnalysisView().GetJointResult());
    const auto & saved=*loaded->GetAnalysisView().GetJointResult();
    const auto expected_outcome = !saved.initialization.valid ? rgc::CommandOutcome::JointInitializationFailed :
        !rg::IsQualifiedJointAnalysisResult(saved) ? rgc::CommandOutcome::JointNotConverged :
        rgc::CommandOutcome::JointQualified;
    EXPECT_EQ(api_result.outcome,expected_outcome);
    ASSERT_TRUE(saved.metadata.map_normalization); ASSERT_TRUE(saved.metadata.software);
    ASSERT_TRUE(saved.selection_domain);
    EXPECT_EQ(saved.selection_domain->output_indices,(std::vector<std::size_t>{0,1}));
    EXPECT_EQ(saved.atom_ids.front(), "1");
    EXPECT_EQ(saved.atom_ids[1], "2");
    const auto has_contributor = [&saved](const std::string & id)
    {
        return std::find(saved.atom_ids.begin(), saved.atom_ids.end(), id) != saved.atom_ids.end();
    };
    for (const auto * halo_id : {"3", "4", "5", "6"}) EXPECT_TRUE(has_contributor(halo_id));
    EXPECT_FALSE(has_contributor("7"));
    EXPECT_FALSE(has_contributor("8"));
    EXPECT_TRUE(saved.metadata.map_normalization->requested);
    EXPECT_TRUE(saved.metadata.map_normalization->applied);
    EXPECT_EQ(saved.metadata.model_sha256,rg::FileSha256(request.model_file_path));
    EXPECT_EQ(saved.metadata.map_sha256,rg::FileSha256(map_path));
    const double sd=rg::ReadMap(map_path)->GetMapValueSD();
    EXPECT_DOUBLE_EQ(saved.metadata.map_normalization->divisor, sd);
    auto map=rg::ReadMap(map_path); auto model=rg::ReadModel(request.model_file_path);
    ASSERT_NE(map, nullptr); ASSERT_NE(model, nullptr);
    ASSERT_TRUE(map->MapValueArrayNormalization());
    EXPECT_FALSE(rg::IsQualifiedJointAnalysisResult(saved));
    const auto calibration=std::find_if(saved.evidence.begin(),saved.evidence.end(),[](const auto & item) {
        return item.name=="global-width-calibration";
    });
    ASSERT_NE(calibration,saved.evidence.end());
    EXPECT_EQ(calibration->status,rg::JointCheckStatus::Unavailable);
    EXPECT_TRUE(saved.components.empty());
    model->SelectAtoms([](const rg::AtomObject & atom)
    {
        return atom.GetElement() != Element::HYDROGEN && atom.GetChainID() == "A";
    });
    const auto target_problem=rgc::BuildJointProblem(*map,*model);
    EXPECT_EQ(saved.row_ids,target_problem.OriginalInput().row_ids);
    EXPECT_EQ(target_problem.Input().selection_domain->output_indices,
        (std::vector<std::size_t>{0,1}));

    {
        auto zero_map=rg::ReadMap(map_path);
        zero_map->SetMapValueArray(std::make_unique<double[]>(zero_map->GetMapValueArraySize()));
        const auto zero_path=directory.path()/"zero.mrc"; rg::WriteMap(zero_path,*zero_map);
        auto zero_request=request; zero_request.map_file_path=zero_path;
        zero_request.saved_key_tag="zero";
        const auto zero_result=rgc::RunCommand(zero_request);
        ASSERT_TRUE(zero_result.succeeded);
        EXPECT_EQ(zero_result.outcome,rgc::CommandOutcome::JointInitializationFailed);
        const auto zero_model=repository.LoadModel("zero");
        ASSERT_TRUE(zero_model->GetAnalysisView().GetJointResult());
        EXPECT_FALSE(zero_model->GetAnalysisView().GetJointResult()->initialization.valid);
    }
    {
        auto sparse_map=rg::ReadMap(map_path);
        auto values=std::make_unique<double[]>(sparse_map->GetMapValueArraySize());
        values[sparse_map->GetMapValueArraySize()-1]=1.0;
        sparse_map->SetMapValueArray(std::move(values));
        const auto sparse_path=directory.path()/"sparse.mrc"; rg::WriteMap(sparse_path,*sparse_map);
        auto sparse_request=request; sparse_request.map_file_path=sparse_path;
        sparse_request.saved_key_tag="sparse";
        const auto sparse_result=rgc::RunCommand(sparse_request);
        ASSERT_TRUE(sparse_result.succeeded);
        EXPECT_EQ(sparse_result.outcome,rgc::CommandOutcome::JointInitializationFailed);
        const auto sparse_model=repository.LoadModel("sparse");
        ASSERT_TRUE(sparse_model->GetAnalysisView().GetJointResult());
        EXPECT_FALSE(sparse_model->GetAnalysisView().GetJointResult()->initialization.valid);
        const auto sparse_cli_database=directory.path()/"sparse-cli.sqlite";
        const int sparse_cli_status=RunCli({"RHBM-GEM","potential_joint",
            "--model",request.model_file_path.string(),"--map",sparse_path.string(),
            "--database",sparse_cli_database.string(),"--save-key","sparse-cli","--select-chain","A",
            "--verbose","0"});
        EXPECT_EQ(sparse_cli_status,2);
    }
    {
        auto simulated=request; simulated.simulation_flag=true;
        simulated.saved_key_tag="simulation";
        ASSERT_TRUE(rgc::RunCommand(simulated).succeeded);
        const auto simulation_model=repository.LoadModel("simulation");
        const auto & metadata=simulation_model->GetAnalysisView().GetJointResult()->metadata;
        ASSERT_TRUE(metadata.map_normalization);
        EXPECT_FALSE(metadata.map_normalization->requested);
        EXPECT_FALSE(metadata.map_normalization->applied);
        EXPECT_DOUBLE_EQ(metadata.map_normalization->divisor,1);
    }
    const auto cli_database=directory.path()/"cli.sqlite";
    const auto cli_output=directory.path()/"cli-output";
    const int cli_status=RunCli({"RHBM-GEM","potential_joint",
        "--model",request.model_file_path.string(),"--map",map_path.string(),
        "--database",cli_database.string(),"--save-key","cli-joint","--select-chain","A",
        "--folder",cli_output.string(),"--verbose","0"});
    rg::DataRepository cli_repository{cli_database};
    const auto cli_model=cli_repository.LoadModel("cli-joint");
    ASSERT_NE(cli_model,nullptr);
    ASSERT_TRUE(cli_model->GetAnalysisView().GetJointResult());
    const auto & cli_fit=*cli_model->GetAnalysisView().GetJointResult();
    const int expected_cli_status=!cli_fit.initialization.valid ? 2 :
        !rg::IsQualifiedJointAnalysisResult(cli_fit) ? 3 : 0;
    EXPECT_EQ(cli_status,expected_cli_status);
    std::filesystem::remove(map_path);
    std::filesystem::remove(request.model_file_path);
    rgc::ResultDumpRequest dump; dump.database_path=request.database_path;
    dump.model_key_tag_list={request.saved_key_tag}; dump.output_dir=directory.path()/"export";
    dump.printer_choice=rgc::PrinterType::JOINT_ESTIMATES; dump.verbosity=0;
    ASSERT_TRUE(rgc::RunCommand(dump).succeeded);
    EXPECT_TRUE(std::filesystem::exists(dump.output_dir/"joint_result_joint_model.json"));
    EXPECT_TRUE(std::filesystem::exists(dump.output_dir/"joint_atoms_joint_model.csv"));
    dump.printer_choice=rgc::PrinterType::GAUS_ESTIMATES; EXPECT_FALSE(rgc::RunCommand(dump).succeeded);
    dump.printer_choice=rgc::PrinterType::ATOM_OUTLIER; EXPECT_FALSE(rgc::RunCommand(dump).succeeded);
    dump.printer_choice=rgc::PrinterType::ATOM_POSITION; EXPECT_TRUE(rgc::RunCommand(dump).succeeded);
    rgc::PotentialDisplayRequest display; display.database_path=request.database_path;
    display.model_key_tag_list={request.saved_key_tag}; display.verbosity=0;
    display.painter_choice=rgc::PainterType::ATOM;
    display.output_dir=directory.path()/"display";
    EXPECT_FALSE(rgc::RunCommand(display).succeeded);
    display.painter_choice=rgc::PainterType::SIGNAL;
    EXPECT_FALSE(rgc::RunCommand(display).succeeded);
#ifdef HAVE_ROOT
    EXPECT_EQ(command_test::CountFilesWithExtension(display.output_dir,".pdf"),0u);
    for (const auto painter : {rgc::PainterType::GAUS,rgc::PainterType::COMPARISON,rgc::PainterType::DEMO})
    {
        display.painter_choice=painter;
        display.verbosity=0;
        display.reference_model_groups={{"with_charge",{request.saved_key_tag}},{"no_charge",{request.saved_key_tag}}};
        EXPECT_FALSE(rgc::RunCommand(display).succeeded) << static_cast<int>(painter);
    }
#endif
    repository.SaveJoint(*loaded,"joint_model");
    display.painter_choice=rgc::PainterType::COLLECTIVE;
    display.model_key_tag_list={request.saved_key_tag,"joint_model"};
    display.reference_model_groups={{"arbitrary",display.model_key_tag_list}};
    EXPECT_FALSE(rgc::RunCommand(display).succeeded);
    dump.printer_choice=rgc::PrinterType::JOINT_ESTIMATES;
    dump.model_key_tag_list={request.saved_key_tag,"joint_model"};
    EXPECT_FALSE(rgc::RunCommand(dump).succeeded);
    loaded->EditAnalysis().ClearJointResult(); repository.SaveModel(*loaded,"no-joint-result");
    dump.model_key_tag_list={"no-joint-result"}; EXPECT_FALSE(rgc::RunCommand(dump).succeeded);
}

TEST(CommandApiPipelineTest, JointFailureAndUnavailableOutcomesPersistThroughApiCliAndReload)
{
    command_test::ScopedTempDir directory{"joint_failure_outcomes"};
    const auto maps_dir=directory.path()/"maps";
    std::filesystem::create_directories(maps_dir);
    const auto model_path=directory.path()/"input.cif";
    const auto template_path=command_test::TestDataPath("test_model.cif");
    std::ifstream template_file(template_path);
    ASSERT_TRUE(template_file);
    const std::string template_text{std::istreambuf_iterator<char>{template_file},
        std::istreambuf_iterator<char>{}};
    const auto atom_marker=template_text.find("ATOM 1 C CA . ALA A 1");
    ASSERT_NE(atom_marker,std::string::npos);
    std::ofstream model_file(model_path);
    ASSERT_TRUE(model_file);
    model_file << template_text.substr(0,atom_marker);
    for(int index=0;index<25;++index)
    {
        const int serial=index+1;
        const int x=3+7*(index%5),y=3+7*(index/5);
        model_file << "ATOM " << serial << " C CA . ALA A " << serial << ' '
            << x << ' ' << y << " 3.0 1.0 0.0 1\n";
    }
    model_file << "ATOM 26 C CA . ALA B 1 3 6.5 3.0 1.0 0.0 1\n";
    model_file << "#\n";
    model_file.close();

    rgc::MapSimulationRequest simulation;
    simulation.model_file_path=model_path;
    simulation.output_dir=maps_dir;
    simulation.grid_spacing=.5;
    simulation.potential_model_choice=rgc::PotentialModel::SINGLE_GAUS;
    simulation.blurring_width_list={.55};
    simulation.verbosity=0;
    ASSERT_TRUE(rgc::RunCommand(simulation).succeeded);
    const auto map_path=FindGeneratedMap(maps_dir);
    ASSERT_FALSE(map_path.empty());

    rgc::PotentialJointRequest request;
    request.model_file_path=model_path;
    request.map_file_path=map_path;
    request.selected_chain_ids={"A"};
    request.verbosity=0;

    struct PipelineCase
    {
        const char * tag;
        rgc::detail::JointPostprocessingSnapshotHook hook;
        rgc::CommandOutcome outcome;
        int cli_exit;
    };
    for(const auto & failure:{
        PipelineCase{"search-failure",&InjectJointSearchFailure,rgc::CommandOutcome::JointNotConverged,3},
        PipelineCase{"no-donor",&InjectJointNoDonors,rgc::CommandOutcome::RhbmReconstructionUnavailable,4},
        PipelineCase{"no-donor-no-halo",&InjectJointNoDonors,rgc::CommandOutcome::JointQualified,0}})
    {
        SCOPED_TRACE(failure.tag);
        const bool qualified=failure.outcome!=rgc::CommandOutcome::JointNotConverged;
        const bool peeling_available=failure.outcome==rgc::CommandOutcome::JointQualified;
        request.selected_chain_ids=peeling_available ? std::vector<std::string>{"A","B"} :
            std::vector<std::string>{"A"};
        const auto check_persistence=[&](const std::filesystem::path & database,const std::string & key) {
            SCOPED_TRACE(key);
            rg::DataRepository repository{database};
            const auto loaded=qualified ? repository.LoadModel(key,request.database_path) : repository.LoadModel(key);
            ASSERT_NE(loaded,nullptr);
            const auto snapshot=loaded->GetAnalysisView().GetJointResult();
            ASSERT_TRUE(snapshot);
            ASSERT_TRUE(snapshot->initialization.valid);
            EXPECT_EQ(rg::IsQualifiedJointAnalysisResult(*snapshot),qualified);
            if(qualified)
            {
                EXPECT_EQ(rg::HasUnavailableJointContributorReconstruction(*snapshot),!peeling_available);
                ASSERT_TRUE(snapshot->contributor_reconstruction);
                EXPECT_EQ(snapshot->contributor_reconstruction->qualified_donor_count,0u);
                ASSERT_EQ(snapshot->contributor_reconstruction->replacements.size(),peeling_available ? 0u : 1u);
                for (const auto & replacement:snapshot->contributor_reconstruction->replacements)
                {
                    EXPECT_EQ(replacement.role,rg::FittingRole::ExternalHalo);
                    EXPECT_EQ(replacement.source,rg::ReconstructionSource::Unavailable);
                }
            }
            else
            {
                ASSERT_FALSE(snapshot->components.empty());
                EXPECT_EQ(snapshot->components.front().stop_reason,"block-recovery-exhausted");
            }
            for(const auto * atom:loaded->GetSelectedAtoms())
            {
                const auto view=rg::AtomLocalPotentialView::For(*atom);
                EXPECT_EQ(view.GetJointStageEstimate().point.has_value(),qualified);
                EXPECT_FALSE(view.GetPostJointQScore());
                EXPECT_TRUE(std::isnan(atom->GetStandardQScore()));
                EXPECT_EQ(view.GetPostFitPeeling().has_value(),peeling_available);
                EXPECT_EQ(view.GetPostJointLocalResult().has_value(),peeling_available);
                if (!peeling_available) EXPECT_FALSE(view.GetGroupMemberResult());
            }
        };

        request.saved_key_tag=failure.tag;
        request.database_path=directory.path()/(request.saved_key_tag+".sqlite");
        {
            ScopedJointPostprocessingSnapshotHook hook{failure.hook};
            const auto result=rgc::RunCommand(request);
            ASSERT_TRUE(result.succeeded);
            EXPECT_EQ(result.outcome,qualified ? rgc::CommandOutcome::JointQualified : failure.outcome);
        }
        rgc::PotentialRhbmRequest rhbm;
        rhbm.database_path=request.database_path;
        rhbm.output_database=directory.path()/(request.saved_key_tag+"-rhbm.sqlite");
        rhbm.model_key_tag=request.saved_key_tag;
        rhbm.verbosity=0;
        const auto before=rg::FileSha256(request.database_path);
        rgc::QScoreRequest scores;
        scores.database_path=request.database_path;
        scores.model_key_tag=request.saved_key_tag;
        scores.output_database=directory.path()/(request.saved_key_tag+"-scores.sqlite");
        scores.verbosity=0;
        const auto scored=rgc::RunCommand(scores);
        ASSERT_EQ(scored.succeeded,qualified);
        if (qualified)
        {
            EXPECT_EQ(scored.outcome,peeling_available ? rgc::CommandOutcome::QScoreCompleted :
                rgc::CommandOutcome::QScorePartial);
            auto geometry=rg::DataRepository(request.database_path,rg::DataRepository::Access::ReadOnly)
                .LoadModel(request.saved_key_tag);
            rg::qscore_storage::Load(scores.output_database,request.saved_key_tag,*geometry);
            EXPECT_TRUE(rg::CollectResidueQScores(*geometry,rg::QScoreMode::Standard).empty());
            std::size_t missing{};
            for (const auto * atom:geometry->GetSelectedAtoms())
            {
                EXPECT_TRUE(std::isfinite(atom->GetStandardQScore()));
                const auto & qscore=rg::AtomLocalPotentialView::For(*atom).GetPostJointQScore();
                ASSERT_TRUE(qscore);
                if (qscore->missing_contributor_count)
                {
                    ++missing;
                    EXPECT_FALSE(qscore->scores);
                    EXPECT_EQ(qscore->status,rg::EvidenceStatus::Unavailable);
                    EXPECT_EQ(qscore->reason,"contributor-unavailable");
                }
                else EXPECT_TRUE(qscore->scores);
            }
            EXPECT_EQ(missing==0,peeling_available);
            EXPECT_LT(missing,geometry->GetSelectedAtomCount());
        }
        else EXPECT_FALSE(std::filesystem::exists(scores.output_database));
        const auto downstream=rgc::RunCommand(rhbm);
        EXPECT_EQ(downstream.succeeded,qualified);
        EXPECT_EQ(before,rg::FileSha256(request.database_path));
        if (qualified)
            EXPECT_EQ(downstream.outcome,peeling_available ? rgc::CommandOutcome::RhbmCompleted : failure.outcome);
        check_persistence(qualified ? rhbm.output_database : request.database_path,request.saved_key_tag);

        if (failure.outcome==rgc::CommandOutcome::RhbmReconstructionUnavailable)
        {
            // Publish a successful result under the same key before retrying with no donors.
            auto previous=request;
            previous.database_path=directory.path()/"previous-source.sqlite";
            previous.selected_chain_ids={"A","B"};
            ASSERT_EQ(rgc::RunCommand(previous).outcome,rgc::CommandOutcome::JointQualified);
            auto different_parent=rg::DataRepository(previous.database_path,rg::DataRepository::Access::ReadOnly)
                .LoadModel(request.saved_key_tag);
            EXPECT_THROW(rg::qscore_storage::Load(scores.output_database,request.saved_key_tag,*different_parent),
                std::invalid_argument);
            auto retry=rhbm;
            retry.output_database=directory.path()/"retained.sqlite";
            retry.database_path=previous.database_path;
            ASSERT_EQ(rgc::RunCommand(retry).outcome,rgc::CommandOutcome::RhbmCompleted);
            rg::SQLiteWrapper database(retry.output_database,true);
            const auto published=[&] {
                database.Prepare("SELECT rhbm_run_id FROM model_object JOIN model_rhbm_run "
                    "USING (key_tag,rhbm_run_id) WHERE status='completed'");
                rg::SQLiteWrapper::StatementGuard guard(database);
                EXPECT_EQ(database.StepNext(),rg::SQLiteWrapper::StepRow());
                return database.GetColumn<std::string>(0);
            };
            const auto success=published();
            ASSERT_FALSE(success.empty());
            // A retained success must not bypass provenance checks for an unavailable attempt.
            rg::DataRepository retained(retry.output_database);
            auto attempted=rg::DataRepository(rhbm.output_database,rg::DataRepository::Access::ReadOnly)
                .LoadModel(request.saved_key_tag,request.database_path);
            EXPECT_THROW(retained.SaveRhbm(*attempted,request.saved_key_tag,"mismatched-parent",
                rg::FileSha256(previous.database_path),previous.database_path),std::invalid_argument);
            auto & observations=rg::ModelAnalysisData::Of(*attempted).joint_result->original_observations;
            ASSERT_FALSE(observations.empty());
            observations.front()+=1.0;
            EXPECT_THROW(retained.SaveRhbm(*attempted,request.saved_key_tag,"mismatched-observations",
                before,request.database_path),std::invalid_argument);
            EXPECT_EQ(published(),success);
            retry.database_path=request.database_path;
            ASSERT_EQ(rgc::RunCommand(retry).outcome,rgc::CommandOutcome::RhbmReconstructionUnavailable);
            EXPECT_EQ(published(),success);
            EXPECT_NO_THROW(retained.LoadModel(request.saved_key_tag,previous.database_path));
            EXPECT_THROW(retained.LoadModel(request.saved_key_tag,request.database_path),std::invalid_argument);
            database.Prepare("SELECT rhbm_run_id,source_sha256,reason,parent_payload_sha256 FROM model_rhbm_run "
                "WHERE status='unavailable'");
            rg::SQLiteWrapper::StatementGuard guard(database);
            ASSERT_EQ(database.StepNext(),rg::SQLiteWrapper::StepRow());
            EXPECT_NE(database.GetColumn<std::string>(0),success);
            EXPECT_EQ(database.GetColumn<std::string>(1),before);
            EXPECT_EQ(database.GetColumn<std::string>(2),rg::NoQualifiedReconstructionDonors);
            rg::SQLiteWrapper attempted_source(request.database_path,true);
            attempted_source.Prepare("SELECT payload_sha256 FROM model_object");
            rg::SQLiteWrapper::StatementGuard source_guard(attempted_source);
            ASSERT_EQ(attempted_source.StepNext(),rg::SQLiteWrapper::StepRow());
            EXPECT_EQ(database.GetColumn<std::string>(3),attempted_source.GetColumn<std::string>(0));
            EXPECT_EQ(database.StepNext(),rg::SQLiteWrapper::StepDone());
            EXPECT_EQ(rg::FileSha256(request.database_path),before);
        }

        request.saved_key_tag+="-cli";
        request.database_path=directory.path()/(request.saved_key_tag+".sqlite");
        {
            ScopedJointPostprocessingSnapshotHook hook{failure.hook};
            EXPECT_EQ(RunCli({"RHBM-GEM","potential_joint",
                "--model",model_path.string(),"--map",map_path.string(),
                "--database",request.database_path.string(),"--save-key",request.saved_key_tag,
                "--select-chain",peeling_available ? "A,B" : "A","--verbose","0"}),qualified ? 0 : failure.cli_exit);
        }
        const auto cli_output=directory.path()/(request.saved_key_tag+"-rhbm.sqlite");
        EXPECT_EQ(RunCli({"RHBM-GEM","potential_rhbm","-d",request.database_path.string(),
            "-k",request.saved_key_tag,"--output-database",cli_output.string(),"-v","0"}),
            qualified ? failure.cli_exit : 1);
        check_persistence(qualified ? cli_output : request.database_path,request.saved_key_tag);
    }
}

TEST(CommandApiPipelineTest, ProductionBoundedJointDefaultPersistsReloadsAndFeedsPostprocessing)
{
    command_test::ScopedTempDir directory{"bounded_joint_downstream"};
    const auto model_path=directory.path()/"bounded-input.cif";
    const auto template_path=command_test::TestDataPath("test_model.cif");
    std::ifstream template_file(template_path);
    ASSERT_TRUE(template_file);
    const std::string template_text{std::istreambuf_iterator<char>{template_file},
        std::istreambuf_iterator<char>{}};
    const auto atom_marker=template_text.find("ATOM 1 C CA . ALA A 1");
    ASSERT_NE(atom_marker,std::string::npos);
    std::ofstream model_file(model_path);
    ASSERT_TRUE(model_file);
    model_file << template_text.substr(0,atom_marker);
    for(int index=0;index<25;++index)
    {
        const int serial=index+1;
        const int x=index==0 ? 3 : index==1 ? 4 : 10+7*((index-2)%5);
        const int y=index<2 ? 3 : 3+7*((index-2)/5);
        model_file << "ATOM " << serial << " C CA . ALA A " << serial << ' '
            << x << ' ' << y << " 3.0 1.0 0.0 1\n";
    }
    model_file << "ATOM 26 C CA . ALA B 26 3.5 4.5 3.0 1.0 0.0 1\n";
    model_file << "#\n";
    model_file.close();

    const auto maps_dir=directory.path()/"maps";
    std::filesystem::create_directories(maps_dir);
    rgc::MapSimulationRequest simulation;
    simulation.model_file_path=model_path;
    simulation.output_dir=maps_dir;
    simulation.grid_spacing=.5;
    simulation.potential_model_choice=rgc::PotentialModel::SINGLE_GAUS;
    simulation.blurring_width_list={.55};
    simulation.verbosity=0;
    ASSERT_TRUE(rgc::RunCommand(simulation).succeeded);
    const auto map_path=FindGeneratedMap(maps_dir);
    ASSERT_FALSE(map_path.empty());

    const auto database_path=directory.path()/"bounded.sqlite";
    constexpr const char * key="bounded-joint";
    testing::internal::CaptureStdout();
    const auto cli_status=RunCli({"RHBM-GEM","potential_joint",
        "--model",model_path.string(),"--map",map_path.string(),
        "--database",database_path.string(),"--save-key",key,
        "--select-chain","A","--verbose","4"});
    const auto joint_log=testing::internal::GetCapturedStdout();
    ASSERT_EQ(cli_status,0) << joint_log;
    for (const auto * excluded : {"Contributor reconstruction", "Peeling", "QScore", "GroupingStage", "Spot", "Element type"})
        EXPECT_EQ(joint_log.find(excluded),std::string::npos);
    const auto parent=rg::DataRepository(database_path,rg::DataRepository::Access::ReadOnly).LoadModel(key);
    const auto & root=*parent->GetAnalysisView().GetJointResult();
    ASSERT_FALSE(root.joint_run_id.empty());
    ASSERT_FALSE(root.contributor_reconstruction);
    ASSERT_EQ(root.row_ids.size(),root.original_observations.size());
    EXPECT_TRUE(parent->GetAnalysisView().CollectAtomGroupKeys().empty());
    const auto output=directory.path()/"rhbm.sqlite";
    const auto digest=rg::FileSha256(database_path);
    const auto initial_calls=rgc::detail::initial_stage_calls;
    const auto solver_calls=rgc::detail::joint_solver_calls;
    const auto map_loads=rgc::command_internal::potential_map_loads;
    const auto score_calls=rgc::command_internal::standard_qscore_calls;
    ASSERT_EQ(RunCli({"RHBM-GEM","potential_rhbm","-d",database_path.string(),"-k",key,
        "--output-database",output.string(),"-v","0"}),0);
    EXPECT_EQ(map_loads,rgc::command_internal::potential_map_loads);
    EXPECT_EQ(score_calls,rgc::command_internal::standard_qscore_calls);
    const auto scores=directory.path()/"scores.sqlite";
    ASSERT_EQ(RunCli({"RHBM-GEM","qscore","-d",database_path.string(),"-k",key,
        "--output-database",scores.string(),"-v","0"}),0);
    EXPECT_EQ(map_loads+1,rgc::command_internal::potential_map_loads);
    EXPECT_EQ(score_calls+1,rgc::command_internal::standard_qscore_calls);
    EXPECT_EQ(initial_calls,rgc::detail::initial_stage_calls);
    EXPECT_EQ(solver_calls,rgc::detail::joint_solver_calls);
    EXPECT_EQ(rg::FileSha256(database_path),digest);
    rg::DataRepository repository{output};
    EXPECT_THROW(repository.LoadModel(key),std::invalid_argument);
    const auto loaded=repository.LoadModel(key,database_path);
    ASSERT_NE(loaded,nullptr);
    const auto & stored=*loaded->GetAnalysisView().GetJointResult();
    ASSERT_EQ(stored.joint_run_id,root.joint_run_id);
    EXPECT_EQ(stored.original_observations,root.original_observations);
    // Inject an interruption after opening the validated repository and replacing the previous root.
    {
        rg::SQLiteWrapper writer(output);
        writer.Execute("CREATE TRIGGER interrupt BEFORE INSERT ON model_stage_result "
            "BEGIN SELECT RAISE(ABORT,'interrupt'); END");
        const auto before=rg::FileSha256(output);
        EXPECT_THROW(repository.SaveRhbm(*loaded,key,"interrupted",digest,database_path),std::runtime_error);
        EXPECT_EQ(rg::FileSha256(output),before);
        writer.Execute("DROP TRIGGER interrupt");
    }
    EXPECT_NO_THROW(repository.LoadModel(key,database_path));
    auto reference_map=rg::ReadMap(map_path);
    auto reference_model=rg::ReadModel(model_path);
    ASSERT_NE(reference_map,nullptr);
    ASSERT_NE(reference_model,nullptr);
    ASSERT_TRUE(reference_map->MapValueArrayNormalization());
    reference_model->SelectAtoms([](const auto & atom) {return atom.GetChainID()=="A";});
    const auto reference=rgc::CaptureJointAnalysisResult(
        rgc::EstimateJointComponents(*reference_map,*reference_model));
    ASSERT_TRUE(rg::IsQualifiedJointAnalysisResult(reference));
    ExpectJointNumericalResultPreserved(reference,stored);
    const auto [height,offset]=rgc::GetReferenceGaussianParameters(*reference_map);
    EXPECT_TRUE(std::isnan(loaded->GetReferenceHeight()));
    EXPECT_TRUE(std::isnan(loaded->GetReferenceOffset()));
    EXPECT_TRUE(std::isnan(loaded->GetStandardAverageQScore()));
    for (const auto * atom:loaded->GetSelectedAtoms())
    {
        EXPECT_TRUE(std::isnan(atom->GetStandardQScore()));
        EXPECT_FALSE(rg::AtomLocalPotentialView::For(*atom).GetPostJointQScore());
    }
    rg::qscore_storage::Load(scores,key,*loaded);
    // An invalid run identity fails readback after replacing the rows. The transaction must roll back.
    const auto published_digest=rg::FileSha256(scores);
    EXPECT_THROW(rg::qscore_storage::Save(scores,key,*loaded,digest,root.joint_run_id),std::invalid_argument);
    EXPECT_EQ(published_digest,rg::FileSha256(scores));
    EXPECT_EQ(loaded->GetReferenceHeight(),height);
    EXPECT_EQ(loaded->GetReferenceOffset(),offset);
    for (const auto * atom:loaded->GetSelectedAtoms())
        EXPECT_EQ(atom->GetStandardQScore(),rgc::CalculateQScoreForAtom(*atom,*reference_map,*loaded,height,offset));
    for (const auto & component:reference.components)
    {
        const auto & ids=component.layout ? component.layout->full_atoms : component.atoms;
        for (std::size_t i=0;i<ids.size();++i)
        {
            const auto serial=std::stoi(reference.atom_ids.at(ids[i]));
            for (const auto * view : {parent.get(),loaded.get()})
            {
                const auto & estimate=rg::AtomLocalPotentialView::For(*view->FindAtomPtr(serial)).GetJointStageEstimate();
                ASSERT_TRUE(estimate.point);
                EXPECT_EQ(estimate.source.run_id,root.joint_run_id);
                EXPECT_EQ(estimate.source.component_id,component.id);
                EXPECT_EQ(estimate.source.role,root.selection_domain->RoleOf(ids[i]));
                const auto bits=[](double x){return std::bit_cast<std::uint64_t>(x);};
                EXPECT_EQ(bits(estimate.point->GetAmplitude()),bits(component.state->ac[2*i]));
                EXPECT_EQ(bits(estimate.point->GetWidth()),bits(component.state->tau[i]));
                EXPECT_EQ(bits(estimate.point->GetOffset()),bits(component.state->ac[2*i+1]));
            }
        }
    }
    rgc::FitOptions fit_options;
    fit_options.thread_size = 1;
    fit_options.quiet_mode = true;
    rgc::detail::JointPostprocessingMetrics metrics;
    rgc::detail::RunPotentialFittingWorkflowForSelection(*reference_map, *reference_model, fit_options, &metrics);
    ASSERT_TRUE(rg::IsQualifiedJointAnalysisResult(stored));
    ASSERT_TRUE(stored.selection_domain);
    EXPECT_EQ(stored.selection_domain->contributor_policy,"buffer-expansion-external-halo-exclusion-v1");
    ASSERT_TRUE(stored.contributor_reconstruction);
    EXPECT_TRUE(stored.contributor_reconstruction->replacements.empty());
    EXPECT_EQ(stored.selection_domain->output_indices.size(),25u);
    ASSERT_EQ(stored.atom_ids.size(),26u);
    ASSERT_EQ(stored.selection_domain->buffer_indices.size(),1u);
    const auto buffer_index=stored.selection_domain->buffer_indices.front();
    EXPECT_EQ(stored.atom_ids.at(buffer_index),"26");
    const auto buffer=rg::AtomLocalPotentialView::For(*loaded->FindAtomPtr(26));
    EXPECT_EQ(buffer.GetJointStageEstimate().source.role,rg::FittingRole::BufferTarget);
    EXPECT_TRUE(buffer.GetJointStageEstimate().point);
    EXPECT_FALSE(buffer.GetPostFitPeeling());
    EXPECT_FALSE(buffer.GetPostJointLocalResult());
    EXPECT_FALSE(buffer.GetPostJointQScore());
    const auto target_one=loaded->FindAtomPtr(1)->GetPosition();
    const auto target_two=loaded->FindAtomPtr(2)->GetPosition();
    const auto buffer_position=loaded->FindAtomPtr(26)->GetPosition();
    EXPECT_DOUBLE_EQ(std::hypot(target_one[0]-target_two[0],target_one[1]-target_two[1],
        target_one[2]-target_two[2]),1.0);
    EXPECT_LT(std::hypot(target_one[0]-buffer_position[0],target_one[1]-buffer_position[1],
        target_one[2]-buffer_position[2]),2.5);
    ASSERT_TRUE(stored.metadata.solver);
    EXPECT_EQ(stored.metadata.solver->search_method,"gauss-seidel-bcd");
    EXPECT_EQ(stored.metadata.solver->bcd_local_search,"active-set-lm");
    const auto calibration=std::find_if(stored.evidence.begin(),stored.evidence.end(),[](const auto & item) {
        return item.name=="global-width-calibration";
    });
    ASSERT_NE(calibration,stored.evidence.end());
    EXPECT_EQ(calibration->status,rg::JointCheckStatus::Passed);
    EXPECT_NE(calibration->reason.find("global-initial-stage-q50-k4"),std::string::npos);
    ASSERT_TRUE(calibration->value && calibration->threshold);
    EXPECT_NEAR(*calibration->threshold,4.0*(*calibration->value),1e-12);
    const auto donor_coverage=std::find_if(stored.evidence.begin(),stored.evidence.end(),[](const auto & item) {
        return item.name=="qualified-initial-stage-donor-coverage";
    });
    ASSERT_NE(donor_coverage,stored.evidence.end());
    ASSERT_TRUE(donor_coverage->value && donor_coverage->threshold);
    EXPECT_GE(*donor_coverage->value,*donor_coverage->threshold);
    ASSERT_FALSE(stored.components.empty());
    EXPECT_TRUE(std::any_of(stored.components.begin(),stored.components.end(),[](const auto & component) {
        return std::any_of(component.evidence.begin(),component.evidence.end(),[](const auto & item) {
            return item.name=="active-set-lm-subproblems" && item.status==rg::JointCheckStatus::Passed;
        });
    }));

    const auto reloaded_again = repository.LoadModel(key,database_path);
    ASSERT_NE(reloaded_again, nullptr);
    std::vector<rgc::features::OriginalShell> shells;
    std::size_t target_count{}, sample_count{}, local_result_count{}, local_available_count{}, group_member_count{};
    for(const auto * atom:loaded->GetSelectedAtoms())
    {
        const auto local=rg::AtomLocalPotentialView::For(*atom);
        const auto & second=local.GetJointStageEstimate();
        if(second.source.method!=rg::EstimateMethod::JointComponents || second.source.role!=rg::FittingRole::OutputTarget)
            continue;
        ++target_count;
        EXPECT_TRUE(second.point);
        const auto serial = atom->GetSerialID();
        SCOPED_TRACE(serial);
        const auto * reference_atom = reference_model->FindAtomPtr(serial);
        const auto * reloaded_atom = reloaded_again->FindAtomPtr(serial);
        ASSERT_NE(reference_atom, nullptr);
        ASSERT_NE(reloaded_atom, nullptr);
        const auto & expected = rg::AtomLocalPotentialView::For(*reference_atom).GetPostFitPeeling();
        ASSERT_TRUE(expected);
        shells.push_back({serial, atom->GetPosition()});
        joint_component_test::postprocessing::ExpectSameGridPeeling(*expected, local);
        joint_component_test::postprocessing::ExpectSameGridPeeling(*expected, rg::AtomLocalPotentialView::For(*reloaded_atom));
        sample_count += expected->samples.size();
        local_result_count+=local.GetPostJointLocalResult().has_value();
        if(local.GetPostJointLocalResult() && local.GetPostJointLocalResult()->status==rg::EvidenceStatus::Available)
            ++local_available_count;
        group_member_count+=local.GetGroupMemberResult().has_value();
    }
    EXPECT_EQ(target_count,25u);
    EXPECT_TRUE(rgc::features::RobustShellContrast(root, shells).UnionMedian());
    EXPECT_EQ(metrics.grid_peeling_sample_count, sample_count);
    EXPECT_EQ(metrics.available_peeling_sample_count, sample_count);
    EXPECT_EQ(metrics.unavailable_peeling_sample_count, 0u);
    EXPECT_EQ(local_result_count,target_count);
    EXPECT_GT(local_available_count,0u);
    EXPECT_GT(group_member_count,0u);

    RecordProperty("joint_target_count",static_cast<int>(target_count));
    RecordProperty("buffer_contributor_count",static_cast<int>(stored.selection_domain->buffer_indices.size()));

    std::filesystem::rename(model_path,directory.path()/"relocated.cif");
    rgc::ResultDumpRequest dump;
    dump.database_path=database_path; dump.model_key_tag_list={key};
    dump.output_dir=directory.path()/"export"; dump.verbosity=0;
    dump.printer_choice=rgc::PrinterType::GAUS_ESTIMATES;
    ASSERT_TRUE(rgc::RunCommand(dump).succeeded);
    std::ifstream estimates(dump.output_dir/"local_gaus_list_bounded-joint.csv");
    std::string line;
    ASSERT_TRUE(std::getline(estimates,line));
    std::size_t rows{};
    while (std::getline(estimates,line))
    {
        EXPECT_NE(line.find(",joint-components,available"),std::string::npos);
        ++rows;
    }
    EXPECT_EQ(rows,target_count);
    rgc::PotentialDisplayRequest display;
    display.database_path=database_path; display.model_key_tag_list={key}; display.verbosity=0;
    for (const auto painter:{rgc::PainterType::ATOM,rgc::PainterType::SIGNAL})
    {
        display.painter_choice=painter;
        display.output_dir=directory.path()/(painter==rgc::PainterType::ATOM ? "atom" : "signal");
        ASSERT_TRUE(rgc::RunCommand(display).succeeded);
#ifdef HAVE_ROOT
        EXPECT_GT(command_test::CountFilesWithExtension(display.output_dir,".pdf"),0u);
#endif
    }

    display.qscore_database=scores;
    display.database_path=output;
    display.joint_database=database_path;
    display.output_dir=directory.path()/"with-scores";
    ASSERT_TRUE(rgc::RunCommand(display).succeeded);
#ifdef HAVE_ROOT
    EXPECT_TRUE(std::ranges::any_of(std::filesystem::directory_iterator(display.output_dir),[](const auto & file) {
        return file.path().filename().string().starts_with("average_qscore_to_sequence_summary_");
    }));
#endif
    display.painter_choice=rgc::PainterType::ATOM;
    EXPECT_FALSE(rgc::RunCommand(display).succeeded);
    display.painter_choice=rgc::PainterType::SIGNAL;
    // A v29 RHBM with embedded QScores still renders without an external database.
    display.database_path=directory.path()/"embedded.sqlite";
    display.joint_database.clear();
    {
        rg::SQLiteWrapper archive(display.database_path),source(database_path,true);
        rg::model_storage::SaveEmbeddedRhbmFixture(archive,*loaded,key,digest,source);
    }
    const auto archive_digest=rg::FileSha256(display.database_path);
    EXPECT_THROW(rg::DataRepository(display.database_path,rg::DataRepository::Access::RhbmOutput),std::runtime_error);
    EXPECT_EQ(rg::FileSha256(display.database_path),archive_digest);
    display.output_dir=directory.path()/"embedded";
    display.qscore_database.clear();
    ASSERT_TRUE(rgc::RunCommand(display).succeeded);
#ifdef HAVE_ROOT
    EXPECT_TRUE(std::ranges::any_of(std::filesystem::directory_iterator(display.output_dir),[](const auto & file) {
        return file.path().filename().string().starts_with("average_qscore_to_sequence_summary_");
    }));
#endif
    display.qscore_database=scores;
    rg::SQLiteWrapper(scores).Execute("UPDATE qscore_atom SET serial_id=serial_id+0.5");
    EXPECT_FALSE(rgc::RunCommand(display).succeeded);
    rg::SQLiteWrapper(scores).Execute("UPDATE qscore_atom SET serial_id=serial_id-0.5, standard_qscore=0");
    EXPECT_FALSE(rgc::RunCommand(display).succeeded);

    const auto small_maps_dir=directory.path()/"small-maps";
    std::filesystem::create_directories(small_maps_dir);
    auto small_simulation=simulation;
    small_simulation.model_file_path=template_path;
    small_simulation.output_dir=small_maps_dir;
    ASSERT_TRUE(rgc::RunCommand(small_simulation).succeeded);
    const auto small_map_path=FindGeneratedMap(small_maps_dir);
    ASSERT_FALSE(small_map_path.empty());
    const auto small_database_path=directory.path()/"small-bounded.sqlite";
    constexpr const char * small_key="small-bounded-joint";
    int small_cli_status{};
    small_cli_status=RunCli({"RHBM-GEM","potential_joint",
        "--model",template_path.string(),"--map",small_map_path.string(),
        "--database",small_database_path.string(),"--save-key",small_key,
        "--select-chain","A","--verbose","0"});
    EXPECT_NE(small_cli_status,0);
    rg::DataRepository small_repository{small_database_path};
    const auto small_loaded=small_repository.LoadModel(small_key);
    ASSERT_NE(small_loaded,nullptr);
    const auto & small_stored=*small_loaded->GetAnalysisView().GetJointResult();
    EXPECT_FALSE(rg::IsQualifiedJointAnalysisResult(small_stored));
    const auto unavailable_calibration=std::find_if(small_stored.evidence.begin(),small_stored.evidence.end(),
        [](const auto & item) {return item.name=="global-width-calibration";});
    ASSERT_NE(unavailable_calibration,small_stored.evidence.end());
    EXPECT_EQ(unavailable_calibration->status,rg::JointCheckStatus::Unavailable);
    for(const auto * atom:small_loaded->GetSelectedAtoms())
    {
        const auto local=rg::AtomLocalPotentialView::For(*atom);
        EXPECT_FALSE(local.GetJointStageEstimate().point);
        EXPECT_FALSE(local.GetPostFitPeeling());
        EXPECT_FALSE(local.GetPostJointLocalResult());
        EXPECT_FALSE(local.GetGroupMemberResult());
    }
}

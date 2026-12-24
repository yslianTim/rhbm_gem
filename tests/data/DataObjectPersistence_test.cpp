#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <fstream>
#include <limits>
#include <boost/json.hpp>
#include "data/io/JointGeometry.hpp"
#include "data/io/detail/JointResultJson.hpp"
#include "data/io/detail/StageResultJson.hpp"
#include "core/estimator/PotentialFittingWorkflow.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/io/ModelMapFileIO.hpp>
#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <rhbm_gem/data/object/ChemicalComponentEntry.hpp>
#include <rhbm_gem/data/object/ModelAnalysisEditor.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include "support/CommandTestHelpers.hpp"
#include "support/DataObjectTestSupport.hpp"

namespace rg = rhbm_gem;

TEST(DataObjectPersistenceTest, SaveAndLoadModelWithoutRegistryState)
{
    const command_test::ScopedTempDir temp_dir{ "data_repository_schema_roundtrip" };
    const auto database_path{ temp_dir.path() / "repository.sqlite" };
    const auto model_path{ command_test::TestDataPath("test_model.cif") };

    rg::DataRepository repository{ database_path };
    auto model{ rg::ReadModel(model_path) };
    model->SetKeyTag("memory_model");
    model->SetPdbID("MODEL_REPOSITORY");
    repository.SaveModel(*model, "stored_model");

    auto loaded_model{ repository.LoadModel("stored_model") };
    ASSERT_NE(loaded_model, nullptr);
    EXPECT_EQ(loaded_model->GetKeyTag(), "stored_model");
    EXPECT_EQ(loaded_model->GetPdbID(), "MODEL_REPOSITORY");
    EXPECT_EQ(loaded_model->GetNumberOfAtom(), model->GetNumberOfAtom());
    EXPECT_EQ(loaded_model->GetNumberOfBond(), model->GetNumberOfBond());
}

TEST(DataObjectPersistenceTest, CifSugarHydrogensKeepDistinctAtomAndComponentKeys)
{
    const command_test::ScopedTempDir dir{ "cif_sugar_hydrogens" };
    const auto input = dir.path() / "input.cif";
    std::ofstream(input)
        << "data_sugar\nloop_\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n"
           "_atom_site.label_comp_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n"
           "_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
           "1 H \"H2'\" G 1 0 0 0\n2 H \"H4'\" G 1 4 0 0\n#\n";
    const auto path = dir.path() / "model.sqlite";
    rg::DataRepository repository{ path };
    repository.SaveModel(*rg::ReadModel(input), "model");
    const auto loaded = repository.LoadModel("model");
    ASSERT_EQ(loaded->GetNumberOfAtom(), 2u);
    const auto * component = loaded->FindChemicalComponentEntry(loaded->GetAtomList().front()->GetComponentKey());
    ASSERT_NE(component, nullptr);
    ASSERT_EQ(component->AtomEntries().size(), 2u);

    rg::SQLiteWrapper db{ path, true };
    db.Prepare("SELECT atom_id, atom_key FROM model_atom JOIN model_component_atom "
               "USING (key_tag, component_key, atom_id, atom_key) ORDER BY serial_id;");
    rg::SQLiteWrapper::StatementGuard guard(db);
    struct Expected { int serial; const char * name; AtomKey key; };
    for (const auto & [serial, name, key] : {Expected{1, "H2'", 32}, Expected{2, "H4'", 34}})
    {
        ASSERT_EQ(db.StepNext(), rg::SQLiteWrapper::StepRow());
        EXPECT_EQ(db.GetColumn<std::string>(0), name);
        EXPECT_EQ(db.GetColumn<int>(1), key);
        const auto * atom = loaded->FindAtomPtr(serial);
        ASSERT_NE(atom, nullptr);
        EXPECT_EQ(atom->GetAtomID(), name);
        EXPECT_EQ(static_cast<int>(atom->GetSpot()), key);
        EXPECT_EQ(atom->GetAtomKey(), key);
        EXPECT_EQ(component->AtomEntries().at(key).atom_id, name);
    }
    EXPECT_EQ(db.StepNext(), rg::SQLiteWrapper::StepDone());
}

TEST(DataObjectPersistenceTest, PdbH4PrimeKeepsZeroAtomKeyAndRestoresSpot)
{
    const command_test::ScopedTempDir dir{ "pdb_h4_prime" };
    const auto input = dir.path() / "input.pdb";
    std::ofstream(input)
        << "ATOM      1  H4'   G A   1       0.000   0.000   0.000  1.00 10.00           H  \nEND\n";
    rg::DataRepository repository{ dir.path() / "model.sqlite" };
    repository.SaveModel(*rg::ReadModel(input), "model");
    const auto loaded = repository.LoadModel("model");
    const auto * atom = loaded->FindAtomPtr(1);
    ASSERT_NE(atom, nullptr);
    EXPECT_EQ(atom->GetAtomID(), "H4'");
    EXPECT_EQ(atom->GetAtomKey(), 0);
    EXPECT_EQ(static_cast<int>(atom->GetSpot()), 34);
}

TEST(DataObjectPersistenceTest, RejectsObsoleteH4PrimeKeysInAtomsAndComponentEntries)
{
    const command_test::ScopedTempDir dir{ "obsolete_h4_key" };
    const auto path = dir.path() / "model.sqlite";
    rg::DataRepository repository{ path };
    const auto make_model = [](const char * atom_name, const char * entry_name) {
        rg::ModelObjectParts parts;
        constexpr auto guanine = static_cast<ComponentKey>(Residue::G);
        auto & component = parts.chemical_component_entry_map[guanine];
        component = std::make_unique<rg::ChemicalComponentEntry>();
        component->SetComponentId("G");
        component->SetComponentMolecularWeight(0.);
        component->SetStandardMonomerFlag(true);
        component->AddComponentAtomEntry(32, {entry_name, Element::HYDROGEN, false, StereoChemistry::NONE});
        auto atom = std::make_unique<rg::AtomObject>();
        atom->SetSerialID(1);
        atom->SetComponentID("G");
        atom->SetComponentKey(guanine);
        atom->SetAtomID(atom_name);
        atom->SetElement(Element::HYDROGEN);
        atom->SetAtomKey(32);
        parts.atom_list.emplace_back(std::move(atom));
        return rg::AssembleModelObject(std::move(parts));
    };
    const auto valid = make_model("H2'", "H2'");
    repository.SaveModel(valid, "keep");
    for (const std::string key : {"atom", "dictionary", "both"})
    {
        SCOPED_TRACE(key);
        const bool bad_atom = key != "dictionary";
        const bool bad_entry = key != "atom";
        const auto invalid = make_model(bad_atom ? "H4'" : "H2'", bad_entry ? "H4'" : "H2'");
        EXPECT_THROW(repository.SaveModel(invalid, "keep"), std::invalid_argument);

        // A plain Model has no RHBM fingerprint that could mask the key check.
        repository.SaveModel(valid, key);
        if (bad_atom)
            data_test::ExecuteSql(path, "UPDATE model_atom SET atom_id='H4''' WHERE key_tag='" + key + "'");
        if (bad_entry)
            data_test::ExecuteSql(path, "UPDATE model_component_atom SET atom_id='H4''' WHERE key_tag='" + key + "'");
        try
        {
            repository.LoadModel(key);
            ADD_FAILURE() << "Accepted obsolete H4' key";
        }
        catch (const std::invalid_argument & error)
        {
            const std::string message = error.what();
            EXPECT_NE(message.find("H4'"), std::string::npos);
            EXPECT_NE(message.find("32"), std::string::npos);
            EXPECT_NE(message.find(bad_entry ? "model_component_atom" : "model_atom"), std::string::npos);
            EXPECT_NE(message.find("'" + key + "'"), std::string::npos);
            EXPECT_NE(message.find("Rebuild"), std::string::npos);
        }
        const auto retained = repository.LoadModel("keep");
        ASSERT_EQ(retained->GetNumberOfAtom(), 1u);
        EXPECT_EQ(retained->GetAtomList().front()->GetAtomID(), "H2'");
        const auto * component = retained->FindChemicalComponentEntry(static_cast<ComponentKey>(Residue::G));
        ASSERT_NE(component, nullptr);
        EXPECT_EQ(component->AtomEntries().at(32).atom_id, "H2'");
    }
}

TEST(DataObjectPersistenceTest, StandardQScoresAndReferenceParametersRoundTripThroughRepository)
{
    const command_test::ScopedTempDir temp_dir{ "standard_qscore_roundtrip" };
    const auto database_path{ temp_dir.path() / "repository.sqlite" };

    rg::DataRepository repository{ database_path };
    auto model{ data_test::MakeModelWithBond() };
    ASSERT_EQ(model->GetAtomList().size(), 2u);
    model->SetStandardAverageQScore(0.625);
    model->SetReferenceHeight(1.25);
    model->SetReferenceOffset(-0.5);
    model->GetAtomList().at(0)->SetStandardQScore(0.5);
    model->GetAtomList().at(1)->SetStandardQScore(0.75);

    repository.SaveModel(*model, "model");
    auto loaded_model{ repository.LoadModel("model") };

    ASSERT_NE(loaded_model, nullptr);
    ASSERT_EQ(loaded_model->GetAtomList().size(), 2u);
    EXPECT_DOUBLE_EQ(loaded_model->GetStandardAverageQScore(), 0.625);
    EXPECT_DOUBLE_EQ(loaded_model->GetReferenceHeight(), 1.25);
    EXPECT_DOUBLE_EQ(loaded_model->GetReferenceOffset(), -0.5);
    EXPECT_DOUBLE_EQ(loaded_model->GetAtomList().at(0)->GetStandardQScore(), 0.5);
    EXPECT_DOUBLE_EQ(loaded_model->GetAtomList().at(1)->GetStandardQScore(), 0.75);
}

TEST(DataObjectPersistenceTest, SamplingEntriesRoundTripPreservesSelection)
{
    const command_test::ScopedTempDir temp_dir{ "data_schema_raw_peeling_sampling_roundtrip" };
    const auto database_path{ temp_dir.path() / "raw_peeling_sampling.sqlite" };

    rg::DataRepository repository{ database_path };
    auto model{ data_test::MakeModelWithBond() };
    auto * atom{ model->GetAtomList().at(0).get() };
    auto editor{ model->EditAnalysis() };
    editor.SetAtomLocalSamplingEntries(*atom, {
        LocalPotentialSample{
            6.0, SamplingPoint{ 0.1, { 0.0, 0.0, 0.0 }, true } },
        LocalPotentialSample{
            4.0, SamplingPoint{ 0.2, { 0.0, 0.0, 0.0 }, false } }
    });
    const auto document{ boost::json::parse(rg::stage_result_io::Encode(*model)) };
    const auto & raw_sample{ document.at("atoms").as_array().front().at("raw").as_array().front() };
    EXPECT_DOUBLE_EQ(raw_sample.at("y").to_number<double>(), 6.0);
    EXPECT_FALSE(raw_sample.as_object().contains("sampling_value"));
    repository.SaveModel(*model, "model");

    auto loaded_model{ repository.LoadModel("model") };
    ASSERT_NE(loaded_model, nullptr);
    const auto view{
        rg::AtomLocalPotentialView::For(*loaded_model->GetAtomList().at(0)) };
    const auto & raw_entries{ view.GetSamplingEntriesView() };

    ASSERT_EQ(raw_entries.size(), 2u);
    EXPECT_DOUBLE_EQ(raw_entries.at(0).response, 6.0);
    EXPECT_DOUBLE_EQ(raw_entries.at(1).response, 4.0);
    EXPECT_TRUE(raw_entries.at(0).point.is_selected);
    EXPECT_FALSE(raw_entries.at(1).point.is_selected);
}

TEST(DataObjectPersistenceTest, SamplingGeometryRoundTripsAndReplacementRestoresCoordinates)
{
    const command_test::ScopedTempDir dir{"sampling_geometry"};
    rg::DataRepository repository(dir.path() / "samples.sqlite");
    const LocalPotentialSampleList samples{
        {6, {.1, {0, 0, 0}, true}}, {4, {.2, {1, 2, 3}, false}}};
    for (const bool geometry : {true, false})
    {
        SCOPED_TRACE(geometry);
        auto model = data_test::MakeModelWithBond();
        model->EditAnalysis().SetAtomLocalSamplingEntries(*model->FindAtomPtr(1), samples);
        const auto with_geometry = rg::stage_result_io::Encode(*model);
        auto document = boost::json::parse(with_geometry);
        auto & atom = document.at("atoms").as_array().front();
        atom.at("geometry") = geometry;
        if (!geometry)
            for (auto & sample : atom.at("raw").as_array()) sample.at("position") = nullptr;
        const auto expected = boost::json::serialize(document);
        auto restored = data_test::MakeModelWithBond();
        rg::stage_result_io::Decode(*restored, expected);
        EXPECT_EQ(rg::AtomLocalPotentialView::For(*restored->FindAtomPtr(1)).HasSampleGeometry(), geometry);
        EXPECT_EQ(rg::stage_result_io::Encode(*restored), expected);
        repository.SaveModel(*restored, "samples");
        auto loaded = repository.LoadModel("samples");
        const auto view = rg::AtomLocalPotentialView::For(*loaded->FindAtomPtr(1));
        EXPECT_EQ(view.HasSampleGeometry(), geometry);
        EXPECT_EQ(rg::stage_result_io::Encode(*loaded), expected);

        loaded->EditAnalysis().SetAtomLocalSamplingEntries(*loaded->FindAtomPtr(1), samples);
        EXPECT_TRUE(view.HasSampleGeometry());
        EXPECT_EQ(rg::stage_result_io::Encode(*loaded), with_geometry);
        repository.SaveModel(*loaded, "samples");
        auto replaced = repository.LoadModel("samples");
        EXPECT_TRUE(rg::AtomLocalPotentialView::For(*replaced->FindAtomPtr(1)).HasSampleGeometry());
        EXPECT_EQ(rg::stage_result_io::Encode(*replaced), with_geometry);
        loaded->EditAnalysis().SetAtomLocalSamplingEntries(*loaded->FindAtomPtr(1), {});
        EXPECT_TRUE(view.HasSampleGeometry());
        EXPECT_TRUE(view.GetSamplingEntriesView().empty());
    }
}

TEST(DataObjectPersistenceTest, DoublePrecisionDomainValuesRoundTripWithoutNarrowing)
{
    const command_test::ScopedTempDir temp_dir{ "data_schema_double_precision_roundtrip" };
    const auto database_path{ temp_dir.path() / "double_precision.sqlite" };
    constexpr ComponentKey component_key{ 30 };

    rg::ModelObjectParts parts;
    auto component{ std::make_unique<rg::ChemicalComponentEntry>() };
    component->SetComponentId("DBL");
    component->SetComponentName("DOUBLE PRECISION COMPONENT");
    component->SetComponentType("non-polymer");
    component->SetComponentFormula("C1");
    component->SetComponentMolecularWeight(123.456789012345);
    component->SetStandardMonomerFlag(false);
    parts.chemical_component_entry_map.emplace(
        component_key, std::move(component));

    auto atom{ std::make_unique<rg::AtomObject>() };
    atom->SetSerialID(1);
    atom->SetComponentID("DBL");
    atom->SetComponentKey(component_key);
    atom->SetAtomID("C1");
    atom->SetPosition(
        1.0000000000000002,
        16777217.125,
        -0.123456789012345);
    atom->SetOccupancy(0.123456789012345);
    atom->SetTemperature(12.3456789012345);
    parts.atom_list.emplace_back(std::move(atom));

    auto model{ std::make_unique<rg::ModelObject>(
        rg::AssembleModelObject(std::move(parts))) };
    auto * stored_atom{ model->GetAtomList().front().get() };
    const LocalPotentialSampleList raw_samples{
        { 16777217.125,
            SamplingPoint{ 1.0000000000000002, { 0.0, 0.0, 0.0 }, true } },
        { -0.123456789012345,
            SamplingPoint{ 0.3333333333333333, { 0.0, 0.0, 0.0 }, false } }
    };
    auto editor{ model->EditAnalysis() };
    editor.SetAtomLocalSamplingEntries(*stored_atom, raw_samples);

    rg::DataRepository repository{ database_path };
    repository.SaveModel(*model, "model");
    const auto loaded_model{ repository.LoadModel("model") };
    ASSERT_NE(loaded_model, nullptr);
    ASSERT_EQ(loaded_model->GetAtomList().size(), 1u);

    const auto & loaded_atom{ *loaded_model->GetAtomList().front() };
    EXPECT_DOUBLE_EQ(loaded_atom.GetPosition().at(0), 1.0000000000000002);
    EXPECT_DOUBLE_EQ(loaded_atom.GetPosition().at(1), 16777217.125);
    EXPECT_DOUBLE_EQ(loaded_atom.GetPosition().at(2), -0.123456789012345);
    EXPECT_DOUBLE_EQ(loaded_atom.GetOccupancy(), 0.123456789012345);
    EXPECT_DOUBLE_EQ(loaded_atom.GetTemperature(), 12.3456789012345);

    const auto component_keys{ loaded_model->GetComponentKeyList() };
    ASSERT_EQ(component_keys.size(), 1u);
    const auto * loaded_component{
        loaded_model->FindChemicalComponentEntry(component_keys.front()) };
    ASSERT_NE(loaded_component, nullptr);
    EXPECT_DOUBLE_EQ(
        loaded_component->GetComponentMolecularWeight(),
        123.456789012345);

    const auto view{ rg::AtomLocalPotentialView::For(loaded_atom) };
    const auto & loaded_raw{ view.GetSamplingEntriesView() };
    ASSERT_EQ(loaded_raw.size(), raw_samples.size());
    EXPECT_DOUBLE_EQ(loaded_raw.at(0).point.distance, 1.0000000000000002);
    EXPECT_DOUBLE_EQ(loaded_raw.at(0).response, 16777217.125);
    EXPECT_TRUE(loaded_raw.at(0).point.is_selected);
    EXPECT_DOUBLE_EQ(loaded_raw.at(1).point.distance, 0.3333333333333333);
    EXPECT_DOUBLE_EQ(loaded_raw.at(1).response, -0.123456789012345);
    EXPECT_FALSE(loaded_raw.at(1).point.is_selected);
    EXPECT_FALSE(data_test::HasTable(database_path,"model_atom_local_potential"));
}

TEST(DataObjectPersistenceTest, GaussianOffsetRoundTripPreservesAnalysisResults)
{
    const command_test::ScopedTempDir temp_dir{ "data_schema_gaussian_roundtrip" };
    const auto database_path{ temp_dir.path() / "gaussian.sqlite" };

    rg::DataRepository repository{ database_path };
    auto model{ data_test::MakeModelWithBond() };
    model->SelectAllAtoms();
    auto editor{ model->EditAnalysis() };
    editor.InitializeFromSelection();
    auto * atom{ model->GetAtomList().at(0).get() };

    rg::LocalGaussianResult local_result;
    local_result.alpha_r = 0.5;
    local_result.ols = rg::GaussianModel3DWithUncertainty{
        rg::GaussianModel3D{ 1.0, 0.6, 0.11 },
        rg::GaussianModel3DUncertainty{} };
    local_result.mdpde = rg::GaussianModel3DWithUncertainty{
        rg::GaussianModel3D{ 1.5, 0.7, -0.22 },
        rg::GaussianModel3DUncertainty{} };
    rg::GroupGaussianMemberResult member_result;
    member_result.posterior = rg::GaussianModel3DWithUncertainty{
        rg::GaussianModel3D{ 1.7, 0.8, -0.33 },
        rg::GaussianModel3DUncertainty{ 0.1, 0.2, 0.3 } };
    member_result.is_outlier = true;
    member_result.statistical_distance = 2.5;
    const auto view{ model->GetAnalysisView() };
    const auto group_key{ view.CollectAtomGroupKeys().front() };
    atom = view.GetAtomObjectList(group_key).front();
    rg::GroupGaussianResult group_result;
    group_result.alpha_g = 0.25;
    group_result.mean = rg::GaussianModel3D{ 2.0, 0.9, 0.12 };
    group_result.mdpde = rg::GaussianModel3D{ 2.1, 1.0, -0.23 };
    group_result.prior = rg::GaussianModel3DWithUncertainty{
        rg::GaussianModel3D{ 2.2, 1.1, -0.34 },
        rg::GaussianModel3DUncertainty{ 0.4, 0.5, 0.6 } };
    group_result.member_results.resize(
        view.GetAtomObjectList(group_key).size());
    group_result.member_results.front() = member_result;
    editor.SetAtomInitialStageGaussianResult(
        *atom, local_result);
    editor.ApplyAtomGroupGaussianResult(group_key, group_result);

    repository.SaveModel(*model, "model");
    auto loaded_model{ repository.LoadModel("model") };
    ASSERT_NE(loaded_model, nullptr);

    const auto loaded_local{
        rg::AtomLocalPotentialView::For(*loaded_model->FindAtomPtr(atom->GetSerialID())) };
    const auto loaded_local_result{
        loaded_local.GetInitialStageGaussianResult() };
    EXPECT_DOUBLE_EQ(loaded_local_result.alpha_r, 0.5);
    EXPECT_DOUBLE_EQ(loaded_local_result.ols.GetModel().GetOffset(), 0.11);
    EXPECT_DOUBLE_EQ(loaded_local_result.mdpde.GetModel().GetOffset(), -0.22);
    const auto & loaded_member_result{ loaded_local.GetGroupMemberResult() };
    ASSERT_TRUE(loaded_member_result.has_value());
    EXPECT_DOUBLE_EQ(
        loaded_member_result->posterior.GetModel().GetOffset(), -0.33);
    EXPECT_TRUE(loaded_member_result->is_outlier);
    EXPECT_DOUBLE_EQ(loaded_member_result->statistical_distance, 2.5);

    const auto loaded_view{ loaded_model->GetAnalysisView() };
    EXPECT_EQ(loaded_view.CollectAtomGroupKeys().size(), view.CollectAtomGroupKeys().size());
    EXPECT_EQ(loaded_view.GetAtomObjectList(group_key).size(), view.GetAtomObjectList(group_key).size());
    EXPECT_DOUBLE_EQ(loaded_view.GetAtomAlphaG(group_key), 0.25);
    EXPECT_DOUBLE_EQ(loaded_view.GetAtomGroupMDPDE(group_key).GetOffset(), -0.23);
    EXPECT_DOUBLE_EQ(loaded_view.GetAtomGroupPrior(group_key).GetOffset(), -0.34);
    for (int parameter = 0; parameter < 3; ++parameter)
    {
        EXPECT_DOUBLE_EQ(loaded_view.GetAtomGroupMean(group_key).GetModelParameter(parameter),
            group_result.mean.GetModelParameter(parameter));
        EXPECT_DOUBLE_EQ(loaded_view.GetAtomGroupMDPDE(group_key).GetModelParameter(parameter),
            group_result.mdpde.GetModelParameter(parameter));
        EXPECT_DOUBLE_EQ(loaded_view.GetAtomGroupPriorWithUncertainty(group_key)
            .GetModelStandardDeviation(parameter), group_result.prior.GetModelStandardDeviation(parameter));
        EXPECT_DOUBLE_EQ(loaded_member_result->posterior.GetModelStandardDeviation(parameter),
            member_result.posterior.GetModelStandardDeviation(parameter));
    }
    EXPECT_DOUBLE_EQ(
        loaded_view.GetAtomGroupMean(group_key).GetOffset(),
        0.12);
    EXPECT_DOUBLE_EQ(
        loaded_view.GetAtomGroupPriorWithUncertainty(group_key)
            .GetStandardDeviationModel().GetOffset(),
        0.6);

    editor.InitializeFromSelection();
    repository.SaveModel(*model, "model");
    EXPECT_FALSE(data_test::HasTable(database_path, "model_atom_posterior"));
    auto reset_model{ repository.LoadModel("model") };
    EXPECT_FALSE(rg::AtomLocalPotentialView::For(*reset_model->FindAtomPtr(atom->GetSerialID()))
        .GetGroupMemberResult().has_value());
}

TEST(DataObjectPersistenceTest, DatabaseRoundTripPreservesChainMetadataAndSelection)
{
    const command_test::ScopedTempDir temp_dir{ "data_schema_chain_roundtrip" };
    const auto database_path{ temp_dir.path() / "roundtrip.sqlite" };
    const auto model_path{ command_test::TestDataPath("test_model_keyvalue_entity.cif") };

    auto original_model{ data_test::LoadFixtureModel(model_path) };
    const auto original_chain_map{ original_model->GetChainIDListMap() };
    original_model->SelectAllAtoms();
    const auto original_selected_count{ original_model->GetSelectedAtomCount() };

    rg::DataRepository repository{ database_path };
    repository.SaveModel(*original_model, "model");
    auto loaded_model{ repository.LoadModel("model") };

    EXPECT_EQ(loaded_model->GetChainIDListMap(), original_chain_map);
    EXPECT_GT(data_test::CountRows(database_path, "model_chain_map", "model"), 0);
    EXPECT_EQ(loaded_model->GetSelectedAtomCount(), original_selected_count);
}

TEST(DataObjectPersistenceTest, DistinctUnsanitizedKeysDoNotCollideInV14Schema)
{
    const command_test::ScopedTempDir temp_dir{ "data_schema_key_collision" };
    const auto database_path{ temp_dir.path() / "collision.sqlite" };
    const auto model_path{ command_test::TestDataPath("test_model.cif") };

    rg::DataRepository repository{ database_path };
    auto model_a{ rg::ReadModel(model_path) };
    auto model_b{ rg::ReadModel(model_path) };
    model_a->SetPdbID("MODEL_A");
    model_b->SetPdbID("MODEL_B");

    repository.SaveModel(*model_a, "a-b");
    repository.SaveModel(*model_b, "a_b");

    EXPECT_EQ(repository.LoadModel("a-b")->GetPdbID(), "MODEL_A");
    EXPECT_EQ(repository.LoadModel("a_b")->GetPdbID(), "MODEL_B");
    EXPECT_EQ(data_test::CountRows(database_path, "model_object"), 2);
}

TEST(DataObjectPersistenceTest, SaveRenamedKeyDoesNotRenameInMemoryObject)
{
    const command_test::ScopedTempDir temp_dir{ "data_schema_rename_semantics" };
    const auto database_path{ temp_dir.path() / "rename.sqlite" };
    auto model{ data_test::MakeModelWithBond() };
    model->SetKeyTag("memory_model");

    rg::DataRepository repository{ database_path };
    repository.SaveModel(*model, "saved_model");

    EXPECT_EQ(model->GetKeyTag(), "memory_model");
    EXPECT_EQ(repository.LoadModel("saved_model")->GetKeyTag(), "saved_model");
}

TEST(DataObjectPersistenceTest, LoadModelRestoresSelectionFromPersistedColumns)
{
    const command_test::ScopedTempDir temp_dir{ "data_schema_selection_restore" };
    const auto database_path{ temp_dir.path() / "selection.sqlite" };

    auto model{ data_test::MakeModelWithBond() };
    auto & atoms{ model->GetAtomList() };
    ASSERT_EQ(atoms.size(), 2u);
    model->SelectAllAtoms(false);
    model->SetAtomSelected(atoms.at(0)->GetSerialID(), true);
    model->SelectAllBonds(false);
    model->SetBondSelected(
        atoms.at(0)->GetSerialID(), atoms.at(1)->GetSerialID(), true);
    model->EditAnalysis().SetAtomInitialStageAlphaR(
        *atoms.at(1), 0.9);

    rg::DataRepository repository{ database_path };
    repository.SaveModel(*model, "model");
    auto loaded_model{ repository.LoadModel("model") };

    ASSERT_NE(loaded_model, nullptr);
    ASSERT_EQ(loaded_model->GetSelectedAtomCount(), 1u);
    EXPECT_EQ(
        loaded_model->GetSelectedAtoms().front()->GetSerialID(),
        atoms.at(0)->GetSerialID());
    EXPECT_EQ(loaded_model->GetSelectedBondCount(), 1u);
    EXPECT_TRUE(rg::AtomLocalPotentialView::For(
        *loaded_model->FindAtomPtr(atoms.at(1)->GetSerialID())).IsAvailable());
    data_test::ExecuteSql(database_path, "UPDATE model_atom SET source_ordinal=3 WHERE source_ordinal=1;");
    EXPECT_THROW(repository.LoadModel("model"), std::invalid_argument);
}

TEST(DataObjectPersistenceTest, LoadModelThrowsWhenDatabaseKeyIsMissing)
{
    const command_test::ScopedTempDir temp_dir{ "data_schema_missing_database_key" };
    const auto database_path{ temp_dir.path() / "missing.sqlite" };

    rg::DataRepository repository{ database_path };
    EXPECT_THROW((void)repository.LoadModel("missing"), std::runtime_error);
}

TEST(DataObjectPersistenceTest, GroupWriteFailureRollsBackAnalysisReplacement)
{
    const command_test::ScopedTempDir temp_dir{ "data_group_rollback" };
    const auto database_path{ temp_dir.path() / "group.sqlite" };
    rg::DataRepository repository{ database_path };
    auto model{ data_test::MakeModelWithBond() };
    model->SelectAllAtoms();
    auto editor{ model->EditAnalysis() };
    editor.InitializeFromSelection();
    const auto view{ model->GetAnalysisView() };
    const auto group_key{ view.CollectAtomGroupKeys().front() };
    rg::GroupGaussianResult result;
    result.alpha_g = 0.2;
    result.prior = rg::GaussianModel3DWithUncertainty{
        rg::GaussianModel3D{ 2.0, 0.8, 0.3 }, rg::GaussianModel3DUncertainty{} };
    result.member_results.assign(view.GetAtomObjectList(group_key).size(),
        rg::GroupGaussianMemberResult{ result.prior, true, 2.5 });
    editor.ApplyAtomGroupGaussianResult(group_key, result);
    repository.SaveModel(*model, "model");

    result.alpha_g = 0.9;
    result.member_results.front().statistical_distance = 8.0;
    editor.ApplyAtomGroupGaussianResult(group_key, result);
    data_test::ExecuteSql(database_path,
        "CREATE TRIGGER reject_group_insert BEFORE INSERT ON model_stage_result "
        "BEGIN SELECT RAISE(ABORT, 'test group write failure'); END;");
    EXPECT_THROW(repository.SaveModel(*model, "model"), std::runtime_error);
    data_test::ExecuteSql(database_path, "DROP TRIGGER reject_group_insert;");

    auto loaded{ repository.LoadModel("model") };
    const auto loaded_view{ loaded->GetAnalysisView() };
    EXPECT_DOUBLE_EQ(loaded_view.GetAtomAlphaG(group_key), 0.2);
    const auto & member{ rg::AtomLocalPotentialView::For(
        *loaded_view.GetAtomObjectList(group_key).front()).GetGroupMemberResult() };
    ASSERT_TRUE(member.has_value());
    EXPECT_DOUBLE_EQ(member->statistical_distance, 2.5);
}

namespace {
rg::JointAnalysisResult CurrentJointExample(bool with_halo=true)
{
    rg::JointAnalysisResult result;
    result.parameterization_contract=std::string(rg::JointBufferExpansionParameterizationContract);
    result.metadata.model_sha256=std::string(64,'a');
    result.metadata.map_sha256=std::string(64,'b');
    result.metadata.software=rg::JointSoftwareProvenance{"saved-version",std::string(64,'c'),
        std::string(64,'d'),std::string(64,'e')};
    result.metadata.map_normalization=rg::JointMapNormalization{true,true,2.5};
    result.metadata.solver=rg::JointSolverProvenance{};
    auto & solver=*result.metadata.solver;
    solver.search_method="gauss-seidel-bcd";
    solver.bcd_core_atoms=12;
    solver.contract_version=std::string(rg::JointSolverProvenanceContractVersion);
    solver.sparse_backend="EIGEN";
    solver.bcd_policy_version=std::string(rg::BcdPolicyContractVersion);
    solver.bcd_maximum_sweeps=1000;
    solver.bcd_order="forward";
    solver.bcd_local_search=std::string(rg::BcdBoundedLocalSearchName);
    result.atom_ids=with_halo ? std::vector<std::string>{"1","2"} : std::vector<std::string>{"1"};
    result.row_ids={"voxel-1","constant"};
    result.fitting_row_ids={"voxel-1"};
    result.fitting_to_original_contributors={0};
    result.fitting_to_original_rows={0};
    result.available_row_mask={true,false};
    result.selection_domain=rg::JointSelectionDomain{};
    result.selection_domain->output_indices={0};
    result.selection_domain->contributor_policy=std::string(rg::BufferExpansionContributorPolicy);
    result.selection_domain->buffer_expansion=rg::JointBufferExpansionProvenance{
        2,1,1,with_halo ? 1u:0u,with_halo ? 1u:0u,0};
    result.initialization.valid=true;
    result.initialization.reason="valid-widths";
    result.initialization.tau={0.5};
    result.objective=0.012345678901234567;
    result.observation_scale=9;
    result.runtime_convergence=rg::JointCheckStatus::Failed;
    result.target_runtime_convergence=rg::JointCheckStatus::Failed;
    rg::JointAnalysisComponent component;
    component.id="component-0";
    component.atoms={0};
    component.rows={0};
    component.stop_reason="budget";
    component.search_sweeps=120;
    component.first_order_stationarity_sweep=107;
    component.confirmed_stationarity_sweep=108;
    component.endpoint_certification_sweep=108;
    component.state=rg::JointState{{2.123456789012345,-0.3},{0.5},{std::log(0.5)},{1e-14},0.012345678901234567};
    component.runtime_convergence=rg::JointCheckStatus::Failed;
    component.target_runtime_convergence=rg::JointCheckStatus::Failed;
    component.evidence.push_back({"active-set-lm-subproblems",rg::JointCheckStatus::Passed,
        rg::JointEvidenceScope::ComponentLocal,1.0,{},"solves=1"});
    rg::JointTargetEvidence target_evidence;
    target_evidence.original_rows=1;
    target_evidence.checks.push_back({"target-point-validation",rg::JointCheckStatus::Failed,
        rg::JointEvidenceScope::AssembledGlobal,{}, {},"selected-target-point-unavailable"});
    rg::JointAtomPointValidation target_point;
    target_point.atom=0;
    target_point.component_convergence=rg::JointCheckStatus::Failed;
    target_point.parameter_validity=rg::JointCheckStatus::Passed;
    target_point.point_quality="Unavailable";
    target_point.reason="component-not-converged";
    target_evidence.point_atoms.push_back(target_point);
    component.target_evidence=target_evidence;
    result.components.push_back(component);
    result.target_evidence=target_evidence;
    result.target_evidence->original_rows=2;
    result.target_evidence->checks.front().scope=rg::JointEvidenceScope::AssembledGlobal;
    result.assembled_state=component.state;
    result.evidence.push_back({"global-width-calibration",rg::JointCheckStatus::Passed,
        rg::JointEvidenceScope::AssembledGlobal,0.6,2.4,
        "global-initial-stage-q50-k4; qualified-donors=1/1"});
    result.evidence.push_back({"qualified-initial-stage-donor-coverage",rg::JointCheckStatus::Passed,
        rg::JointEvidenceScope::AssembledGlobal,1.0,0.95,"output-only-qualified-initial-stage-widths"});
    return result;
}
rg::JointAnalysisResult QualifiedJointExample(bool with_halo)
{
    auto result=CurrentJointExample(with_halo);
    result.search_completed=true;
    result.runtime_convergence=rg::JointCheckStatus::Passed;
    result.target_runtime_convergence=rg::JointCheckStatus::Passed;
    result.components.front().search_completed=true;
    result.components.front().runtime_convergence=rg::JointCheckStatus::Passed;
    result.components.front().target_runtime_convergence=rg::JointCheckStatus::Passed;
    result.components.front().target_evidence->checks.front().status=rg::JointCheckStatus::Passed;
    result.components.front().target_evidence->checks.front().reason="selected-target-points-valid";
    auto & component_point=result.components.front().target_evidence->point_atoms.front();
    component_point.component_convergence=rg::JointCheckStatus::Passed;
    component_point.local_conditioning="Adequate";
    component_point.point_quality="Available";
    component_point.reason="numerically-converged-point";
    result.target_evidence=result.components.front().target_evidence;
    result.target_evidence->original_rows=2;
    result.target_evidence->checks.front().scope=rg::JointEvidenceScope::AssembledGlobal;
    return result;
}
rg::JointAnalysisResult SavedJointExample() { return CurrentJointExample(); }
}

TEST(DataObjectPersistenceTest, JointOnlyKeepsOriginalRowsAndNoAnnotationsOnFailure)
{
    const command_test::ScopedTempDir dir{"joint_diagnostics"};
    const auto path=dir.path()/"joint.sqlite";
    auto model=data_test::MakeModelWithBond();
    model->SelectAtoms([](const auto & atom){return atom.GetSerialID()==1;});
    auto & atom=*model->FindAtomPtr(1);
    atom.SetElement(Element::CARBON);
    atom.SetAtomID("CA");
    auto result=CurrentJointExample();
    result.joint_run_id="failed-run";
    result.metadata.geometry_sha256=rg::JointGeometrySha256(*model);
    result.metadata.selection_sha256=rg::JointSelectionSha256(*model);
    result.metadata.support_sha256=std::string(64,'d');
    result.metadata.grid_size={2,1,1};
    result.metadata.grid_spacing={1,1,1};
    result.row_ids={"0","1"};
    result.fitting_row_ids={"0"};
    result.original_observations={1.0000000000000002,-0.0};
    result.initialization.data_scope="contributor-local-sampling-may-read-outside-target-domain";
    auto & initial=result.initialization.atoms.emplace_back();
    initial.id="1";
    initial.role=rg::FittingRole::OutputTarget;
    initial.sample_count=1;
    auto editor=model->EditAnalysis();
    rg::LocalStageEstimate estimate;
    estimate.source.role=initial.role;
    editor.SetAtomInitialStageEstimate(atom,estimate);
    editor.SetJointResult(result);
    rg::DataRepository repository(path);
    EXPECT_THROW(repository.SaveJoint(*model,"fit"),std::invalid_argument);
    editor.SetAtomLocalSamplingEntries(atom,{{1.0,{.1,{.1,0,0},true}}});
    repository.SaveJoint(*model,"fit");
    EXPECT_EQ(repository.RecordKind("fit"),rg::DataRepository::Kind::Joint);
    for(const auto * table:{"model_atom","model_component","model_bond","model_rhbm_run"})
        EXPECT_EQ(data_test::CountRows(path,table),0);
    auto loaded=repository.LoadModel("fit");
    EXPECT_TRUE(std::isnan(loaded->GetStandardAverageQScore()));
    EXPECT_TRUE(std::isnan(loaded->GetReferenceHeight()));
    EXPECT_TRUE(std::isnan(loaded->GetReferenceOffset()));
    EXPECT_TRUE(std::isnan(loaded->FindAtomPtr(1)->GetStandardQScore()));
    EXPECT_EQ(loaded->FindAtomPtr(1)->GetElement(),Element::UNK);
    EXPECT_TRUE(loaded->FindAtomPtr(1)->GetAtomID().empty());
    const auto & saved=*loaded->GetAnalysisView().GetJointResult();
    EXPECT_EQ(saved.joint_run_id,result.joint_run_id);
    ASSERT_EQ(saved.original_observations,result.original_observations);
    EXPECT_TRUE(std::signbit(saved.original_observations.back()));
    EXPECT_THROW(repository.SaveModel(*model,"fit"),std::invalid_argument);
    EXPECT_THROW(repository.SaveModel(*loaded,"copy"),std::invalid_argument);
    EXPECT_EQ(data_test::CountRows(path,"model_object","copy"),0);
    data_test::ExecuteSql(path,"CREATE TRIGGER corrupt_after_insert AFTER INSERT ON model_stage_result "
        "BEGIN UPDATE model_joint_observation SET values_f64le=zeroblob(16); END;");
    EXPECT_THROW(repository.SaveJoint(*model,"fit"),std::invalid_argument);
    data_test::ExecuteSql(path,"DROP TRIGGER corrupt_after_insert;");
    EXPECT_EQ(repository.LoadModel("fit")->GetAnalysisView().GetJointResult()->original_observations,
        result.original_observations);
    data_test::ExecuteSql(path,"INSERT INTO model_chain_map VALUES ('fit',1,0,'A');");
    EXPECT_THROW(repository.LoadModel("fit"),std::invalid_argument);
    data_test::ExecuteSql(path,"DELETE FROM model_chain_map WHERE key_tag='fit';");
    data_test::ExecuteSql(path,"UPDATE model_joint_geometry SET position_x=7 WHERE serial_id=1;");
    EXPECT_THROW(repository.LoadModel("fit"),std::invalid_argument);
    repository.SaveJoint(*model,"fit");
    data_test::ExecuteSql(path,"UPDATE model_joint_observation SET values_f64le=zeroblob(16);");
    EXPECT_THROW(repository.LoadModel("fit"),std::invalid_argument);
}

TEST(DataObjectPersistenceTest, JointCurrentSchemaV29RoundTripsUnqualifiedResult)
{
    namespace io=rg::joint_result_io;
    const auto result=CurrentJointExample();
    const auto encoded=io::Encode(result);
    const auto object=boost::json::parse(encoded).as_object();
    EXPECT_EQ(boost::json::value_to<int>(object.at("schema_version")),29);
    for(const auto key:{"fixed_halos","layout","legacy_global_rank_evidence","ranks"})
        EXPECT_FALSE(object.contains(key));
    EXPECT_FALSE(object.at("costs").as_object().contains("search_reference_seconds"));
    EXPECT_FALSE(object.contains("regular_certificate"));
    const auto & component=object.at("components").as_array().front().as_object();
    EXPECT_FALSE(component.contains("regular_certificate"));
    for(const auto key:{"reference_evaluations","legacy_global_rank_evidence","legacy_candidate_evidence","layout"})
        EXPECT_FALSE(component.contains(key));
    EXPECT_FALSE(component.at("state").as_object().contains("nuisance_amplitudes"));
    const auto decoded=io::Decode(encoded);
    EXPECT_EQ(decoded.parameterization_contract,rg::JointBufferExpansionParameterizationContract);
    EXPECT_EQ(decoded.runtime_convergence,rg::JointCheckStatus::Failed);
    ASSERT_TRUE(decoded.components.front().state);
    EXPECT_DOUBLE_EQ(decoded.components.front().state->ac.front(),2.123456789012345);
    ASSERT_TRUE(decoded.components.front().target_evidence);
    ASSERT_EQ(decoded.components.front().target_evidence->point_atoms.size(),1u);
    EXPECT_EQ(decoded.components.front().target_evidence->point_atoms.front().reason,"component-not-converged");
    const auto & target=component.at("target_evidence").as_object();
    for(const auto key:{"ranks","atoms","column_scales"}) EXPECT_FALSE(target.contains(key));
    ASSERT_TRUE(decoded.metadata.solver);
    EXPECT_EQ(decoded.metadata.solver->bcd_local_search,rg::BcdBoundedLocalSearchName);
}

TEST(DataObjectPersistenceTest, JointCurrentSchemaV29RejectsOtherVersionsAndRetiredFields)
{
    namespace io=rg::joint_result_io;
    const auto encoded=io::Encode(CurrentJointExample());
    const auto current=boost::json::parse(encoded).as_object();
    for(const int version:{2,3,18,19,20,21,22,23,24,25,26,27,28,99})
    {
        auto unsupported=current;
        unsupported["schema_version"]=version;
        EXPECT_THROW(io::Decode(boost::json::serialize(unsupported)),std::invalid_argument);
    }
    auto retired=current;
    retired["regular_certificate"]="not-run";
    EXPECT_THROW(io::Decode(boost::json::serialize(retired)),std::invalid_argument);
    retired=current;
    retired.at("components").as_array().front().as_object()["regular_certificate"]="not-run";
    EXPECT_THROW(io::Decode(boost::json::serialize(retired)),std::invalid_argument);
    retired=current;
    retired["layout"]=nullptr;
    EXPECT_THROW(io::Decode(boost::json::serialize(retired)),std::invalid_argument);
    retired=current;
    retired.at("components").as_array().front().as_object()["legacy_candidate_evidence"]=nullptr;
    EXPECT_THROW(io::Decode(boost::json::serialize(retired)),std::invalid_argument);
    retired=current;
    retired.at("target_evidence").as_object()["ranks"]=boost::json::array{};
    EXPECT_THROW(io::Decode(boost::json::serialize(retired)),std::invalid_argument);
}

TEST(DataObjectPersistenceTest, JointCurrentSchemaV29RejectsRetiredWidthCalibrationPolicy)
{
    namespace io=rg::joint_result_io;
    auto current=boost::json::parse(io::Encode(CurrentJointExample())).as_object();
    auto & evidence=current.at("evidence").as_array();
    const auto calibration=std::find_if(evidence.begin(),evidence.end(),[](const auto & item) {
        return item.as_object().at("name").as_string()=="global-width-calibration";
    });
    ASSERT_NE(calibration,evidence.end());
    calibration->as_object()["reason"]="global-initial-stage-p95-k4; qualified-donors=1/1";
    EXPECT_THROW(io::Decode(boost::json::serialize(current)),std::invalid_argument);
}

TEST(DataObjectPersistenceTest, JointCurrentSchemaV29UsesTauAndInitialStageKeys)
{
    namespace io=rg::joint_result_io;
    auto result=CurrentJointExample();
    rg::JointInitializationAtom atom;
    atom.id="1"; atom.role=rhbm_gem::FittingRole::OutputTarget; atom.original_tau=.5; atom.used_tau=.5;
    atom.initial_stage_qualification=rg::RHBMSolveQualification::Unqualified;
    atom.initial_stage_recovery=rg::RHBMFailedOnlyRecoveryDiagnostics{};
    atom.initial_stage_recovery->reason="native-retry-failed";
    result.initialization.atoms.push_back(atom);
    const auto current=boost::json::parse(io::Encode(result)).as_object();
    const auto & units=current.at("metadata").as_object().at("units").as_object();
    EXPECT_EQ(units.at("contract"),"joint-kernel-map-units-v2");
    EXPECT_EQ(units.at("tau"),"angstrom");
    EXPECT_FALSE(units.contains("B"));
    const auto decoded=io::Decode(boost::json::serialize(current));
    EXPECT_EQ(decoded.initialization.tau,result.initialization.tau);
    EXPECT_EQ(decoded.initialization.atoms.front().original_tau,atom.original_tau);
    EXPECT_EQ(decoded.initialization.atoms.front().used_tau,atom.used_tau);
    EXPECT_EQ(decoded.initialization.atoms.front().initial_stage_fit_qualified,atom.initial_stage_fit_qualified);
    EXPECT_EQ(decoded.initialization.atoms.front().initial_stage_qualification,atom.initial_stage_qualification);
    EXPECT_EQ(decoded.initialization.atoms.front().initial_stage_recovery,atom.initial_stage_recovery);
    EXPECT_EQ(decoded.assembled_state->tau,result.assembled_state->tau);
    EXPECT_EQ(decoded.assembled_state->log_tau,result.assembled_state->log_tau);
    EXPECT_EQ(decoded.assembled_state->eta_gradient,result.assembled_state->eta_gradient);

    for(const auto & keys:{std::array{"tau","b"},std::array{"log_tau","log_b"},
        std::array{"eta_gradient","width_gradient"}})
        for(bool assembled:{false,true}) for(bool replace:{false,true})
        {
            SCOPED_TRACE(keys[1]);
            auto invalid=current;
            auto & state=assembled ? invalid.at("assembled_state").as_object() :
                invalid.at("components").as_array().front().as_object().at("state").as_object();
            EXPECT_TRUE(state.contains(keys[0]));
            EXPECT_FALSE(state.contains(keys[1]));
            state[keys[1]]=state.at(keys[0]);
            if(replace) state.erase(keys[0]);
            EXPECT_THROW(io::Decode(boost::json::serialize(invalid)),std::invalid_argument);
        }
    for(const auto & keys:{std::array{"tau","b"},std::array{"original_tau","original_b"},
        std::array{"used_tau","used_b"},
        std::array{"initial_stage_fit_qualified","first_stage_fit_qualified"},
        std::array{"initial_stage_qualification","first_stage_qualification"},
        std::array{"initial_stage_recovery","first_stage_recovery"}})
        for(bool replace:{false,true})
        {
            SCOPED_TRACE(keys[1]);
            auto invalid=current;
            auto & initialization=invalid.at("initialization").as_object();
            auto & object=std::string_view(keys[0])=="tau" ? initialization :
                initialization.at("atoms").as_array().front().as_object();
            EXPECT_FALSE(object.contains(keys[1]));
            object.emplace(keys[1],boost::json::value(object.at(keys[0])));
            if(replace) object.erase(keys[0]);
            EXPECT_THROW(io::Decode(boost::json::serialize(invalid)),std::invalid_argument);
        }
    for(bool replace:{false,true})
    {
        auto invalid=current;
        auto & invalid_units=invalid.at("metadata").as_object().at("units").as_object();
        invalid_units["B"]="angstrom";
        if(replace) invalid_units.erase("tau");
        EXPECT_THROW(io::Decode(boost::json::serialize(invalid)),std::invalid_argument);
    }
    auto old_units=current;
    old_units.at("metadata").as_object().at("units").as_object()["contract"]="joint-kernel-map-units-v1";
    EXPECT_THROW(io::Decode(boost::json::serialize(old_units)),std::invalid_argument);
}

TEST(DataObjectPersistenceTest, JointCurrentSchemaV29RoundTripsQualifiedTargetWithoutHalo)
{
    namespace io=rg::joint_result_io;
    auto result=QualifiedJointExample(false);
    ASSERT_TRUE(rg::IsQualifiedJointAnalysisResult(result));
    const auto decoded=io::Decode(io::Encode(result));
    EXPECT_TRUE(rg::IsQualifiedJointAnalysisResult(decoded));
    EXPECT_FALSE(decoded.contributor_reconstruction);

    result.target_evidence->point_atoms.front().local_conditioning="Warning";
    auto & empty=result.contributor_reconstruction.emplace();
    empty.joint_run_id="direct-only";
    const auto direct=io::Decode(io::Encode(result));
    ASSERT_TRUE(direct.contributor_reconstruction);
    EXPECT_EQ(*direct.contributor_reconstruction,empty);
    EXPECT_FALSE(rg::HasUnavailableJointContributorReconstruction(direct));
}

TEST(DataObjectPersistenceTest, JointCurrentSchemaV29RoundTripsGeometryLocalHaloMedian)
{
    namespace io=rg::joint_result_io;
    auto result=QualifiedJointExample(true);
    rg::JointContributorReconstructionSnapshot snapshot;
    snapshot.joint_run_id="deterministic-run";
    result.joint_run_id=snapshot.joint_run_id;
    const auto parent=io::Decode(io::Encode(result));
    ASSERT_TRUE(rg::IsQualifiedJointAnalysisResult(parent));
    EXPECT_FALSE(parent.contributor_reconstruction);
    auto model=data_test::MakeModelWithBond();
    model->EditAnalysis().ApplyJointResult(parent,parent.joint_run_id);
    auto stage=boost::json::parse(rg::stage_result_io::Encode(*model));
    stage.at("atoms").as_array().front().at("joint").at("source").at("run")="different-run";
    EXPECT_THROW(rg::stage_result_io::Decode(*model,boost::json::serialize(stage)),std::invalid_argument);
    snapshot.qualified_donor_count=1;
    rg::JointContributorReplacement halo;
    halo.contributor_index=1;
    halo.atom_id="2";
    halo.role=rg::FittingRole::ExternalHalo;
    halo.rejection_reasons=rg::ExternalHaloReconstruction;
    halo.amplitude=2.123456789012345;
    halo.width=0.5;
    halo.charge=-0.3;
    halo.source=rg::ReconstructionSource::GeometryLocalFittingMedian;
    halo.donor_count=1;
    halo.joint_run_id=snapshot.joint_run_id;
    halo.donor_atom_ids={"1"};
    snapshot.replacements.push_back(halo);
    result.contributor_reconstruction=snapshot;
    const auto decoded=io::Decode(io::Encode(result));
    ASSERT_TRUE(decoded.contributor_reconstruction);
    ASSERT_EQ(decoded.contributor_reconstruction->replacements.size(),1u);
    EXPECT_EQ(decoded.contributor_reconstruction->replacements.front().source,
        rg::ReconstructionSource::GeometryLocalFittingMedian);
    EXPECT_EQ(decoded.contributor_reconstruction->replacements.front().donor_atom_ids,
        std::vector<std::string>{"1"});
    auto tampered=result;
    auto & stored=tampered.contributor_reconstruction->replacements.front();
    stored.amplitude+=0.01;
    EXPECT_THROW(io::Encode(tampered),std::invalid_argument);
    stored=halo;
    stored.role=rg::FittingRole::BufferTarget;
    EXPECT_THROW(io::Encode(tampered),std::invalid_argument);
    stored=halo;
    stored.joint_run_id="other-run";
    EXPECT_THROW(io::Encode(tampered),std::invalid_argument);
    stored=halo;
    stored.donor_atom_ids={"1","1"};
    EXPECT_THROW(io::Encode(tampered),std::invalid_argument);
    stored=halo;
    tampered.contributor_reconstruction->contract="geometry-local-fitting-median-v1";
    EXPECT_THROW(io::Encode(tampered),std::invalid_argument);
    tampered=result;
    tampered.contributor_reconstruction->donor_policy="unknown-donor-policy";
    EXPECT_THROW(io::Encode(tampered),std::invalid_argument);
    tampered=result;
    tampered.contributor_reconstruction->replacements.clear();
    EXPECT_THROW(io::Encode(tampered),std::invalid_argument);
    tampered=result;
    tampered.contributor_reconstruction->replacements.push_back(halo);
    EXPECT_THROW(io::Encode(tampered),std::invalid_argument);

    result.target_evidence->point_atoms.front().local_conditioning="Warning";
    result.evidence.push_back({std::string(rg::JointContributorReconstructionEvidenceName),
        rg::JointCheckStatus::Unavailable,rg::JointEvidenceScope::AssembledGlobal,{},{},
        std::string(rg::NoQualifiedReconstructionDonors)});
    auto & unavailable=*result.contributor_reconstruction;
    unavailable.qualified_donor_count=0;
    auto & entry=unavailable.replacements.front();
    entry.amplitude=entry.width=entry.charge=0.;
    entry.donor_count=0;
    entry.donor_atom_ids.clear();
    entry.source=rg::ReconstructionSource::Unavailable;
    const auto round_trip=io::Decode(io::Encode(result));
    EXPECT_TRUE(rg::IsQualifiedJointAnalysisResult(round_trip));
    EXPECT_TRUE(rg::HasUnavailableJointContributorReconstruction(round_trip));
    EXPECT_EQ(round_trip.contributor_reconstruction,result.contributor_reconstruction);

}

TEST(DataObjectPersistenceTest, JointCurrentSchemaV29PreservesUnavailableAndNullableDiagnostics)
{
    namespace io=rg::joint_result_io;
    auto unavailable=CurrentJointExample();
    unavailable.components.clear();
    unavailable.initialization.valid=false;
    unavailable.initialization.tau.clear();
    unavailable.initialization.reason="width-calibration-unavailable";
    unavailable.assembled_state.reset();
    unavailable.objective.reset();
    unavailable.runtime_convergence=rg::JointCheckStatus::Unavailable;
    unavailable.target_runtime_convergence=rg::JointCheckStatus::NotRun;
    unavailable.evidence.push_back({"global-width-calibration",rg::JointCheckStatus::Unavailable,
        rg::JointEvidenceScope::AssembledGlobal,{}, {},"calibration-unavailable:no-qualified-donors"});
    const auto decoded=io::Decode(io::Encode(unavailable));
    EXPECT_FALSE(decoded.initialization.valid);
    EXPECT_EQ(decoded.runtime_convergence,rg::JointCheckStatus::Unavailable);
    EXPECT_FALSE(decoded.objective);

    auto nullable=CurrentJointExample();
    rg::JointInitializationAtom nullable_atom;
    nullable_atom.id="1";
    nullable_atom.role=rg::FittingRole::OutputTarget;
    nullable.initialization.atoms.push_back(nullable_atom);
    nullable.components.front().state.reset();
    nullable.components.front().candidate_diagnostic=rg::JointCandidateDiagnostic{};
    nullable.assembled_state.reset();
    nullable.objective.reset();
    const auto encoded=io::Encode(nullable);
    const auto object=boost::json::parse(encoded).as_object();
    EXPECT_TRUE(object.at("objective").is_null());
    EXPECT_TRUE(object.at("components").as_array().front().as_object().at("candidate_diagnostic")
        .as_object().at("candidate_objective").is_null());
    const auto round_trip=io::Decode(encoded);
    EXPECT_TRUE(round_trip.components.front().candidate_diagnostic);
    EXPECT_FALSE(round_trip.components.front().candidate_diagnostic->candidate_objective);
    EXPECT_FALSE(round_trip.initialization.atoms.front().initial_stage_qualification);
    EXPECT_FALSE(round_trip.initialization.atoms.front().initial_stage_recovery);
}

TEST(DataObjectPersistenceTest, JointCurrentSchemaV29RejectsRetiredDiagnosticsAndOldTargetContract)
{
    namespace io=rg::joint_result_io;
    const auto current=boost::json::parse(io::Encode(CurrentJointExample())).as_object();
    EXPECT_FALSE(current.at("components").as_array().front().as_object().contains("parameter_stability"));
    const auto & point=current.at("target_evidence").at("point_atoms").as_array().front().as_object();
    EXPECT_FALSE(point.contains("parameter_stability"));
    EXPECT_FALSE(point.contains("parameter_stability_blocks"));
    auto retired=current;
    retired.at("components").as_array().front().as_object()["parameter_stability"]=nullptr;
    EXPECT_THROW(io::Decode(boost::json::serialize(retired)),std::invalid_argument);
    for(const auto key:{"parameter_stability","parameter_stability_blocks"})
    {
        retired=current;
        retired.at("target_evidence").at("point_atoms").as_array().front().as_object()[key]=nullptr;
        EXPECT_THROW(io::Decode(boost::json::serialize(retired)),std::invalid_argument);
    }
    retired=current;
    retired.at("target_evidence").as_object()["contract"]="target-point-validation-v1";
    EXPECT_THROW(io::Decode(boost::json::serialize(retired)),std::invalid_argument);
}

TEST(DataObjectPersistenceTest, JointResultsRoundTripCopyClearAndReplaceAtomically)
{
    const command_test::ScopedTempDir dir{"joint_persistence"};
    const auto path=dir.path()/"results.sqlite";
    rg::DataRepository repository{path}; auto model=data_test::MakeModelWithBond();
    const auto record=SavedJointExample(); model->EditAnalysis().ApplyJointResult(record,"imported-joint");
    model->EditAnalysis().ClearTransientFitStates();
    rg::ModelObject copied(*model);
    ASSERT_TRUE(copied.GetAnalysisView().GetJointResult());
    EXPECT_EQ(rg::joint_result_io::Encode(*copied.GetAnalysisView().GetJointResult()),rg::joint_result_io::Encode(record));
    copied.EditAnalysis().Clear(); EXPECT_FALSE(copied.GetAnalysisView().GetJointResult());
    repository.SaveModel(*model,"model"); auto loaded=repository.LoadModel("model");
    ASSERT_TRUE(loaded->GetAnalysisView().GetJointResult());
    EXPECT_EQ(rg::joint_result_io::Encode(*loaded->GetAnalysisView().GetJointResult()),rg::joint_result_io::Encode(record));
    auto invalid=record; invalid.available_row_mask.clear(); model->EditAnalysis().SetJointResult(invalid);
    model->SetPdbID("should-roll-back");
    EXPECT_THROW(repository.SaveModel(*model,"model"),std::invalid_argument);
    loaded=repository.LoadModel("model"); EXPECT_NE(loaded->GetPdbID(),"should-roll-back");
    EXPECT_EQ(rg::joint_result_io::Encode(*loaded->GetAnalysisView().GetJointResult()),rg::joint_result_io::Encode(record));
    model->EditAnalysis().ClearJointResult(); repository.SaveModel(*model,"model");
    EXPECT_FALSE(repository.LoadModel("model")->GetAnalysisView().GetJointResult());
    EXPECT_EQ(data_test::CountRows(path,"model_joint_result"),0);
    model->EditAnalysis().ApplyJointResult(record,"imported-joint"); repository.SaveModel(*model,"model");
    data_test::ExecuteSql(path,"DELETE FROM model_object WHERE key_tag='model';");
    EXPECT_EQ(data_test::CountRows(path,"model_joint_result"),0);
}

TEST(DataObjectPersistenceTest, JointSolverProvenanceRoundTripsAndMissingFieldIsRejected)
{
    namespace io=rg::joint_result_io;
    const auto bcd=SavedJointExample();
    const auto decoded=io::Decode(io::Encode(bcd));
    ASSERT_TRUE(decoded.metadata.solver);
    EXPECT_EQ(decoded.metadata.solver->search_method,"gauss-seidel-bcd");
    EXPECT_EQ(decoded.metadata.solver->bcd_core_atoms,12u);
    EXPECT_EQ(decoded.metadata.solver->bcd_local_search,"active-set-lm");
    EXPECT_EQ(decoded.metadata.solver->contract_version,"joint-solver-provenance-v6");
    EXPECT_EQ(decoded.metadata.solver->bcd_policy_version,"gauss-seidel-bcd-production-v3");

    auto old=boost::json::parse(io::Encode(bcd)).as_object();
    old.at("metadata").as_object().erase("solver");
    EXPECT_ANY_THROW(io::Decode(boost::json::serialize(old)));

    old=boost::json::parse(io::Encode(bcd)).as_object();
    old.at("metadata").as_object()["solver"]=nullptr;
    EXPECT_ANY_THROW(io::Decode(boost::json::serialize(old)));
    auto missing=bcd;
    missing.metadata.solver.reset();
    EXPECT_THROW(io::Encode(missing),std::invalid_argument);
}

TEST(DataObjectPersistenceTest, BcdFailureEvidenceAndSweepCountsRoundTrip)
{
    namespace io=rg::joint_result_io;
    auto result=SavedJointExample();
    result.components.front().evidence.push_back({"endpoint-trust",rg::JointCheckStatus::Failed,
        rg::JointEvidenceScope::ComponentLocal,{},{},"reference-disagreement"});
    const auto decoded=io::Decode(io::Encode(result));
    ASSERT_EQ(decoded.components.size(),1u);
    const auto & component=decoded.components.front();
    EXPECT_EQ(component.search_sweeps,120u);
    EXPECT_EQ(component.first_order_stationarity_sweep,107u);
    EXPECT_EQ(component.confirmed_stationarity_sweep,108u);
    EXPECT_EQ(component.endpoint_certification_sweep,108u);
    ASSERT_FALSE(component.evidence.empty());
    EXPECT_EQ(component.evidence.back().reason,"reference-disagreement");

    const command_test::ScopedTempDir dir{"joint_terminal_reasons"};
    rg::DataRepository repository{dir.path()/"reasons.sqlite"};
    auto model=data_test::MakeModelWithBond();
    for(const auto * reason:{"unobserved-full-parameters","invalid-initial-widths","block-invalid-partition",
        "resource-limit:bcd-preparation:size-overflow",
        "resource-limit:bcd-preparation:estimated-peak-exceeds-budget",
        "invalid-width-upper-bound","invalid-global-width-bound","bounded-initial-width-infeasible",
        "block-stationary","block-sweep-budget","block-recovery-sweep-budget",
        "block-recovery-exhausted","block-inner-invalid","block-cache-replay-failed",
        "block-objective-replay-failed","invalid-primary",
        "resource-limit:endpoint-verification:estimated-peak-exceeds-budget"})
    {
        SCOPED_TRACE(reason);
        auto terminal=result; terminal.components.front().stop_reason=reason;
        EXPECT_EQ(io::Decode(io::Encode(terminal)).components.front().stop_reason,reason);
        model->EditAnalysis().SetJointResult(terminal);
        repository.SaveModel(*model,"reason");
        const auto loaded=repository.LoadModel("reason");
        ASSERT_TRUE(loaded->GetAnalysisView().GetJointResult());
        EXPECT_EQ(loaded->GetAnalysisView().GetJointResult()->components.front().stop_reason,reason);
    }

    auto missing_sweeps=boost::json::parse(io::Encode(result)).as_object();
    auto & saved_component=missing_sweeps.at("components").as_array().front().as_object();
    for(const auto key:{"search_sweeps","first_order_stationarity_sweep",
        "confirmed_stationarity_sweep","endpoint_certification_sweep"}) saved_component.erase(key);
    EXPECT_ANY_THROW(io::Decode(boost::json::serialize(missing_sweeps)));
}

TEST(DataObjectPersistenceTest, CurrentBcdSolverProvenanceRoundTrips)
{
    namespace io=rg::joint_result_io;
    auto bcd=SavedJointExample();
    rg::JointSolverProvenance bcd_provenance{"gauss-seidel-bcd",12u,std::nullopt};
    bcd_provenance.contract_version=rg::JointSolverProvenanceContractVersion;
    bcd_provenance.sparse_backend="EIGEN";
    bcd_provenance.bcd_policy_version=rg::BcdPolicyContractVersion;
    bcd_provenance.bcd_maximum_sweeps=1000;
    bcd_provenance.bcd_order="forward";
    bcd_provenance.bcd_local_search="active-set-lm";
    bcd.metadata.solver=bcd_provenance;
    const auto bcd_json=io::Encode(bcd);
    const auto bcd_object=boost::json::parse(bcd_json).as_object();
    auto downgraded_schema=bcd_object;
    downgraded_schema["schema_version"]=7;
    EXPECT_ANY_THROW(io::Decode(boost::json::serialize(downgraded_schema)));
    EXPECT_EQ(bcd_object.at("metadata").as_object().at("solver").as_object()
        .at("bcd_local_search").as_string(),"active-set-lm");
    const auto bcd_decoded=io::Decode(bcd_json);
    ASSERT_TRUE(bcd_decoded.metadata.solver);
    EXPECT_EQ(bcd_decoded.metadata.solver->contract_version,rg::JointSolverProvenanceContractVersion);
    EXPECT_EQ(bcd_decoded.metadata.solver->sparse_backend,"EIGEN");
    EXPECT_EQ(bcd_decoded.metadata.solver->bcd_maximum_sweeps,1000u);
    EXPECT_EQ(bcd_decoded.metadata.solver->bcd_order,"forward");
    EXPECT_EQ(bcd_decoded.metadata.solver->bcd_local_search,"active-set-lm");

    auto bounded=bcd;
    bounded.metadata.solver->bcd_local_search="active-set-lm";
    const auto bounded_decoded=io::Decode(io::Encode(bounded));
    ASSERT_TRUE(bounded_decoded.metadata.solver);
    EXPECT_EQ(bounded_decoded.metadata.solver->bcd_local_search,"active-set-lm");

    auto retired_search=boost::json::parse(bcd_json).as_object();
    retired_search.at("metadata").as_object().at("solver").as_object()["bcd_local_search"]=
        "legacy-compact";
    EXPECT_THROW(io::Decode(boost::json::serialize(retired_search)),std::invalid_argument);
}

TEST(DataObjectPersistenceTest, MalformedCurrentSolverProvenanceIsRejected)
{
    namespace io=rg::joint_result_io;
    auto bcd=SavedJointExample();
    rg::JointSolverProvenance provenance{"gauss-seidel-bcd",12u,std::nullopt};
    provenance.contract_version=rg::JointSolverProvenanceContractVersion;
    provenance.sparse_backend="EIGEN";
    provenance.bcd_policy_version=rg::BcdPolicyContractVersion;
    provenance.bcd_maximum_sweeps=1000;
    provenance.bcd_order="forward";
    provenance.bcd_local_search="active-set-lm";
    bcd.metadata.solver=provenance;

    auto historical=boost::json::parse(io::Encode(bcd)).as_object();
    auto & old_policy=historical.at("metadata").as_object().at("solver").as_object();
    old_policy["bcd_policy_version"]="fixed-neighbor-production-v4";
    old_policy["bcd_maximum_sweeps"]=200;
    EXPECT_THROW(io::Decode(boost::json::serialize(historical)),std::invalid_argument);
    old_policy["bcd_maximum_sweeps"]=300;
    EXPECT_THROW(io::Decode(boost::json::serialize(historical)),std::invalid_argument);
    old_policy["bcd_policy_version"]="gauss-seidel-bcd-production-v3";
    EXPECT_THROW(io::Decode(boost::json::serialize(historical)),std::invalid_argument);
    old_policy["bcd_policy_version"]="gauss-seidel-bcd-production-v1";
    const auto archived=io::Decode(boost::json::serialize(historical));
    EXPECT_EQ(archived.metadata.solver->bcd_maximum_sweeps,300u);
    EXPECT_EQ(archived.metadata.solver->bcd_policy_version,"gauss-seidel-bcd-production-v1");
    old_policy["bcd_maximum_sweeps"]=500;
    EXPECT_THROW(io::Decode(boost::json::serialize(historical)),std::invalid_argument);
    old_policy["bcd_policy_version"]="gauss-seidel-bcd-production-v2";
    EXPECT_EQ(io::Decode(boost::json::serialize(historical)).metadata.solver->bcd_maximum_sweeps,500u);
    old_policy["bcd_maximum_sweeps"]=1000;
    EXPECT_THROW(io::Decode(boost::json::serialize(historical)),std::invalid_argument);

    auto malformed=boost::json::parse(io::Encode(bcd)).as_object();
    malformed.at("metadata").as_object().at("solver").as_object().erase("sparse_backend");
    EXPECT_THROW(io::Decode(boost::json::serialize(malformed)),std::invalid_argument);

    malformed=boost::json::parse(io::Encode(bcd)).as_object();
    malformed.at("metadata").as_object().at("solver").as_object()["sparse_backend"]="unsupported";
    EXPECT_THROW(io::Decode(boost::json::serialize(malformed)),std::invalid_argument);

    malformed=boost::json::parse(io::Encode(bcd)).as_object();
    malformed.at("metadata").as_object().at("solver").as_object()["search_method"]="unsupported";
    EXPECT_THROW(io::Decode(boost::json::serialize(malformed)),std::invalid_argument);

    malformed=boost::json::parse(io::Encode(bcd)).as_object();
    malformed.at("metadata").as_object().at("solver").as_object()["preconditioner"]="Identity";
    EXPECT_THROW(io::Decode(boost::json::serialize(malformed)),std::invalid_argument);

    malformed=boost::json::parse(io::Encode(bcd)).as_object();
    malformed.at("metadata").as_object().at("solver").as_object()["bcd_order"]="sideways";
    EXPECT_THROW(io::Decode(boost::json::serialize(malformed)),std::invalid_argument);
}

TEST(DataObjectPersistenceTest, BcdSolverProvenanceRejectsLegacyMixedAndIncompleteContracts)
{
    namespace io=rg::joint_result_io;
    const auto current=boost::json::parse(io::Encode(SavedJointExample())).as_object();
    const auto reject=[&](const auto & mutate) {
        auto document=current;
        mutate(document.at("metadata").as_object().at("solver").as_object());
        EXPECT_ANY_THROW(io::Decode(boost::json::serialize(document)));
    };
    for(const auto * method:{"fixed-neighbor","unknown"})
        reject([&](auto & solver) {solver["search_method"]=method;});
    for(const auto * version:{"joint-solver-provenance-v4","joint-solver-provenance-v5","unknown"})
        reject([&](auto & solver) {solver["contract_version"]=version;});
    for(const auto * policy:{"fixed-neighbor-production-v4","fixed-neighbor-production-v5","unknown"})
        reject([&](auto & solver) {solver["bcd_policy_version"]=policy;});
    for(const auto * key:{"fixed_neighbor_core_atoms","fixed_neighbor_policy_version",
        "fixed_neighbor_maximum_sweeps","fixed_neighbor_order","fixed_neighbor_local_search"})
    {
        SCOPED_TRACE(key);
        reject([&](auto & solver) {solver[key]=nullptr;}); // Mixed old/new keys.
    }
    reject([](auto & solver) {
        solver["search_method"]="fixed-neighbor";
        for(const auto * field:{"core_atoms","policy_version","maximum_sweeps","order","local_search"})
        {
            const auto value=solver.at(std::string("bcd_")+field);
            solver.erase(std::string("bcd_")+field);
            solver[std::string("fixed_neighbor_")+field]=value;
        }
    });
    for(const auto * key:{"search_method","contract_version","sparse_backend","bcd_core_atoms",
        "bcd_policy_version","bcd_maximum_sweeps","bcd_order","bcd_local_search"})
    {
        SCOPED_TRACE(key);
        reject([&](auto & solver) {solver.erase(key);});
        reject([&](auto & solver) {solver[key]=nullptr;});
    }
    for(const auto * key:{"bcd_core_atoms","bcd_maximum_sweeps"})
        for(const int value:{-1,0,1,200,301})
            reject([&](auto & solver) {solver[key]=value;});

    auto unsolved=SavedJointExample();
    unsolved.components.clear(); unsolved.search_completed=false;
    unsolved.assembled_state.reset(); unsolved.objective.reset();
    unsolved.runtime_convergence=rg::JointCheckStatus::Unavailable;
    unsolved.target_runtime_convergence=rg::JointCheckStatus::NotRun;
    unsolved.evidence.clear();
    EXPECT_NO_THROW(io::Decode(io::Encode(unsolved)));
    auto missing=boost::json::parse(io::Encode(unsolved)).as_object();
    missing.at("metadata").as_object()["solver"]=nullptr;
    EXPECT_ANY_THROW(io::Decode(boost::json::serialize(missing)));
}

TEST(DataObjectPersistenceTest, JointContributorSubsetRoundTripsAndRejectsForeignOrHydrogenIds)
{
    const command_test::ScopedTempDir dir{"joint_subset"};
    const auto path=dir.path()/"results.sqlite";
    std::vector<std::unique_ptr<rg::AtomObject>> atoms;
    for(int id=1;id<=4;++id)
    {
        auto atom=std::make_unique<rg::AtomObject>(); atom->SetSerialID(id);
        atom->SetElement(id==4 ? Element::HYDROGEN : Element::CARBON);
        atom->SetPosition(id==3 ? 12. : static_cast<double>(id),0,0);
        atoms.push_back(std::move(atom));
    }
    rg::ModelObject model(std::move(atoms));
    model.SelectAtoms([](const auto & atom){return atom.GetSerialID()==1;});
    const auto record=SavedJointExample(); model.EditAnalysis().ApplyJointResult(record,"imported-joint");
    rg::DataRepository repository{path};
    ASSERT_NO_THROW(repository.SaveModel(model,"subset"));
    auto loaded=repository.LoadModel("subset");
    ASSERT_EQ(loaded->GetAtomList().size(),4u);
    ASSERT_TRUE(loaded->GetAnalysisView().GetJointResult());
    EXPECT_EQ(rg::joint_result_io::Encode(*loaded->GetAnalysisView().GetJointResult()),rg::joint_result_io::Encode(record));
    for(const std::string id:{"999","4","1"})
    {
        auto invalid=record; invalid.atom_ids[1]=id;
        model.EditAnalysis().SetJointResult(invalid);
        EXPECT_THROW(repository.SaveModel(model,"subset"),std::invalid_argument);
        EXPECT_EQ(rg::joint_result_io::Encode(*repository.LoadModel("subset")->GetAnalysisView().GetJointResult()),rg::joint_result_io::Encode(record));
    }
    data_test::ExecuteSql(path,"UPDATE model_joint_result SET result_json=replace(result_json,'\"atom_ids\":[\"1\",\"2\"]','\"atom_ids\":[\"1\",\"4\"]');");
    EXPECT_THROW(repository.LoadModel("subset"),std::invalid_argument);
}

TEST(DataObjectPersistenceTest, JointCodecRejectsMalformedMappingsAndPreservesMissingValues)
{
    namespace io=rg::joint_result_io;
    auto record=SavedJointExample();
    auto invalid=record; invalid.components[0].atoms[0]=99;
    EXPECT_THROW(io::Encode(invalid),std::invalid_argument);
    auto json=boost::json::parse(io::Encode(record)).as_object();
    json["schema_version"]=99; EXPECT_THROW(io::Decode(boost::json::serialize(json)),std::invalid_argument);
    json["schema_version"]=3; json.erase("runtime_convergence");
    EXPECT_THROW(io::Decode(boost::json::serialize(json)),std::exception);
    record.components[0].state.reset(); record.assembled_state.reset(); record.objective.reset();
    record.runtime_convergence=rg::JointCheckStatus::Unavailable;
    record.available_row_mask={false,true};
    EXPECT_THROW(io::Encode(record),std::invalid_argument);
    record.available_row_mask={false,false};
    const auto decoded=io::Decode(io::Encode(record));
    EXPECT_FALSE(decoded.objective); EXPECT_FALSE(decoded.components[0].state);
    EXPECT_EQ(decoded.available_row_mask,record.available_row_mask);
}

TEST(DataObjectPersistenceTest, UncertifiedCandidateDiagnosticsRoundTrip)
{
    namespace io=rg::joint_result_io;
    auto record=SavedJointExample();
    auto & component=record.components.front();
    component.state.reset(); record.assembled_state.reset(); record.objective.reset();
    component.runtime_convergence=rg::JointCheckStatus::Unavailable;
    record.runtime_convergence=rg::JointCheckStatus::Unavailable;
    component.target_evidence.reset(); record.target_evidence.reset();
    rg::JointCandidateDiagnostic candidate;
    candidate.candidate_available=true;
    candidate.candidate_eta={-.7}; candidate.candidate_ac={999.125,-.3};
    candidate.candidate_objective=.0123; candidate.candidate_ac_kkt=.1;
    candidate.candidate_eta_gradient_inf_norm=.2; candidate.candidate_feasible=true;
    candidate.convergence_criteria_id="practical-v2";
    candidate.global_ac_kkt_threshold=1e-7; candidate.global_eta_gradient_threshold=1e-9;
    candidate.certification_status=rg::JointCheckStatus::Unavailable;
    candidate.endpoint_verification_status=rg::JointCheckStatus::Passed;
    candidate.numerical_qualification_status=rg::JointCheckStatus::Unavailable;
    candidate.verification_reason="endpoint-verified-but-unqualified";
    candidate.resource_limit_reason="resource-limit:qualification:budget-exceeded";
    component.candidate_diagnostic=candidate;

    const auto json=boost::json::parse(io::Encode(record));
    EXPECT_EQ(json.at("schema_version").as_int64(),29);
    const auto & saved_candidate=json.at("components").as_array()[0].at("candidate_diagnostic");
    EXPECT_EQ(saved_candidate.at("candidate_status").as_string(),"uncertified");
    EXPECT_EQ(saved_candidate.at("convergence_criteria_id").as_string(),"practical-v2");
    EXPECT_DOUBLE_EQ(saved_candidate.at("global_ac_kkt_threshold").as_double(),1e-7);
    EXPECT_DOUBLE_EQ(saved_candidate.at("global_eta_gradient_threshold").as_double(),1e-9);
    for(const auto & keys:{std::array{"candidate_eta_gradient_inf_norm","candidate_width_gradient_inf_norm"},
        std::array{"global_eta_gradient_threshold","global_width_gradient_threshold"}})
        for(bool replace:{false,true})
        {
            auto invalid=json.as_object();
            auto & diagnostic=invalid.at("components").as_array()[0]
                .as_object().at("candidate_diagnostic").as_object();
            EXPECT_FALSE(diagnostic.contains(keys[1]));
            diagnostic[keys[1]]=diagnostic.at(keys[0]);
            if(replace) diagnostic.erase(keys[0]);
            EXPECT_THROW(io::Decode(boost::json::serialize(invalid)),std::invalid_argument);
        }
    EXPECT_FALSE(saved_candidate.as_object().contains("confirmed_log_width_change_threshold"));
    EXPECT_FALSE(saved_candidate.as_object().contains("candidate_log_width_change_inf_norm"));
    const auto decoded=io::Decode(boost::json::serialize(json));
    ASSERT_TRUE(decoded.components.front().candidate_diagnostic);
    EXPECT_EQ(decoded.components.front().id,component.id);
    EXPECT_EQ(decoded.components.front().search_sweeps,component.search_sweeps);
    EXPECT_EQ(decoded.components.front().stop_reason,component.stop_reason);
    EXPECT_FALSE(decoded.components.front().state);
    EXPECT_EQ(decoded.components.front().runtime_convergence,rg::JointCheckStatus::Unavailable);
    EXPECT_EQ(decoded.metadata.model_sha256,record.metadata.model_sha256);
    ASSERT_TRUE(decoded.metadata.software);
    EXPECT_EQ(decoded.metadata.software->configuration_sha256,record.metadata.software->configuration_sha256);
    EXPECT_EQ(decoded.components.front().candidate_diagnostic->candidate_ac,candidate.candidate_ac);
    EXPECT_EQ(decoded.components.front().candidate_diagnostic->certification_status,rg::JointCheckStatus::Unavailable);
    EXPECT_EQ(decoded.components.front().candidate_diagnostic->endpoint_verification_status,rg::JointCheckStatus::Passed);
    EXPECT_EQ(decoded.components.front().candidate_diagnostic->numerical_qualification_status,rg::JointCheckStatus::Unavailable);
    EXPECT_EQ(decoded.components.front().candidate_diagnostic->convergence_criteria_id,"practical-v2");
    ASSERT_TRUE(decoded.components.front().candidate_diagnostic->global_ac_kkt_threshold);
    EXPECT_DOUBLE_EQ(*decoded.components.front().candidate_diagnostic->global_ac_kkt_threshold,1e-7);
    EXPECT_EQ(decoded.components.front().candidate_diagnostic->verification_reason,
        "endpoint-verified-but-unqualified");
    EXPECT_FALSE(decoded.components.front().target_evidence);

    auto strict_json=json.as_object();
    auto & strict_candidate=strict_json.at("components").as_array()[0]
        .as_object().at("candidate_diagnostic").as_object();
    strict_candidate["convergence_criteria_id"]="strict-v2";
    strict_candidate["global_ac_kkt_threshold"]=1e-10;
    strict_candidate["global_eta_gradient_threshold"]=1e-12;
    const auto strict_decoded=io::Decode(boost::json::serialize(strict_json));
    const auto strict_resaved=boost::json::parse(io::Encode(strict_decoded));
    const auto & strict_saved=strict_resaved.at("components").as_array()[0].at("candidate_diagnostic");
    EXPECT_EQ(strict_saved.at("convergence_criteria_id").as_string(),"strict-v2");
    EXPECT_DOUBLE_EQ(strict_saved.at("global_ac_kkt_threshold").as_double(),1e-10);
    EXPECT_DOUBLE_EQ(strict_saved.at("global_eta_gradient_threshold").as_double(),1e-12);

    auto removed_metric=json.as_object();
    removed_metric.at("components").as_array()[0].as_object().at("candidate_diagnostic").as_object()
        ["candidate_log_width_change_inf_norm"]=5e-7;
    EXPECT_THROW(io::Decode(boost::json::serialize(removed_metric)),std::invalid_argument);

    for(const auto policy_id:{"strict-v1","practical-v1","custom-v1"})
    {
        auto old_policy=json.as_object();
        old_policy.at("components").as_array()[0].as_object().at("candidate_diagnostic").as_object()
            ["convergence_criteria_id"]=policy_id;
        EXPECT_THROW(io::Decode(boost::json::serialize(old_policy)),std::invalid_argument);
    }
    auto old_threshold=json.as_object();
    old_threshold.at("components").as_array()[0].as_object().at("candidate_diagnostic").as_object()
        ["confirmed_log_width_change_threshold"]=1e-6;
    EXPECT_THROW(io::Decode(boost::json::serialize(old_threshold)),std::invalid_argument);

    auto missing_current_criteria=json.as_object();
    missing_current_criteria.at("components").as_array()[0].as_object()
        .at("candidate_diagnostic").as_object().erase("convergence_criteria_id");
    EXPECT_ANY_THROW(io::Decode(boost::json::serialize(missing_current_criteria)));
    for(const auto key:{"global_ac_kkt_threshold","global_eta_gradient_threshold"})
    {
        auto missing_threshold=json.as_object();
        missing_threshold.at("components").as_array()[0].as_object().at("candidate_diagnostic").as_object()
            .erase(key);
        EXPECT_ANY_THROW(io::Decode(boost::json::serialize(missing_threshold)));
    }
}

TEST(DataObjectPersistenceTest, CandidateDiagnosticsRejectInvalidOrUntrustedCheckpointParameters)
{
    namespace io=rg::joint_result_io;
    auto record=SavedJointExample();
    auto & component=record.components.front();
    component.candidate_diagnostic=rg::JointCandidateDiagnostic{};
    component.candidate_diagnostic->candidate_available=true;
    component.candidate_diagnostic->candidate_eta={-.7};
    component.candidate_diagnostic->candidate_ac={1,2};
    component.candidate_diagnostic->candidate_objective=.1;
    component.candidate_diagnostic->convergence_criteria_id="practical-v2";
    component.candidate_diagnostic->global_ac_kkt_threshold=1e-7;
    component.candidate_diagnostic->global_eta_gradient_threshold=1e-9;
    EXPECT_THROW(io::Encode(record),std::invalid_argument);

    component.state.reset(); record.assembled_state.reset(); record.objective.reset();
    component.candidate_diagnostic->candidate_eta={std::numeric_limits<double>::quiet_NaN(),-.5};
    component.candidate_diagnostic->candidate_ac={1,2,3,4};
    EXPECT_THROW(io::Encode(record),std::invalid_argument);

    component.candidate_diagnostic->candidate_available=false;
    component.candidate_diagnostic->candidate_eta.clear();
    component.candidate_diagnostic->candidate_ac.clear();
    component.candidate_diagnostic->candidate_objective.reset();
    EXPECT_NO_THROW(io::Encode(record));

    component.candidate_diagnostic->convergence_criteria_id="practical-v2";
    component.candidate_diagnostic->global_ac_kkt_threshold=std::numeric_limits<double>::infinity();
    component.candidate_diagnostic->global_eta_gradient_threshold=1e-9;
    EXPECT_THROW(io::Encode(record),std::invalid_argument);
}

TEST(DataObjectPersistenceTest, JointMetadataRejectsInvalidValuesAndOldDocumentsWithoutWrites)
{
    namespace io=rg::joint_result_io;
    const command_test::ScopedTempDir dir{"joint_metadata"};
    const auto path=dir.path()/"results.sqlite";
    rg::DataRepository repository{path}; auto model=data_test::MakeModelWithBond();
    const auto record=SavedJointExample(); model->EditAnalysis().ApplyJointResult(record,"imported-joint");
    repository.SaveModel(*model,"model");
    for(int variant=0;variant<6;++variant)
    {
        auto invalid=record;
        if(variant==0) invalid.metadata.map_sha256="not-a-hash";
        if(variant==1) invalid.metadata.map_normalization->divisor=0;
        if(variant==2) invalid.metadata.map_normalization->requested=false;
        if(variant==3) invalid.metadata.simulation=true;
        if(variant==4) invalid.metadata.map_normalization->applied=false;
        if(variant==5) invalid.metadata.software->build_sha256="";
        model->EditAnalysis().SetJointResult(invalid);
        EXPECT_THROW(repository.SaveModel(*model,"model"),std::invalid_argument);
        EXPECT_EQ(io::Encode(*repository.LoadModel("model")->GetAnalysisView().GetJointResult()),io::Encode(record));
    }
    auto malformed=boost::json::parse(io::Encode(record)).as_object();
    malformed.at("metadata").as_object().at("map_normalization").as_object()["divisor"]=0;
    EXPECT_THROW(io::Decode(boost::json::serialize(malformed)),std::invalid_argument);
    malformed=boost::json::parse(io::Encode(record)).as_object();
    malformed.at("metadata").as_object().erase("map_sha256");
    EXPECT_THROW(io::Decode(boost::json::serialize(malformed)),std::exception);
    auto old=boost::json::parse(io::Encode(record)).as_object(); old["schema_version"]=25;
    const auto old_text=boost::json::serialize(old);
    EXPECT_THROW(io::Decode(old_text),std::invalid_argument);
    data_test::ExecuteSql(path,"UPDATE model_joint_result SET result_json='"+old_text+"' WHERE key_tag='model';");
    std::ifstream before_file(path,std::ios::binary);
    const std::string before((std::istreambuf_iterator<char>(before_file)),{});
    EXPECT_THROW(repository.LoadModel("model"),std::invalid_argument);
    std::ifstream after_file(path,std::ios::binary);
    EXPECT_EQ(std::string((std::istreambuf_iterator<char>(after_file)),{}),before);
    auto wrong_units=boost::json::parse(io::Encode(record)).as_object();
    wrong_units.at("metadata").as_object().at("units").as_object()["tau"]="angstrom^2";
    EXPECT_THROW(io::Decode(boost::json::serialize(wrong_units)),std::invalid_argument);
}

TEST(DataObjectPersistenceTest, JointSelectionMetadataValidationAndRoles)
{
    namespace io=rg::joint_result_io;
    const command_test::ScopedTempDir dir{"joint_selection"};
    const auto path=dir.path()/"results.sqlite";
    rg::DataRepository repository{path}; auto model=data_test::MakeModelWithBond();
    const auto saved=SavedJointExample(); model->EditAnalysis().ApplyJointResult(saved,"imported-joint"); repository.SaveModel(*model,"model");
    for(int variant=0;variant<7;++variant)
    {
        auto bad=saved;
        if(variant==0) bad.selection_domain->output_indices={0,0};
        if(variant==1) bad.selection_domain->output_indices={1,0};
        if(variant==2) bad.selection_domain->output_indices={2};
        if(variant==3) bad.selection_domain->output_indices.clear();
        if(variant==4) bad.selection_domain->support_radius=3;
        if(variant==5) bad.selection_domain->contract="other";
        if(variant==6) bad.initialization.data_scope="unknown";
        model->EditAnalysis().SetJointResult(bad);
        EXPECT_THROW(repository.SaveModel(*model,"model"),std::invalid_argument);
        EXPECT_EQ(io::Encode(*repository.LoadModel("model")->GetAnalysisView().GetJointResult()),io::Encode(saved));
    }
    const auto loaded=repository.LoadModel("model");
    const auto & domain=loaded->GetAnalysisView().GetJointResult()->selection_domain;
    ASSERT_TRUE(domain);
    EXPECT_EQ(domain->RoleOf(0),rg::FittingRole::OutputTarget);
    EXPECT_EQ(domain->RoleOf(1),rg::FittingRole::ExternalHalo);
    auto raw=saved; raw.selection_domain.reset();
    EXPECT_THROW(io::Encode(raw),std::invalid_argument);
}

#include "support/JointPartialSelection.hpp"
#include "support/JointComponentChecks.hpp"
#include "data/detail/LocalPotentialEntry.hpp"
#include "data/detail/ModelAnalysisData.hpp"
TEST(DataObjectPersistenceTest, JointNeutralRoundTripPreservesCurrentJointAndStageResults)
{
    const command_test::ScopedTempDir dir{"joint_neutral_roundtrip"};
    auto fixture=joint_partial_test::Make("partial");
    rg::core::FitOptions options;
    options.quiet_mode=true;
    rg::core::RunPotentialFittingWorkflow(*fixture.map,*fixture.model,options);
    rg::DataRepository repository(dir.path()/"result.sqlite");
    repository.SaveModel(*fixture.model,"joint");
    auto loaded=repository.LoadModel("joint");
    ASSERT_TRUE(fixture.model->GetAnalysisView().GetJointResult());
    ASSERT_TRUE(loaded->GetAnalysisView().GetJointResult());
    EXPECT_EQ(rg::joint_result_io::Encode(*loaded->GetAnalysisView().GetJointResult()),
        rg::joint_result_io::Encode(*fixture.model->GetAnalysisView().GetJointResult()));
    EXPECT_EQ(rg::stage_result_io::Encode(*loaded),rg::stage_result_io::Encode(*fixture.model));

    loaded->EditAnalysis().ClearJointResult();
    repository.SaveModel(*loaded,"no-snapshot");
    const auto restored=repository.LoadModel("no-snapshot");
    EXPECT_EQ(rg::stage_result_io::Encode(*restored),rg::stage_result_io::Encode(*loaded));
    EXPECT_FALSE(restored->GetAnalysisView().GetJointResult());
    EXPECT_FALSE(data_test::HasTable(dir.path()/"result.sqlite","model_atom_local_potential"));
}

TEST(DataObjectPersistenceTest, RhbmStageRequiresExactJointSupportAndOnlyDerivedFields)
{
    auto f=joint_partial_test::Make("all");
    auto parent=*f.model;
    const auto problem=rg::core::BuildJointProblem(*f.map,*f.model);
    const auto fit=joint_component_test::matched::joint_component::FitBoundedJointComponentsForTesting(problem,f.tau,2.0);
    rg::core::FitOptions options;
    options.quiet_mode=true;
    rg::core::detail::JointPostprocessingMetrics metrics;
    rg::core::detail::CompletePotentialFittingWorkflow(*f.map,*f.model,problem,
        rg::core::CaptureJointAnalysisResult(fit),options,metrics);
    const auto & joint=*f.model->GetAnalysisView().GetJointResult();
    ASSERT_TRUE(joint.contributor_reconstruction);
    parent.EditAnalysis().ApplyJointResult(joint,joint.joint_run_id);
    EXPECT_NO_THROW(rg::stage_result_io::ValidateRhbmParent(*f.model,parent));

    const auto encoded=rg::stage_result_io::EncodeRhbm(*f.model);
    auto restored=parent;
    rg::stage_result_io::DecodeRhbm(restored,encoded);
    EXPECT_EQ(rg::stage_result_io::Encode(restored),rg::stage_result_io::Encode(*f.model));

    boost::json::parse_options parse;
    parse.numbers=boost::json::number_precision::precise;
    const auto document=boost::json::parse(encoded,{},parse);
    for(int variant=0;variant<7;++variant)
    {
        auto invalid=document;
        auto & atoms=invalid.at("atoms").as_array();
        auto & atom=atoms.front().as_object();
        auto & samples=atom.at("peeling").at("samples").as_array();
        ASSERT_GT(samples.size(),1u);
        if(variant==0) samples.front().as_object()["grid"]=0;
        if(variant==1) samples.front().at("original_row")=samples.back().at("original_row");
        if(variant==2) samples.front().at("squared_distance")=std::nextafter(
            samples.front().at("squared_distance").as_double(),0.);
        if(variant==3) samples.pop_back();
        if(variant==4) atom["raw"]=nullptr;
        if(variant==5) atom["post_joint_qscore"]=nullptr;
        if(variant==6) atoms.pop_back();
        auto copy=parent;
        EXPECT_THROW(rg::stage_result_io::DecodeRhbm(copy,boost::json::serialize(invalid)),std::invalid_argument) << variant;
    }
    rg::ModelAnalysisData::Of(parent).AtomLocalEntries().at(1)->SetSamplingEntries({{1.,{}}});
    EXPECT_THROW(rg::stage_result_io::ValidateRhbmParent(*f.model,parent),std::invalid_argument);
}

TEST(DataObjectPersistenceTest, StageResultJsonV13OnlyAcceptsCurrentRoundTrip)
{
    auto model=data_test::MakeModelWithBond();
    model->SelectAllAtoms();
    auto editor=model->EditAnalysis();
    editor.InitializeFromSelection();
    rg::LocalStageEstimate initial;
    initial.source.fixed_from_initial_stage=true;
    editor.SetAtomInitialStageEstimate(*model->FindAtomPtr(1),initial);
    const auto encoded=rg::stage_result_io::Encode(*model);
    EXPECT_EQ(boost::json::parse(encoded).at("version").as_int64(),13);

    auto restored=data_test::MakeModelWithBond();
    restored->SelectAllAtoms();
    restored->EditAnalysis().InitializeFromSelection();
    EXPECT_NO_THROW(rg::stage_result_io::Decode(*restored,encoded));
    EXPECT_EQ(rg::stage_result_io::Encode(*restored),encoded);
    EXPECT_TRUE(rg::AtomLocalPotentialView::For(*restored->FindAtomPtr(1))
        .GetInitialStageEstimate().source.fixed_from_initial_stage);

    for(const int version:{1,2,3,4,5,6,7,8,9,10,11,12,14})
    {
        auto old=boost::json::parse(encoded).as_object();
        old["version"]=version;
        auto rejected=data_test::MakeModelWithBond();
        rejected->SelectAllAtoms();
        rejected->EditAnalysis().InitializeFromSelection();
        EXPECT_THROW(rg::stage_result_io::Decode(*rejected,boost::json::serialize(old)),
            std::invalid_argument);
    }
    auto old_fields = boost::json::parse(encoded).as_object();
    old_fields.at("atoms").as_array().front().as_object()["second_native"] = nullptr;
    EXPECT_THROW(rg::stage_result_io::Decode(*restored, boost::json::serialize(old_fields)), std::invalid_argument);

    for(const auto & keys:{std::array{"initial","first"},std::array{"joint","second"},
        std::array{"initial_native","first_native"},
        std::array{"fixed_from_initial_stage","fixed_from_first_stage"}})
        for(bool replace:{false,true})
        {
            SCOPED_TRACE(keys[1]);
            auto invalid=boost::json::parse(encoded).as_object();
            auto & atom=invalid.at("atoms").as_array().front().as_object();
            auto & fields=std::string_view(keys[0])=="fixed_from_initial_stage" ?
                atom.at("initial").at("source").as_object() : atom;
            fields.emplace(keys[1],boost::json::value(fields.at(keys[0])));
            if(replace) fields.erase(keys[0]);
            EXPECT_THROW(rg::stage_result_io::Decode(*restored,boost::json::serialize(invalid)),std::invalid_argument);
        }

    auto old_method = boost::json::parse(encoded).as_object();
    old_method.at("atoms").as_array().front().at("joint").at("source").as_object()["method"] = 2;
    EXPECT_THROW(rg::stage_result_io::Decode(*restored, boost::json::serialize(old_method)), std::invalid_argument);
}

TEST(DataObjectPersistenceTest, CanonicalNativeDiagnosticsAndMissingStatesRoundTripExactly)
{
    const command_test::ScopedTempDir dir{"canonical_diagnostics"}; const auto path=dir.path()/"model.sqlite";
    auto model=data_test::MakeModelWithBond(); auto editor=model->EditAnalysis();
    rg::LocalGaussianResult result;
    result.alpha_r=.23;
    result.ols={rg::GaussianModel3D{2.123456789012345,.4,-.2},rg::GaussianModel3DUncertainty{.12,.13,.14}};
    result.mdpde={rg::GaussianModel3D{3.123456789012345,.5,-.3},rg::GaussianModel3DUncertainty{.21,.22,.23}};
    result.fit_result=rg::RHBMBetaEstimateResult{};
    auto & fit=*result.fit_result; fit.status=rg::RHBMEstimationStatus::MAX_ITERATIONS_REACHED;
    fit.sigma_square=.123456789012345; fit.diagnostics={17,.0001,.0002};
    fit.refinement=rg::RHBMEndpointRefinementDiagnostics{false,"rejected",12,25,"converged",.3,.2,.1,std::array<double,3>{.01,.02,.03},std::numeric_limits<double>::infinity(),false};
    editor.SetAtomInitialStageGaussianResult(*model->FindAtomPtr(1),result);
    const auto & unavailable_atom=*model->FindAtomPtr(2);
    editor.SetAtomInitialStageGaussianResult(unavailable_atom,result);
    auto unavailable=rg::AtomLocalPotentialView::For(unavailable_atom).GetInitialStageEstimate();
    unavailable.point.reset();
    unavailable.reason="native-unqualified";
    editor.SetAtomInitialStageEstimate(unavailable_atom,unavailable);
    editor.ClearTransientFitStates();
    rg::LocalStageEstimate missing; missing.source.method=rg::EstimateMethod::JointComponents;
    missing.source.run_id="no-snapshot"; missing.reason="initialization-failed"; missing.source.role=rg::FittingRole::ExternalHalo;
    editor.SetAtomJointStageEstimate(unavailable_atom,missing);
    model->SelectAllAtoms(); editor.RebuildAtomGroupsFromSelection();
    const auto group=model->GetAnalysisView().CollectAtomGroupKeys().front();
    editor.SetAtomGroupAlphaG(group,.87);
    rg::GroupParameterSummary summary; summary.status=rg::EvidenceStatus::Unavailable;
    summary.reason="insufficient-evidence"; summary.point_count=1; summary.excluded_count=1;
    summary.descriptive_mean=rg::GaussianModel3D{3.,.5,.1};
    editor.ApplyAtomGroupParameterSummary(group,summary);
    EXPECT_THROW(rg::stage_result_io::Encode(*model),std::invalid_argument);
    summary.point_count=0; summary.excluded_count=0;
    summary.descriptive_mean.reset(); summary.reason="no-eligible-post-joint-local-results";
    editor.ApplyAtomGroupParameterSummary(group,summary);
    const auto expected=rg::stage_result_io::Encode(*model);
    rg::DataRepository repo(path); repo.SaveModel(*model,"mixed"); const auto loaded=repo.LoadModel("mixed");
    EXPECT_EQ(rg::stage_result_io::Encode(*loaded),expected);
    const auto view=rg::AtomLocalPotentialView::For(*loaded->FindAtomPtr(1));
    EXPECT_EQ(view.GetInitialStageModel().ToVector(),result.mdpde.GetModel().ToVector());
    EXPECT_FALSE(view.HasJointStageModel());
    const auto actual=view.GetInitialStageGaussianResult();
    const auto unavailable_view=rg::AtomLocalPotentialView::For(*loaded->FindAtomPtr(2));
    EXPECT_FALSE(unavailable_view.HasInitialStageModel());
    EXPECT_THROW(unavailable_view.GetInitialStageModel(),std::runtime_error);
    EXPECT_EQ(unavailable_view.GetInitialStageOLS().ToVector(),result.ols.GetModel().ToVector());
    EXPECT_EQ(unavailable_view.GetInitialStageMDPDE().ToVector(),result.mdpde.GetModel().ToVector());
    EXPECT_FALSE(unavailable_view.HasJointStageModel());
    EXPECT_EQ(unavailable_view.GetJointStageEstimate().source.run_id,"no-snapshot");
    EXPECT_DOUBLE_EQ(loaded->GetAnalysisView().GetAtomAlphaG(group),.87);
    EXPECT_FALSE(actual.fit_result); ASSERT_TRUE(actual.diagnostics); EXPECT_EQ(actual.diagnostics->iterations.iterations,17);
    EXPECT_EQ(actual.diagnostics->refinement->relative_coordinate_difference,fit.refinement->relative_coordinate_difference);
    const auto document=boost::json::parse(expected).as_object(); EXPECT_EQ(document.at("version").as_int64(),13);
    EXPECT_FALSE(loaded->GetAnalysisView().GetJointResult());
}

TEST(DataObjectPersistenceTest, NativeInitialStageOutcomesRoundTripWithoutTransientFitState)
{
    const command_test::ScopedTempDir dir{"native_initial_outcomes"};
    rg::DataRepository repository(dir.path() / "native.sqlite");
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (int outcome = 0; outcome < 5; ++outcome)
    {
        SCOPED_TRACE(outcome);
        auto model = data_test::MakeModelWithBond();
        const auto & atom = *model->FindAtomPtr(1);
        auto editor = model->EditAnalysis();
        rg::LocalGaussianResult native;
        native.mdpde = {rg::GaussianModel3D{outcome == 3 ? nan : outcome == 4 ? inf : 2.,
            outcome == 2 ? 0. : .5, -.1}, rg::GaussianModel3DUncertainty{.1, .2, .3}};
        native.fit_result = rg::RHBMBetaEstimateResult{};
        native.fit_result->status = outcome == 0 ? rg::RHBMEstimationStatus::SUCCESS :
            rg::RHBMEstimationStatus::MAX_ITERATIONS_REACHED;
        native.fit_result->sigma_square = nan;
        native.fit_result->diagnostics = {7, inf, -inf};
        editor.SetAtomInitialStageGaussianResult(atom, native);
        if (outcome == 1)
        {
            auto unavailable = rg::AtomLocalPotentialView::For(atom).GetInitialStageEstimate();
            unavailable.point.reset();
            unavailable.reason = "native-unqualified";
            editor.SetAtomInitialStageEstimate(atom, unavailable);
        }
        const auto expected = rg::stage_result_io::Encode(*model);
        editor.ClearTransientFitStates();
        EXPECT_EQ(rg::stage_result_io::Encode(*model), expected);
        auto decoded = data_test::MakeModelWithBond();
        rg::stage_result_io::Decode(*decoded, expected);
        EXPECT_EQ(rg::stage_result_io::Encode(*decoded), expected);
        repository.SaveModel(*decoded, "native");
        const auto loaded = repository.LoadModel("native");
        EXPECT_EQ(rg::stage_result_io::Encode(*loaded), expected);
        const auto view = rg::AtomLocalPotentialView::For(*loaded->FindAtomPtr(1));
        EXPECT_EQ(view.HasInitialStageModel(), outcome == 0);
        const auto actual = view.GetInitialStageGaussianResult();
        EXPECT_FALSE(actual.fit_result);
        ASSERT_TRUE(actual.diagnostics);
        EXPECT_EQ(actual.diagnostics->status, native.fit_result->status);
        EXPECT_TRUE(std::isnan(actual.diagnostics->sigma_square));
        EXPECT_EQ(actual.diagnostics->iterations.squared_beta_change, inf);
        EXPECT_EQ(actual.diagnostics->iterations.relative_variance_change, -inf);
    }
}

#include "support/JointQScoreFixture.hpp"
TEST(DataObjectPersistenceTest, JointPeeledQScoresRoundTripAndRejectInconsistentEvidence)
{
    auto f=qscore_test::Make({{{0,0,0},{2,.6,.2}},{{3.5,0,0},{2,.6,.2},false},{{0,2,0},{2,.6,.3}}},true);
    f.model->EditAnalysis().ApplyPostJointQScoresBatch(f.results);
    const command_test::ScopedTempDir dir{"joint_qscore_roundtrip"};
    rg::DataRepository repository(dir.path()/"qscore.sqlite");
    repository.SaveModel(*f.model,"qscore");
    auto loaded=repository.LoadModel("qscore");
    const auto expected=rg::stage_result_io::Encode(*f.model);
    EXPECT_EQ(rg::stage_result_io::Encode(*loaded),expected);
    const auto & q=rg::AtomLocalPotentialView::For(*loaded->FindAtomPtr(1)).GetPostJointQScore();
    ASSERT_TRUE(q); ASSERT_TRUE(q->scores);
    EXPECT_EQ(q->source.run_id,"qscore-test-run");
    EXPECT_EQ(q->sample_count,f.results.front().second.sample_count);
    ASSERT_EQ(q->extra_halos.size(),1u);
    EXPECT_EQ(q->extra_halos.front().donor_atom_ids,std::vector<std::string>({"1","3"}));
    EXPECT_EQ(q->scores->standard,f.results.front().second.scores->standard);
    EXPECT_EQ(q->scores->joint,f.results.front().second.scores->joint);
    auto invalid=f.results;
    for (int variant=0;variant<9;++variant)
    {
        invalid=f.results;auto & result=invalid.front().second;
        if (variant==0) result.scores->standard=std::numeric_limits<double>::infinity();
        if (variant==1) result.source.run_id="stale-run";
        if (variant==2) result.sample_count=9;
        if (variant==3) result.reason="unavailable-with-scores";
        if (variant==4) result.scores->joint=1.001;
        if (variant==5) result.extra_halos.front().donor_atom_ids={"2"};
        if (variant==6) result.reference_height+=1;
        if (variant==7) result.status=rg::EvidenceStatus::Unavailable;
        if (variant==8) std::reverse(result.extra_halos.front().donor_atom_ids.begin(),result.extra_halos.front().donor_atom_ids.end());
        EXPECT_THROW(f.model->EditAnalysis().ApplyPostJointQScoresBatch(invalid),std::invalid_argument) << variant;
    }
    EXPECT_EQ(rg::stage_result_io::Encode(*f.model),expected);
    for (int variant=0;variant<5;++variant)
    {
        auto json=boost::json::parse(expected).as_object();
        auto & result=json.at("atoms").as_array().front().as_object().at("post_joint_qscore").as_object();
        if (variant==0) result["samples"]=9;
        if (variant==1) result["scores"]=boost::json::array{2.,0.};
        if (variant==2) result.at("source").as_object()["atom"]="2";
        if (variant==3) result.at("extra_halos").as_array().front().as_object()["donors"]=boost::json::array{"2"};
        if (variant==4) result["scores"]=nullptr;
        auto copy=*loaded;
        EXPECT_THROW(rg::stage_result_io::Decode(copy,boost::json::serialize(json)),std::invalid_argument) << variant;
    }
    auto zero=f.results;
    zero.front().second.scores=rg::PostJointQScoreValues{0.,0.};
    f.model->EditAnalysis().ApplyPostJointQScoresBatch(zero);
    repository.SaveModel(*f.model,"valid-zero");
    const auto zero_model=repository.LoadModel("valid-zero");
    const auto & zero_result=rg::AtomLocalPotentialView::For(*zero_model->FindAtomPtr(1)).GetPostJointQScore();
    ASSERT_TRUE(zero_result && zero_result->scores);
    EXPECT_EQ(zero_result->scores->standard,0.);
    EXPECT_TRUE(zero_result->reason.empty());
    f.model->SetReferenceHeight(0);
    f.Calculate();
    ASSERT_FALSE(f.results.front().second.scores);
    f.model->EditAnalysis().ApplyPostJointQScoresBatch(f.results);
    repository.SaveModel(*f.model,"unavailable");
    const auto unavailable=repository.LoadModel("unavailable");
    const auto & restored=rg::AtomLocalPotentialView::For(*unavailable->FindAtomPtr(1)).GetPostJointQScore();
    ASSERT_TRUE(restored);EXPECT_FALSE(restored->scores);
    EXPECT_EQ(restored->status,rg::EvidenceStatus::Unavailable);
    EXPECT_EQ(restored->reason,"standard:reference-zero-variance");
}

TEST(DataObjectPersistenceTest, JointPeeledQScoresInvalidateWithSourcesButSurviveSelection)
{
    auto f=qscore_test::Make();
    f.model->EditAnalysis().ApplyPostJointQScoresBatch(f.results);
    f.model->SelectAtoms([](const auto &){return false;});
    EXPECT_TRUE(rg::AtomLocalPotentialView::For(*f.model->FindAtomPtr(1)).GetPostJointQScore());
    f.model->SelectAllAtoms();
    f.model->SetReferenceOffset(f.model->GetReferenceOffset()+1);
    EXPECT_FALSE(rg::AtomLocalPotentialView::For(*f.model->FindAtomPtr(1)).GetPostJointQScore());
    f.Calculate();f.model->EditAnalysis().ApplyPostJointQScoresBatch(f.results);
    auto copy=*f.model;
    auto endpoint=rg::AtomLocalPotentialView::For(*copy.FindAtomPtr(1)).GetJointStageEstimate();
    endpoint.point=endpoint.point->WithOffset(.3);
    copy.EditAnalysis().SetAtomJointStageEstimate(*copy.FindAtomPtr(1),endpoint);
    EXPECT_FALSE(rg::AtomLocalPotentialView::For(*copy.FindAtomPtr(1)).GetPostJointQScore());
    auto hydrogen=*f.model;
    hydrogen.FindAtomPtr(1)->SetElement(Element::HYDROGEN);
    EXPECT_FALSE(hydrogen.GetAnalysisView().GetJointResult());
    EXPECT_FALSE(rg::AtomLocalPotentialView::For(*hydrogen.FindAtomPtr(1)).IsAvailable());
    auto identity=*f.model;
    auto * donor=identity.FindAtomPtr(1);
    EXPECT_NO_THROW(donor->SetSerialID(1));
    EXPECT_THROW(donor->SetSerialID(2),std::invalid_argument);
    EXPECT_EQ(identity.FindAtomPtr(1),donor);
    EXPECT_TRUE(rg::AtomLocalPotentialView::For(*donor).GetPostJointQScore());
    auto geometry=*f.model;
    geometry.FindAtomPtr(1)->SetPosition(.1,0,0);
    EXPECT_FALSE(rg::AtomLocalPotentialView::For(*geometry.FindAtomPtr(1)).IsAvailable());
    auto values=std::make_unique<double[]>(f.map->GetMapValueArraySize());
    std::fill_n(values.get(),f.map->GetMapValueArraySize(),0.);
    f.map->SetMapValueArray(std::move(values));
    EXPECT_FALSE(rg::AtomLocalPotentialView::For(*f.model->FindAtomPtr(1)).IsAvailable());
}

#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include <rhbm_gem/data/object/ChemicalComponentEntry.hpp>
#include <rhbm_gem/data/object/ModelAnalysisEditor.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>
#include "data/io/JointGeometry.hpp"
#include "data/io/file/CifFormat.hpp"
#include "support/CommandTestHelpers.hpp"
#include "support/DataObjectTestSupport.hpp"

namespace rg = rhbm_gem;

namespace {

struct ImportRegressionCase
{
    const char * name;
    std::filesystem::path path;
    std::function<void(rg::ModelObject &)> verify;
};

std::unique_ptr<rg::ModelObject> ReadConnectionModels(
    std::string_view atoms, std::string_view extra_connection)
{
    std::ifstream fixture{command_test::TestDataPath("test_model_auth_seq_alnum_struct_conn.cif")};
    std::stringstream input;
    for (std::string line; std::getline(fixture, line);)
    {
        if (line.starts_with("HETATM 1 ")) input << atoms;
        if (line.starts_with("HETATM ")) continue;
        input << line << '\n';
        if (line.starts_with("L1 covale ")) input << extra_connection;
    }
    return rg::CifFormat{}.ReadModel(input, "two_models.cif");
}

} // namespace

TEST(DataObjectImportRegressionTest, CifEdgeCaseMatrix)
{
    const command_test::ScopedTempDir temp_dir{ "data_runtime_mmcif_fixture" };
    const auto mmcif_path{
        data_test::CopyFixtureWithNewName(
            command_test::TestDataPath("test_model.cif"),
            temp_dir.path() / "test_model_runtime.mmcif") };

    const std::vector<ImportRegressionCase> cases{
        { "CifExtensionLoadsOneAtom",
            command_test::TestDataPath("test_model.cif"),
            [](rg::ModelObject & model)
            {
                EXPECT_EQ(model.GetNumberOfAtom(), 1);
            } },
        { "MmcifExtensionLoadsOneAtom",
            mmcif_path,
            [](rg::ModelObject & model)
            {
                EXPECT_EQ(model.GetNumberOfAtom(), 1);
            } },
        { "MissingModelNumberDefaultsSerialId",
            command_test::TestDataPath("test_model_missing_model_num.cif"),
            [](rg::ModelObject & model)
            {
                ASSERT_EQ(model.GetNumberOfAtom(), 1);
                EXPECT_EQ(model.GetAtomList().front()->GetSerialID(), 1);
            } },
        { "ModelTwoUsesSerialFallback",
            command_test::TestDataPath("test_model_model2_only.cif"),
            [](rg::ModelObject & model)
            {
                ASSERT_EQ(model.GetNumberOfAtom(), 1);
                EXPECT_EQ(model.GetAtomList().front()->GetSerialID(), 1);
            } },
        { "DoubleQuotedAtomIdPreserved",
            command_test::TestDataPath("test_model_atom_id_double_quote.cif"),
            [](rg::ModelObject & model)
            {
                ASSERT_EQ(model.GetNumberOfAtom(), 1);
                EXPECT_EQ(model.GetAtomList().front()->GetAtomID(), "CA A");
            } },
        { "LoopMultilineQuotedTokenPreserved",
            command_test::TestDataPath("test_model_loop_multiline.cif"),
            [](rg::ModelObject & model)
            {
                ASSERT_EQ(model.GetNumberOfAtom(), 1);
                EXPECT_EQ(model.GetAtomList().front()->GetAtomID(), "CA A");
            } },
        { "AuthOnlyColumnsPopulateFallbackFields",
            command_test::TestDataPath("test_model_auth_only.cif"),
            [](rg::ModelObject & model)
            {
                ASSERT_EQ(model.GetNumberOfAtom(), 1);
                EXPECT_EQ(model.GetAtomList().front()->GetComponentID(), "ALA");
                EXPECT_EQ(model.GetAtomList().front()->GetChainID(), "A");
                EXPECT_EQ(model.GetAtomList().front()->GetSequenceID(), 1);
            } },
        { "MissingNumericFieldsUseDefaults",
            command_test::TestDataPath("test_model_missing_numeric.cif"),
            [](rg::ModelObject & model)
            {
                ASSERT_EQ(model.GetNumberOfAtom(), 1);
                EXPECT_DOUBLE_EQ(model.GetAtomList().front()->GetOccupancy(), 1.0);
                EXPECT_DOUBLE_EQ(model.GetAtomList().front()->GetTemperature(), 0.0);
            } },
        { "DatabaseOrderKeepsEmdbIdentifier",
            command_test::TestDataPath("test_model_database_order.cif"),
            [](rg::ModelObject & model)
            {
                EXPECT_EQ(model.GetEmdID(), "EMD-1234");
            } },
        { "AltBIndicatorPreserved",
            command_test::TestDataPath("test_model_alt_b_only.cif"),
            [](rg::ModelObject & model)
            {
                ASSERT_EQ(model.GetNumberOfAtom(), 1);
                EXPECT_EQ(model.GetAtomList().front()->GetIndicator(), "B");
            } },
        { "InvalidSecondaryRangeDoesNotDropAtoms",
            command_test::TestDataPath("test_model_invalid_secondary_range.cif"),
            [](rg::ModelObject & model)
            {
                EXPECT_EQ(model.GetNumberOfAtom(), 1);
            } },
        { "StructConnImportBuildsBondAndBondKeySystem",
            command_test::TestDataPath("test_model_auth_seq_alnum_struct_conn.cif"),
            [](rg::ModelObject & model)
            {
                ASSERT_EQ(model.GetNumberOfAtom(), 2);
                ASSERT_GE(model.GetNumberOfBond(), 1);
                EXPECT_NE(
                    model.FindBondID(model.GetBondList().front()->GetBondKey()),
                    "UNK");
            } },
        { "ModifiedPeptideFallbackBuildsObservedComponentBonds",
            command_test::TestDataPath("test_model_modified_peptide_fallback.cif"),
            [](rg::ModelObject & model)
            {
                ASSERT_EQ(model.GetNumberOfAtom(), 6);
                const auto * csx = model.FindChemicalComponentEntry(model.GetAtomList()[1]->GetComponentKey());
                ASSERT_NE(csx, nullptr);
                EXPECT_EQ(csx->GetComponentName(), "S-OXY CYSTEINE");
                EXPECT_EQ(csx->AtomEntries().size(), 4u);
                std::unordered_set<std::string> bond_id_set;
                for (const auto & bond : model.GetBondList())
                {
                    bond_id_set.insert(model.FindBondID(bond->GetBondKey()));
                }
                EXPECT_TRUE(bond_id_set.find("N_CA") != bond_id_set.end());
                EXPECT_TRUE(bond_id_set.find("CA_C") != bond_id_set.end());
                EXPECT_TRUE(bond_id_set.find("C_O") != bond_id_set.end());
                EXPECT_TRUE(bond_id_set.find("C_N") != bond_id_set.end());
                EXPECT_GE(model.GetNumberOfBond(), 5);
            } },
    };

    for (const auto & case_data : cases)
    {
        SCOPED_TRACE(case_data.name);
        auto model{ data_test::LoadFixtureModel(case_data.path) };
        case_data.verify(*model);
    }
}

TEST(DataObjectImportRegressionTest, CifScalarItemsKeepFirstValueAndDoNotLeakBetweenReads)
{
    rg::CifFormat reader;
    std::ifstream fixture{command_test::TestDataPath("test_model.cif")};
    std::string header;
    ASSERT_TRUE(std::getline(fixture, header));
    std::stringstream duplicate;
    duplicate << header << '\n'
              << "_em_3d_reconstruction.resolution\n;\n;\n"
              << "_refine.ls_d_res_high 1.75\n"
              << "_em_3d_reconstruction.resolution_method\n;First\nline\n;\n"
              << fixture.rdbuf();
    const auto model{reader.ReadModel(duplicate, "duplicate.cif")};
    EXPECT_DOUBLE_EQ(model->GetResolution(), 1.75);
    EXPECT_EQ(model->GetResolutionMethod(), "First\nline");
    EXPECT_EQ(model->GetNumberOfBond(), 0u);

    std::istringstream malformed{"_em_3d_reconstruction.resolution 9.9\n"};
    EXPECT_THROW(reader.ReadGeometry(malformed, "malformed.cif"), std::runtime_error);
    fixture.seekg(0);
    const auto fresh{reader.ReadModel(fixture, "test_model.cif")};
    EXPECT_DOUBLE_EQ(fresh->GetResolution(), 2.0);
    EXPECT_EQ(fresh->GetResolutionMethod(), "FSC");
}

TEST(DataObjectImportRegressionTest, CifResolutionPrefersScalarsAndRechecksBothRefineFieldsForIncompleteEm)
{
    const auto read = [](std::string_view fields) {
        std::stringstream input;
        input << "data_resolution\n" << fields
              << "#\nloop_\n_atom_site.label_atom_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n"
                 "_atom_site.Cartn_z\nCA 1 2 3\n#\n";
        return rg::CifFormat{}.ReadModel(input, "resolution.cif");
    };
    const auto complete = read(
        "_em_3d_reconstruction.resolution 2.0\n"
        "loop_\n_em_3d_reconstruction.resolution\n_em_3d_reconstruction.resolution_method\n"
        "3.0 ?\n3.1 FSC\n3.2 later\n#\n_refine.ls_d_res_high 1.25\n_refine.pdbx_refine_id XRAY\n");
    EXPECT_DOUBLE_EQ(complete->GetResolution(), 2.0);
    EXPECT_EQ(complete->GetResolutionMethod(), "FSC");

    const auto partial = read(
        "_em_3d_reconstruction.resolution 2.0\n_refine.pdbx_refine_id XRAY\n"
        "loop_\n_refine.ls_d_res_high\n_refine.pdbx_refine_id\n. first\n1.25 second\n1.5 third\n");
    EXPECT_DOUBLE_EQ(partial->GetResolution(), 1.25);
    EXPECT_EQ(partial->GetResolutionMethod(), "XRAY");
}

TEST(DataObjectImportRegressionTest, CifStructureRangesSkipMissingColumnsAndWarnOnInvalidSequences)
{
    std::istringstream input{
        "data_ranges\n_em_3d_reconstruction.resolution 2.0\n"
        "loop_\n_entity.type\n_entity.id\npolymer 1\n#\n"
        "loop_\n_struct_asym.entity_id\n_struct_asym.id\n1 A\n#\n"
        "loop_\n_struct_conf.id\n_struct_conf.conf_type_id\n_struct_conf.beg_label_seq_id\n"
        "missing HELX_P ?\n#\n"
        "loop_\n_struct_conf.id\n_struct_conf.conf_type_id\n_struct_conf.beg_label_asym_id\n"
        "_struct_conf.beg_label_seq_id\n_struct_conf.end_label_asym_id\n_struct_conf.end_label_seq_id\n"
        "h1 HELX_P A 1 A 2\n#\n"
        "loop_\n_struct_sheet_range.sheet_id\n_struct_sheet_range.id\n_struct_sheet_range.beg_label_asym_id\n"
        "_struct_sheet_range.beg_label_seq_id\n_struct_sheet_range.end_label_asym_id\n_struct_sheet_range.end_label_seq_id\n"
        "s 1 A 3 A 3\ns 2 A 4 A invalid\n#\n"
        "loop_\n_atom_site.label_atom_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n"
        "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
        "CA A 2 0 0 0\nCA A 3 5 0 0\nCA A 4 10 0 0\n#\n"};
    const auto level = Logger::GetLogLevel();
    Logger::SetLogLevel(LogLevel::Warning);
    testing::internal::CaptureStderr();
    std::unique_ptr<rg::ModelObject> model;
    EXPECT_NO_THROW(model = rg::CifFormat{}.ReadModel(input, "ranges.cif"));
    const auto warnings = testing::internal::GetCapturedStderr();
    Logger::SetLogLevel(level);
    EXPECT_EQ(warnings.find("invalid residue range in _struct_conf."), std::string::npos);
    EXPECT_NE(warnings.find("invalid residue range in _struct_sheet_range."), std::string::npos);
    ASSERT_NE(model, nullptr);
    EXPECT_EQ(model->GetChainIDListMap().at("1"), std::vector<std::string>{"A"});
    ASSERT_EQ(model->GetNumberOfAtom(), 3u);
    EXPECT_EQ(model->GetAtomList()[0]->GetStructure(), Structure::HELX_P);
    EXPECT_EQ(model->GetAtomList()[1]->GetStructure(), Structure::SHEET);
    EXPECT_EQ(model->GetAtomList()[2]->GetStructure(), Structure::FREE);
}

TEST(DataObjectImportRegressionTest, CifDefaultComponentsAccumulateDistinctAtomsInEitherOrder)
{
    for (const auto * pair : {"3 C CA ALA 3 0 0 0\n4 N N ALA 3 1.4 0 0\n",
                              "4 N N ALA 3 1.4 0 0\n3 C CA ALA 3 0 0 0\n"})
    {
        SCOPED_TRACE(pair);
        std::stringstream input;
        input << "data_components\nloop_\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n"
                 "_atom_site.label_comp_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n"
                 "_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
                 "1 C CA ALA 1 16 0 0\n2 O O GLY 2 8 0 0\n"
              << pair << "#\n";
        const auto model{rg::CifFormat{}.ReadModel(input, "components.cif")};
        ASSERT_EQ(model->GetNumberOfAtom(), 4u);
        EXPECT_EQ(model->GetComponentKeyList().size(), 2u);
        for (const auto & atom : model->GetAtomList())
        {
            const auto * component = model->FindChemicalComponentEntry(atom->GetComponentKey());
            ASSERT_NE(component, nullptr);
            EXPECT_EQ(component->GetComponentId(), atom->GetComponentID());
            ASSERT_EQ(component->AtomEntries().size(), atom->GetComponentID() == "ALA" ? 2u : 1u);
            const auto & entry = component->AtomEntries().at(atom->GetAtomKey());
            EXPECT_EQ(entry.atom_id, atom->GetAtomID());
            EXPECT_EQ(entry.element_type, atom->GetElement());
        }
        const auto * ala = model->FindChemicalComponentEntry(model->GetAtomList().front()->GetComponentKey());
        EXPECT_TRUE(ala->HasComponentBondEntry(static_cast<BondKey>(Link::N_CA)));
        input.clear();
        input.seekg(0);
        const auto geometry{rg::CifFormat{}.ReadGeometry(input, "components.cif")};
        EXPECT_EQ(rg::JointGeometrySha256(*geometry), rg::JointGeometrySha256(*model));
    }
}

TEST(DataObjectImportRegressionTest, CifRiboseHydrogensKeepDistinctKeysInEitherOrder)
{
    for (const std::string_view sites : {"2", "4", "24", "42"})
    {
        SCOPED_TRACE(sites);
        for (const bool explicit_atoms : {false, true})
        {
            SCOPED_TRACE(explicit_atoms);
            std::stringstream input;
            input << "data_ribose\n";
            if (explicit_atoms)
            {
                input << "loop_\n_chem_comp.id\n_chem_comp.name\n_chem_comp.type\n_chem_comp.formula\n"
                         "_chem_comp.formula_weight\n_chem_comp.mon_nstd_flag\nG GUANOSINE RNA ? ? n\n#\n"
                         "loop_\n_chem_comp_atom.comp_id\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n"
                         "_chem_comp_atom.pdbx_aromatic_flag\n_chem_comp_atom.pdbx_stereo_config\nG O4' O N N\n";
                for (const char site : sites) input << "G H" << site << "' H N N\n";
                input << "#\n";
            }
            input << "loop_\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n"
                     "_atom_site.label_comp_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n";
            for (const char site : sites) input << site << " H H" << site << "' G " << site << " 0 0\n";
            std::istringstream joint_input{input.str()};
            const auto model = rg::CifFormat{}.ReadModel(input, "ribose.cif");
            const auto geometry = rg::CifFormat{}.ReadGeometry(joint_input, "ribose.cif");
            EXPECT_EQ(rg::JointGeometrySha256(*geometry), rg::JointGeometrySha256(*model));
            const auto & atoms = model->GetAtomList();
            ASSERT_EQ(atoms.size(), sites.size());
            const auto * component = model->FindChemicalComponentEntry(atoms.front()->GetComponentKey());
            ASSERT_NE(component, nullptr);
            ASSERT_EQ(component->AtomEntries().size(), sites.size() + (explicit_atoms ? 1u : 0u));
            for (std::size_t i = 0; i < sites.size(); ++i)
            {
                const auto & atom = *atoms[i];
                EXPECT_EQ(atom.GetSerialID(), sites[i] - '0');
                EXPECT_EQ(atom.GetAtomID(), sites[i] == '2' ? "H2'" : "H4'");
                EXPECT_EQ(atom.GetSpot(), sites[i] == '2' ? Spot::H2p : Spot::H4p);
                EXPECT_EQ(atom.GetAtomKey(), sites[i] == '2' ? 32u : 34u);
                EXPECT_EQ(atom.GetElement(), Element::HYDROGEN);
                const auto & entry = component->AtomEntries().at(atom.GetAtomKey());
                EXPECT_EQ(entry.atom_id, atom.GetAtomID());
                EXPECT_EQ(entry.element_type, Element::HYDROGEN);
            }
        }
    }
}

TEST(DataObjectImportRegressionTest, CifRiboseBondsAndComponentAtomsSurviveRepeatedResidues)
{
    std::istringstream input{
        "data_bonds\nloop_\n_chem_comp.id\n_chem_comp.name\n_chem_comp.type\n_chem_comp.formula\n"
        "_chem_comp.formula_weight\n_chem_comp.mon_nstd_flag\nG GUANOSINE RNA ? ? n\n#\n"
        "loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n"
        "_chem_comp_bond.value_order\n_chem_comp_bond.pdbx_aromatic_flag\n_chem_comp_bond.pdbx_stereo_config\n"
        "G C2' H2' sing N N\nG C4' H4' sing N N\n#\n"
        "loop_\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n"
        "_atom_site.label_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
        "1 C C2' G 1 0 0 0\n2 C C4' G 1 4 0 0\n3 H H2' G 1 1 0 0\n4 H H4' G 1 5 0 0\n"
        "5 H H2' G 2 10 0 0\n6 H H4' A 3 16 0 0\n#\n"};
    std::istringstream joint_input{input.str()};
    const auto model = rg::CifFormat{}.ReadModel(input, "bonds.cif");
    const auto geometry = rg::CifFormat{}.ReadGeometry(joint_input, "bonds.cif");
    ASSERT_EQ(rg::JointGeometrySha256(*geometry), rg::JointGeometrySha256(*model));
    ASSERT_EQ(model->GetNumberOfAtom(), 6u);
    for (const auto & atom : geometry->GetAtomList())
        EXPECT_EQ(atom->GetElement() == Element::HYDROGEN, atom->GetSerialID() >= 3);
    const auto * guanosine = model->FindChemicalComponentEntry(model->GetAtomList()[4]->GetComponentKey());
    const auto * adenosine = model->FindChemicalComponentEntry(model->GetAtomList()[5]->GetComponentKey());
    ASSERT_NE(guanosine, nullptr);
    ASSERT_NE(adenosine, nullptr);
    EXPECT_EQ(guanosine->AtomEntries().size(), 4u);
    ASSERT_EQ(adenosine->AtomEntries().size(), 1u);
    EXPECT_EQ(adenosine->AtomEntries().at(34).atom_id, "H4'");
    ASSERT_EQ(model->GetNumberOfBond(), 2u);
    std::unordered_set<std::string> pairs;
    for (const auto & bond : model->GetBondList())
        pairs.insert(bond->GetAtomObject1()->GetAtomID() + "_" + bond->GetAtomObject2()->GetAtomID());
    EXPECT_EQ(pairs, (std::unordered_set<std::string>{"C2'_H2'", "C4'_H4'"}));
}

TEST(DataObjectImportRegressionTest, CifPartialDictionariesKeepExplicitAtomsAndInferObservedBonds)
{
    std::ifstream fixture{command_test::TestDataPath("test_model_modified_peptide_fallback.cif")};
    std::stringstream input;
    input << fixture.rdbuf()
          << "\nloop_\n_chem_comp_atom.comp_id\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n"
             "_chem_comp_atom.pdbx_aromatic_flag\n_chem_comp_atom.pdbx_stereo_config\nCSX CA C Y N\n#\n"
             "loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n"
             "_chem_comp_bond.value_order\n_chem_comp_bond.pdbx_aromatic_flag\n"
             "_chem_comp_bond.pdbx_stereo_config\nCSX C O doub N N\n#\n";
    const auto model{rg::CifFormat{}.ReadModel(input, "partial.cif")};
    ASSERT_EQ(model->GetNumberOfAtom(), 6u);
    const auto & ca = *model->GetAtomList()[2];
    const auto * csx = model->FindChemicalComponentEntry(ca.GetComponentKey());
    const auto * asp = model->FindChemicalComponentEntry(model->GetAtomList().front()->GetComponentKey());
    ASSERT_NE(csx, nullptr);
    ASSERT_NE(asp, nullptr);
    ASSERT_EQ(csx->AtomEntries().size(), 1u);
    EXPECT_TRUE(csx->AtomEntries().at(ca.GetAtomKey()).aromatic_atom_flag);
    EXPECT_TRUE(asp->AtomEntries().empty());
    EXPECT_FALSE(asp->HasComponentBondEntry(static_cast<BondKey>(Link::CA_CB)));
    EXPECT_EQ(csx->BondEntries().at(static_cast<BondKey>(Link::C_O)).bond_order, BondOrder::DOUBLE);
    EXPECT_EQ(csx->BondEntries().at(static_cast<BondKey>(Link::N_CA)).bond_order, BondOrder::UNK);
    EXPECT_EQ(model->GetNumberOfBond(), 5u);
}

TEST(DataObjectImportRegressionTest, CifFallsBackToLowestModelForAtomsAndConnections)
{
    const auto model{ReadConnectionModels(
        "HETATM 1 C X1 . LIG A 10A 0.0 0.0 0.0 1.0 0.0 7\n"
        "HETATM 2 C X2 . LIG A 10A 1.2 0.0 0.0 1.0 0.0 7\n"
        "HETATM 3 C X1 . LIG A 10A 0.0 0.0 0.0 1.0 0.0 2\n"
        "HETATM 4 C X2 . LIG A 10A 1.2 0.0 0.0 1.0 0.0 2\n", "")};
    ASSERT_EQ(model->GetNumberOfAtom(), 2u);
    EXPECT_NE(model->FindAtomPtr(3), nullptr);
    EXPECT_NE(model->FindAtomPtr(4), nullptr);
    EXPECT_EQ(model->GetNumberOfBond(), 1u);
}

TEST(DataObjectImportRegressionTest, CifDropsCrossModelBondsAndBondsInTheUnselectedModel)
{
    const auto model{ReadConnectionModels(
        "HETATM 1 C X1 . LIG A 10A 0.0 0.0 0.0 1.0 0.0 1\n"
        "HETATM 2 C X2 . LIG A 10A 1.2 0.0 0.0 1.0 0.0 2\n"
        "HETATM 3 C X3 . LIG A 10A 2.4 0.0 0.0 1.0 0.0 2\n",
        "L2 covale A LIG 10A X2 A LIG 10A X3 sing\n")};
    ASSERT_EQ(model->GetNumberOfAtom(), 1u);
    EXPECT_EQ(model->GetAtomList().front()->GetSerialID(), 1);
    EXPECT_EQ(model->GetNumberOfBond(), 0u);
    const auto * ligand = model->FindChemicalComponentEntry(model->GetAtomList().front()->GetComponentKey());
    ASSERT_NE(ligand, nullptr);
    EXPECT_EQ(ligand->AtomEntries().size(), 3u);
}

TEST(DataObjectImportRegressionTest, CifAlternateConformersUseCompleteResidueIdentity)
{
    const auto model{data_test::LoadFixtureModel(command_test::TestDataPath("test_model_altloc_identity.cif"))};
    std::vector<int> serials;
    for (const auto & atom : model->GetAtomList()) serials.push_back(atom->GetSerialID());
    const std::vector<int> expected{1, 3, 4, 6, 7, 8, 9, 10, 11, 13, 14, 15, 16};
    ASSERT_EQ(serials, expected);

    const auto & polymer{*model->FindAtomPtr(1)};
    EXPECT_EQ(polymer.GetIndicator(), "A");
    EXPECT_DOUBLE_EQ(polymer.GetAlternatePositions().at("B").at(0), 2.0);
    EXPECT_DOUBLE_EQ(polymer.GetAlternateOccupancies().at("B"), 0.5);
    EXPECT_DOUBLE_EQ(polymer.GetAlternateTemperatures().at("B"), 21.0);
    EXPECT_TRUE(model->FindAtomPtr(3)->GetAlternatePositions().empty());
    EXPECT_EQ(model->FindAtomPtr(4)->GetIndicator(), "B");

    const auto & water{*model->FindAtomPtr(6)};
    EXPECT_EQ(water.GetIndicator(), "A");
    EXPECT_DOUBLE_EQ(water.GetPosition().at(0), 31.0);
    EXPECT_DOUBLE_EQ(water.GetAlternatePositions().at("B").at(0), 30.0);
    EXPECT_EQ(model->FindAtomPtr(7)->GetChainID(), "AB");
    EXPECT_EQ(model->FindAtomPtr(9)->GetIndicator(), "B");

    const auto & ligand{*model->FindAtomPtr(11)};
    EXPECT_DOUBLE_EQ(ligand.GetAlternatePositions().at("B").at(0), 81.0);
    const auto * component = model->FindChemicalComponentEntry(ligand.GetComponentKey());
    ASSERT_NE(component, nullptr);
    ASSERT_EQ(component->AtomEntries().size(), 2u);
    EXPECT_EQ(component->AtomEntries().at(ligand.GetAtomKey()).atom_id, "C1");
    EXPECT_TRUE(model->FindAtomPtr(15)->GetAlternatePositions().empty());
    EXPECT_TRUE(model->FindAtomPtr(16)->GetAlternatePositions().empty());
}

TEST(DataObjectImportRegressionTest, JointGeometryKeepsOnlyCifCoordinatesAndHydrogenMask)
{
    for (const auto * name : {"test_model.cif", "test_model_auth_only.cif", "test_model_alt_b_only.cif",
                             "test_model_model2_only.cif", "test_model_loop_multiline.cif",
                             "test_model_auth_seq_alnum_struct_conn.cif", "test_model_altloc_identity.cif",
                             "test_model_atom_id_double_quote.cif", "test_model_database_order.cif",
                             "test_model_invalid_secondary_range.cif", "test_model_keyvalue_entity.cif",
                             "test_model_missing_model_num.cif", "test_model_missing_numeric.cif",
                             "test_model_modified_peptide_fallback.cif", "potential_analysis_multichain.cif"})
    {
        SCOPED_TRACE(name);
        const auto path = command_test::TestDataPath(name);
        const auto model = rg::ReadModel(path);
        const auto geometry = rg::ReadJointGeometry(path);
        ASSERT_EQ(rg::JointGeometrySha256(*geometry), rg::JointGeometrySha256(*model));
        EXPECT_EQ(geometry->GetNumberOfBond(), 0u);
        EXPECT_TRUE(geometry->GetComponentKeyList().empty());
        for (const auto & atom : geometry->GetAtomList())
        {
            EXPECT_TRUE(atom->GetAtomID().empty());
            EXPECT_TRUE(atom->GetComponentID().empty());
            EXPECT_TRUE(atom->GetIndicator().empty());
            EXPECT_TRUE(atom->GetAlternatePositions().empty());
            EXPECT_TRUE(atom->GetAlternateOccupancies().empty());
            EXPECT_TRUE(atom->GetAlternateTemperatures().empty());
            EXPECT_TRUE(atom->GetElement() == Element::UNK || atom->GetElement() == Element::HYDROGEN);
            EXPECT_FALSE(atom->GetSpecialAtomFlag());
            EXPECT_EQ(atom->GetChainID(), model->FindAtomPtr(atom->GetSerialID())->GetChainID());
        }
    }
    EXPECT_THROW(rg::ReadJointGeometry(command_test::TestDataPath("test_model_no_atoms.cif")), std::runtime_error);
}

TEST(DataObjectImportRegressionTest, JointCifRejectsIncompleteAtomSiteRows)
{
    const std::string header{"data_partial\nloop_\n_atom_site.label_atom_id\n_atom_site.Cartn_x\n"
                             "_atom_site.Cartn_y\n_atom_site.Cartn_z\n"};
    std::istringstream truncated{header + "CA 1 2 3\nCB 4 5\n#\n"};
    EXPECT_THROW(rg::CifFormat{}.ReadGeometry(truncated, "truncated.cif"), std::runtime_error);
    std::istringstream partial{truncated.str()};
    EXPECT_EQ(rg::CifFormat{}.ReadModel(partial, "truncated.cif")->GetNumberOfAtom(), 1u);
    std::istringstream duplicate{header + "_atom_site.id\n_atom_site.id\nCA 1 2 3 4\n#\n"};
    EXPECT_THROW(rg::CifFormat{}.ReadGeometry(duplicate, "duplicate.cif"), std::runtime_error);
}

TEST(DataObjectImportRegressionTest, CifReadersMatchSitesAcrossLoopsAndDistinguishMissingColumns)
{
    const command_test::ScopedTempDir dir{"cif_site_loops"};
    const auto path = dir.path() / "sites.cif";
    std::ofstream(path)
        << "data_sites\n_em_3d_reconstruction.resolution 2.0\n"
        << "loop_\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
        << "0 0 0\n#\n"  // Missing atom ID column, still counted for fallback serials.
        << "loop_\n_atom_site.label_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n"
        << "_atom_site.label_asym_id\n_atom_site.auth_asym_id\n_atom_site.label_seq_id\n"
        << "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.pdbx_PDB_model_num\n"
        << "CA A ALA A A 1 2 0 0 0\n"  // Model 1 takes precedence over model 0.
        << "CA B ALA A A 1 3 0 0 1\n"
        << "? . ALA . BB 2 4 0 0 1\n#\n"  // Present columns retain their missing-value tokens.
        << "loop_\n_atom_site.id\n_atom_site.Cartn_z\n_atom_site.Cartn_y\n_atom_site.Cartn_x\n"
        << "_atom_site.auth_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n"
        << "_atom_site.label_asym_id\n_atom_site.label_seq_id\n"
        << "8abc 0 0 5.25xyz CA A ALA A 1\n#\n"
        << "loop_\n_atom_site.auth_atom_id\n_atom_site.auth_asym_id\n"
        << "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\nN BB 9 0 0\n#\n";
    const auto model = rg::ReadModel(path);
    const auto geometry = rg::ReadJointGeometry(path);
    for (const auto * reader : {model.get(), geometry.get()})
    {
        const auto & atoms = reader->GetAtomList();
        ASSERT_EQ(atoms.size(), 3u);
        EXPECT_EQ(atoms[0]->GetSerialID(), 4);
        EXPECT_EQ(atoms[0]->GetChainID(), ".");
        EXPECT_EQ(atoms[1]->GetSerialID(), 8);
        EXPECT_DOUBLE_EQ(atoms[1]->GetPositionRef()[0], 5.25);
        EXPECT_EQ(atoms[2]->GetSerialID(), 6);
        EXPECT_EQ(atoms[2]->GetChainID(), "BB");
    }
    EXPECT_EQ(model->FindAtomPtr(8)->GetAlternatePositions().at("B")[0], 3.);
    EXPECT_TRUE(geometry->FindAtomPtr(8)->GetAlternatePositions().empty());
}

TEST(DataObjectImportRegressionTest, JointCifRetainsUnpairedAndPreferredConformersInSourceOrder)
{
    std::istringstream input{
        "data_altloc\nloop_\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n"
        "_atom_site.label_alt_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n"
        "_atom_site.label_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
        "_atom_site.pdbx_PDB_model_num\n"
        "1 H H A ALA A 1 1 0 0 7\n"
        "2 H H A ALA A 1 ? 0 0 2\n"
        "9 ? H B ALA A 1 3 0 0 2\n"  // No valid A in model 2. Do not infer H from the atom name.
        "? H H . ALA A 2 4 0 0 2\n"  // Fallback serial counts all source rows.
        "5 H H B ALA A 2 5 0 0 2\n"
        "6 H H A ALA A 2 6 0 0 2\n"
        "8 C CA B ALA A 3 8 0 0 2\n"
        "7 C CA C ALA A 3 7 0 0 2\n#\n"};
    const auto geometry = rg::CifFormat{}.ReadGeometry(input, "altloc.cif");
    std::vector<int> serials;
    for (const auto & atom : geometry->GetAtomList()) serials.push_back(atom->GetSerialID());
    ASSERT_EQ(serials, (std::vector<int>{9, 4, 6, 8}));
    EXPECT_EQ(geometry->FindAtomPtr(9)->GetElement(), Element::UNK);
    EXPECT_EQ(geometry->FindAtomPtr(4)->GetElement(), Element::HYDROGEN);
    EXPECT_EQ(geometry->FindAtomPtr(6)->GetPosition()[0], 6.);
}

TEST(DataObjectImportRegressionTest, JointCifRestoresExactConformersAndChecksMovedSource)
{
    const command_test::ScopedTempDir dir{"joint_cif_conformers"};
    const auto original = data_test::CopyFixtureWithNewName(
        command_test::TestDataPath("test_model_altloc_identity.cif"), dir.path() / "input.cif");
    rg::JointAnalysisResult snapshot;
    auto & metadata = snapshot.metadata;
    auto geometry = rg::ReadJointGeometry(original, &metadata);
    EXPECT_EQ(metadata.model_path, std::filesystem::absolute(original).string());
    ASSERT_EQ(geometry->GetNumberOfAtom(), 13u);
    geometry->SelectAtoms([](const auto & atom) { return atom.GetChainID() == "AA"; });
    std::vector<int> selected;
    for (const auto * atom : geometry->GetSelectedAtoms()) selected.push_back(atom->GetSerialID());
    ASSERT_EQ(selected, (std::vector<int>{3, 4, 6, 8, 9, 10, 15, 16}));
    metadata.geometry_sha256 = rg::JointGeometrySha256(*geometry);
    metadata.selection_sha256 = rg::JointSelectionSha256(*geometry);
    geometry->EditAnalysis().SetJointResult(std::move(snapshot));
    const auto moved = dir.path() / "moved.cif";
    std::filesystem::rename(original, moved);
    EXPECT_THROW(rg::ReadJointAnnotations(*geometry), std::invalid_argument);
    const auto annotated = rg::ReadJointAnnotations(*geometry, moved);
    ASSERT_EQ(rg::JointGeometrySha256(*annotated), rg::JointGeometrySha256(*geometry));
    EXPECT_EQ(rg::JointSelectionSha256(*annotated), rg::JointSelectionSha256(*geometry));
    EXPECT_EQ(geometry->FindAtomPtr(6)->GetPosition()[0], 31.);
    EXPECT_EQ(annotated->FindAtomPtr(6)->GetAlternatePositions().at("B")[0], 30.);
    EXPECT_DOUBLE_EQ(annotated->FindAtomPtr(6)->GetAlternateOccupancies().at("B"), 0.5);
    EXPECT_DOUBLE_EQ(annotated->FindAtomPtr(6)->GetAlternateTemperatures().at("B"), 24.);
    std::ofstream(moved, std::ios::app) << "# changed source\n";
    EXPECT_THROW(rg::ReadJointAnnotations(*geometry, moved), std::invalid_argument);
}

TEST(DataObjectImportRegressionTest, JointPdbPreservesSourceOrderAndDoesNotGuessMissingElements)
{
    const command_test::ScopedTempDir dir{"joint_geometry_pdb"};
    const auto path = dir.path() / "input.pdb";
    std::ofstream(path)
        << "HEADER    PDB TEST\nUNKNWN\n"
        << "ATOM      9  H   ALA A   2      17.443  20.335   1.213  1.00 10.00\n"
        << "HETATM    4  O   HOH B   9A     14.000  10.000   1.213  1.00 10.00      SEG1 O1-\n"
        << "ATOM      3  H   ALA A   2      17.443  20.335   1.413  1.00 10.00           H1+\n"
        << "ENDMDL\n"
        << "ATOM      2  CA  ALA A   2      17.443  20.335   1.213  1.00 10.00           C  \nEND\n";
    testing::internal::CaptureStderr();
    const auto model = rg::ReadModel(path);
    const auto errors = testing::internal::GetCapturedStderr();
    EXPECT_NE(errors.find("Failed to map header type: UNKNWN"), std::string::npos);
    EXPECT_EQ(errors.find("Failed to map header type: HEADER"), std::string::npos);
    testing::internal::CaptureStderr();
    const auto geometry = rg::ReadJointGeometry(path);
    EXPECT_EQ(testing::internal::GetCapturedStderr().find("UNKNWN"), std::string::npos);
    ASSERT_EQ(geometry->GetNumberOfAtom(), 3u);
    EXPECT_EQ(geometry->GetAtomList()[0]->GetSerialID(), 9);
    EXPECT_EQ(geometry->FindAtomPtr(3)->GetElement(), Element::HYDROGEN);
    EXPECT_EQ(geometry->FindAtomPtr(9)->GetElement(), Element::UNK);
    EXPECT_EQ(geometry->FindAtomPtr(4)->GetElement(), Element::UNK);
    EXPECT_FALSE(geometry->FindAtomPtr(4)->GetSpecialAtomFlag());
    EXPECT_TRUE(model->FindAtomPtr(4)->GetSpecialAtomFlag());
    EXPECT_EQ(model->FindAtomPtr(4)->GetElement(), Element::OXYGEN);
    EXPECT_EQ(model->FindAtomPtr(4)->GetComponentID(), "SEG1");
    EXPECT_EQ(model->FindAtomPtr(4)->GetSequenceID(), 9);
    EXPECT_EQ(model->FindAtomPtr(4)->GetChainID(), "B");
    EXPECT_EQ(geometry->FindAtomPtr(4)->GetChainID(), "B");
    const auto digest = rg::JointGeometrySha256(*geometry);
    EXPECT_EQ(digest, rg::JointGeometrySha256(*model));
    model->FindAtomPtr(4)->SetElement(Element::CARBON);
    model->FindAtomPtr(4)->SetAtomID("CA");
    EXPECT_EQ(digest, rg::JointGeometrySha256(*model));
    model->FindAtomPtr(4)->SetElement(Element::HYDROGEN);
    EXPECT_NE(digest, rg::JointGeometrySha256(*model));
    geometry->FindAtomPtr(9)->SetPosition(17.444, 20.335, 1.213);
    EXPECT_NE(digest, rg::JointGeometrySha256(*geometry));
}

TEST(DataObjectImportRegressionTest, PdbKeepsBothAlternatesInFirstNonemptySection)
{
    const command_test::ScopedTempDir dir{"pdb_sections"};
    const auto path = dir.path() / "models.pdb";
    std::ofstream(path)
        << "MODEL        8\r\nENDMDL\r\nMODEL        4\r\n"
        << "ATOM      7  CA BALA     2      17.443  20.335   1.213  0.60 10.00           C\r\n"
        << "ATOM      5  CA AALA     2      18.443  20.335   1.213  0.40 11.00           C\r\n"
        << "ENDMDL\r\nMODEL        1\r\n"
        << "ATOM      3  CA  GLY B   3      19.443  20.335   1.213\r\nENDMDL\r\n";
    const auto model = rg::ReadModel(path);
    const auto geometry = rg::ReadJointGeometry(path);
    ASSERT_EQ(model->GetNumberOfAtom(), 2u);
    ASSERT_EQ(rg::JointGeometrySha256(*model), rg::JointGeometrySha256(*geometry));
    EXPECT_EQ(model->GetResolution(), -1.);
    EXPECT_EQ(model->GetAtomList()[0]->GetSerialID(), 7);
    EXPECT_EQ(model->GetAtomList()[1]->GetSerialID(), 5);
    EXPECT_EQ(model->FindAtomPtr(7)->GetIndicator(), "B");
    EXPECT_EQ(model->FindAtomPtr(5)->GetIndicator(), "A");
    EXPECT_DOUBLE_EQ(model->FindAtomPtr(5)->GetOccupancy(), 0.4);
    EXPECT_DOUBLE_EQ(model->FindAtomPtr(5)->GetTemperature(), 11.);
    EXPECT_EQ(model->FindAtomPtr(7)->GetChainID(), " ");
    EXPECT_EQ(geometry->FindAtomPtr(7)->GetChainID(), " ");
    EXPECT_TRUE(geometry->FindAtomPtr(7)->GetIndicator().empty());
    EXPECT_TRUE(geometry->FindAtomPtr(7)->GetAtomID().empty());

    // Full import still validates records beyond the selected section.
    std::ofstream(path, std::ios::app) << "ATOM      1  CA  GLY\n";
    EXPECT_THROW(rg::ReadModel(path), std::runtime_error);
    EXPECT_EQ(rg::JointGeometrySha256(*rg::ReadJointGeometry(path)), rg::JointGeometrySha256(*geometry));
}

TEST(DataObjectImportRegressionTest, PdbAnnotationsStayWithinFixedWidthFields)
{
    const command_test::ScopedTempDir dir{"pdb_annotation_fields"};
    const auto path = dir.path() / "annotations.pdb";
    std::ofstream(path)
        << "ATOM      1  CA  ALA A  127     17.443  20.335   1.213  1.00100.00\n"
        << "ATOM      2  CA  ALA A          17.443  20.335   1.213      100.00\n"
        << "ATOM      3  CA  ALA A  -2A     17.443  20.335   1.213 -0.25            1234 C\n"
        << "ATOM      4  CA  ALA A   4      17.443  20.335   1.213  0.50-12.25\n"
        << "ATOM      5  CA  ALA A   5      17.443  20.335   1.213\n";
    const auto model = rg::ReadModel(path);
    const auto & atoms = model->GetAtomList();
    ASSERT_EQ(atoms.size(), 5u);
    EXPECT_EQ(rg::JointGeometrySha256(*model), rg::JointGeometrySha256(*rg::ReadJointGeometry(path)));
    EXPECT_EQ(atoms[0]->GetSequenceID(), 12); // The numeric insertion code is a separate column.
    EXPECT_DOUBLE_EQ(atoms[0]->GetOccupancy(), 1.);
    EXPECT_DOUBLE_EQ(atoms[0]->GetTemperature(), 100.);
    EXPECT_EQ(atoms[1]->GetSequenceID(), 0);
    EXPECT_DOUBLE_EQ(atoms[1]->GetOccupancy(), 0.);
    EXPECT_DOUBLE_EQ(atoms[1]->GetTemperature(), 100.);
    EXPECT_EQ(atoms[2]->GetSequenceID(), -2);
    EXPECT_DOUBLE_EQ(atoms[2]->GetOccupancy(), -0.25);
    EXPECT_DOUBLE_EQ(atoms[2]->GetTemperature(), 0.);
    EXPECT_EQ(atoms[2]->GetComponentID(), "1234");
    EXPECT_DOUBLE_EQ(atoms[3]->GetTemperature(), -12.25);
    EXPECT_DOUBLE_EQ(atoms[4]->GetOccupancy(), 0.);
    EXPECT_DOUBLE_EQ(atoms[4]->GetTemperature(), 0.);
}

TEST(DataObjectImportRegressionTest, PdbRejectsMissingFixedWidthFields)
{
    const command_test::ScopedTempDir dir{"missing_pdb_fields"};
    const auto path = dir.path() / "input.pdb";
    const std::string row = "ATOM      9 1HB  ALA A   2      17.443  20.335   1.213  1.00 10.00           C  ";
    for (const auto start : {6u, 30u, 38u, 46u})
    {
        const auto length = start == 6 ? 5u : 8u;
        std::ofstream(path) << std::string(row).replace(start, length, length, ' ') << '\n';
        EXPECT_THROW(rg::ReadModel(path), std::runtime_error);
        EXPECT_THROW(rg::ReadJointGeometry(path), std::runtime_error);
    }
}

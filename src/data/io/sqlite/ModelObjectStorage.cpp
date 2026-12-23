#include "core/estimator/joint_component/ContributorReconstruction.hpp"
#include "core/estimator/joint_component/Numerics.hpp"
#include "core/estimator/joint_component/OriginalJointGrid.hpp"
#include "core/estimator/joint_component/TargetEvidence.hpp"
#include "ModelObjectStorage.hpp"

#include "SQLiteWrapper.hpp"
#include "data/io/detail/JointResultJson.hpp"
#include "data/io/detail/PersistenceSchema.hpp"
#include "data/io/detail/StageResultJson.hpp"
#include "data/io/JointGeometry.hpp"
#include "data/detail/LocalPotentialEntry.hpp"
#include "data/detail/AtomClassifier.hpp"
#include "data/detail/ModelAnalysisData.hpp"
#include "data/detail/ModelObjectParts.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/BondObject.hpp>
#include <rhbm_gem/data/object/ChemicalComponentEntry.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/AtomKeySystem.hpp>
#include <rhbm_gem/utils/domain/BondKeySystem.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/ComponentKeySystem.hpp>
#include <rhbm_gem/utils/domain/ScopeTimer.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <boost/hash2/hash_append.hpp>
#include <boost/hash2/sha2.hpp>
#include <boost/endian/conversion.hpp>
#include <cmath>
#include <cstring>
#include <limits>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace rhbm_gem {

namespace {
using namespace std::literals;
using Kind = DataRepository::Kind;

inline constexpr std::string_view kCreateModelObjectTableSql = R"sql(
    CREATE TABLE IF NOT EXISTS model_object (
        key_tag TEXT PRIMARY KEY,
        pdb_id TEXT,
        emd_id TEXT,
        map_resolution DOUBLE,
        resolution_method TEXT,
        standard_average_qscore DOUBLE DEFAULT 0.0,
        reference_height DOUBLE DEFAULT 0.0,
        reference_offset DOUBLE DEFAULT 0.0,
        record_kind TEXT NOT NULL DEFAULT 'model' CHECK (record_kind IN ('model','joint','rhbm')),
        rhbm_run_id TEXT REFERENCES model_rhbm_run(rhbm_run_id),
        payload_sha256 TEXT
    )
)sql";

inline constexpr std::string_view kCreateModelChainMapTableSql = R"sql(
    CREATE TABLE IF NOT EXISTS model_chain_map (
        key_tag TEXT,
        entity_id TEXT,
        chain_ordinal INTEGER,
        chain_id TEXT,
        PRIMARY KEY (key_tag, entity_id, chain_ordinal),
        FOREIGN KEY(key_tag) REFERENCES model_object(key_tag) ON DELETE CASCADE
    )
)sql";

inline constexpr std::string_view kCreateModelComponentTableSql = R"sql(
    CREATE TABLE IF NOT EXISTS model_component (
        key_tag TEXT,
        component_key INTEGER,
        id TEXT,
        name TEXT,
        type TEXT,
        formula TEXT,
        molecular_weight DOUBLE,
        is_standard_monomer INTEGER,
        PRIMARY KEY (key_tag, component_key),
        FOREIGN KEY(key_tag) REFERENCES model_object(key_tag) ON DELETE CASCADE
    )
)sql";

inline constexpr std::string_view kCreateModelComponentAtomTableSql = R"sql(
    CREATE TABLE IF NOT EXISTS model_component_atom (
        key_tag TEXT,
        component_key INTEGER,
        atom_key INTEGER,
        atom_id TEXT,
        element_type INTEGER,
        aromatic_atom_flag INTEGER,
        stereo_config INTEGER,
        PRIMARY KEY (key_tag, component_key, atom_key),
        FOREIGN KEY(key_tag) REFERENCES model_object(key_tag) ON DELETE CASCADE
    )
)sql";

inline constexpr std::string_view kCreateModelComponentBondTableSql = R"sql(
    CREATE TABLE IF NOT EXISTS model_component_bond (
        key_tag TEXT,
        component_key INTEGER,
        bond_key INTEGER,
        bond_id TEXT,
        bond_type INTEGER,
        bond_order INTEGER,
        aromatic_atom_flag INTEGER,
        stereo_config INTEGER,
        PRIMARY KEY (key_tag, component_key, bond_key),
        FOREIGN KEY(key_tag) REFERENCES model_object(key_tag) ON DELETE CASCADE
    )
)sql";

inline constexpr std::string_view kCreateModelAtomTableSql = R"sql(
    CREATE TABLE IF NOT EXISTS model_atom (
        key_tag TEXT,
        serial_id INTEGER,
        sequence_id INTEGER,
        component_id TEXT,
        atom_id TEXT,
        chain_id TEXT,
        indicator TEXT,
        occupancy DOUBLE,
        temperature DOUBLE,
        element INTEGER,
        structure INTEGER,
        is_special_atom INTEGER,
        is_selected INTEGER NOT NULL DEFAULT 0,
        position_x DOUBLE,
        position_y DOUBLE,
        position_z DOUBLE,
        component_key INTEGER,
        atom_key INTEGER,
        standard_qscore DOUBLE DEFAULT 0.0,
        source_ordinal INTEGER NOT NULL,
        residue INTEGER NOT NULL,
        PRIMARY KEY (key_tag, serial_id),
        FOREIGN KEY(key_tag) REFERENCES model_object(key_tag) ON DELETE CASCADE
    )
)sql";

inline constexpr std::string_view kCreateModelBondTableSql = R"sql(
    CREATE TABLE IF NOT EXISTS model_bond (
        key_tag TEXT,
        atom_serial_id_1 INTEGER,
        atom_serial_id_2 INTEGER,
        bond_key INTEGER,
        bond_type INTEGER,
        bond_order INTEGER,
        is_special_bond INTEGER,
        is_selected INTEGER NOT NULL DEFAULT 0,
        PRIMARY KEY (key_tag, atom_serial_id_1, atom_serial_id_2),
        FOREIGN KEY(key_tag) REFERENCES model_object(key_tag) ON DELETE CASCADE
    )
)sql";

inline constexpr std::string_view kCreateJointResultTableSql = R"sql(
    CREATE TABLE IF NOT EXISTS model_joint_result (
        key_tag TEXT PRIMARY KEY,
        result_json TEXT NOT NULL,
        FOREIGN KEY(key_tag) REFERENCES model_object(key_tag) ON DELETE CASCADE
    )
)sql";
inline constexpr std::string_view kCreateGeometrySql = R"sql(
    CREATE TABLE model_joint_geometry (
        key_tag TEXT NOT NULL REFERENCES model_object(key_tag) ON DELETE CASCADE,
        ordinal INTEGER NOT NULL,
        serial_id INTEGER NOT NULL,
        position_x REAL NOT NULL, position_y REAL NOT NULL, position_z REAL NOT NULL,
        is_hydrogen INTEGER NOT NULL CHECK (is_hydrogen IN (0,1)),
        is_selected INTEGER NOT NULL CHECK (is_selected IN (0,1)),
        PRIMARY KEY (key_tag, ordinal),
        UNIQUE (key_tag, serial_id)
    )
)sql";
inline constexpr std::string_view kCreateObservationSql = R"sql(
    CREATE TABLE model_joint_observation (
        key_tag TEXT NOT NULL REFERENCES model_object(key_tag) ON DELETE CASCADE,
        first_row INTEGER NOT NULL,
        values_f64le BLOB NOT NULL,
        PRIMARY KEY (key_tag, first_row)
    )
)sql";
// A failed attempt must survive independently of the last published result.
inline constexpr std::string_view kCreateRhbmRunSql = R"sql(
    CREATE TABLE model_rhbm_run (
        rhbm_run_id TEXT PRIMARY KEY NOT NULL,
        key_tag TEXT NOT NULL,
        parent_joint_run_id TEXT NOT NULL,
        source_sha256 TEXT NOT NULL,
        version INTEGER NOT NULL,
        status TEXT NOT NULL CHECK (status IN ('completed','unavailable')),
        reason TEXT NOT NULL,
        reconstruction_json TEXT NOT NULL
    )
)sql";

inline constexpr std::array<std::string_view, 7> kCreateModelTableSqlList{
    kCreateModelObjectTableSql,
    kCreateModelChainMapTableSql,
    kCreateModelComponentTableSql,
    kCreateModelComponentAtomTableSql,
    kCreateModelComponentBondTableSql,
    kCreateModelAtomTableSql,
    kCreateModelBondTableSql
};

inline constexpr auto kInsertModelObjectSql = R"sql(
    INSERT INTO model_object (
        key_tag, pdb_id, emd_id, map_resolution, resolution_method,
        standard_average_qscore, reference_height, reference_offset
    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?)
)sql"sv;

inline constexpr auto kInsertModelChainMapSql = R"sql(
    INSERT OR REPLACE INTO model_chain_map (
        key_tag, entity_id, chain_ordinal, chain_id
    ) VALUES (?, ?, ?, ?)
)sql"sv;

inline constexpr auto kInsertModelComponentSql = R"sql(
    INSERT OR REPLACE INTO model_component (
        key_tag, component_key, id, name, type, formula,
        molecular_weight, is_standard_monomer
    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?)
)sql"sv;

inline constexpr auto kInsertModelComponentAtomSql = R"sql(
    INSERT OR REPLACE INTO model_component_atom (
        key_tag, component_key, atom_key, atom_id,
        element_type, aromatic_atom_flag, stereo_config
    ) VALUES (?, ?, ?, ?, ?, ?, ?)
)sql"sv;

inline constexpr auto kInsertModelComponentBondSql = R"sql(
    INSERT OR REPLACE INTO model_component_bond (
        key_tag, component_key, bond_key, bond_id,
        bond_type, bond_order, aromatic_atom_flag, stereo_config
    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?)
)sql"sv;

inline constexpr auto kInsertModelAtomSql = R"sql(
    INSERT OR REPLACE INTO model_atom (
        key_tag, serial_id, sequence_id, component_id, atom_id, chain_id, indicator,
        occupancy, temperature, element, structure, is_special_atom,
        is_selected,
        position_x, position_y, position_z, component_key, atom_key,
        standard_qscore, source_ordinal, residue
    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
)sql"sv;

inline constexpr auto kInsertModelBondSql = R"sql(
    INSERT OR REPLACE INTO model_bond (
        key_tag, atom_serial_id_1, atom_serial_id_2,
        bond_key, bond_type, bond_order, is_special_bond, is_selected
    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?)
)sql"sv;

inline constexpr auto kSelectModelObjectSql = R"sql(
    SELECT key_tag, pdb_id, emd_id, map_resolution, resolution_method,
        standard_average_qscore, reference_height, reference_offset
    FROM model_object WHERE key_tag = ? LIMIT 1;
)sql"sv;

inline constexpr auto kSelectModelChainMapSql = R"sql(
    SELECT entity_id, chain_ordinal, chain_id
    FROM model_chain_map WHERE key_tag = ?
    ORDER BY entity_id, chain_ordinal;
)sql"sv;

inline constexpr auto kSelectModelComponentSql = R"sql(
    SELECT component_key, id, name, type, formula, molecular_weight, is_standard_monomer
    FROM model_component WHERE key_tag = ?
    ORDER BY component_key;
)sql"sv;

inline constexpr auto kSelectModelComponentAtomSql = R"sql(
    SELECT component_key, atom_key, atom_id, element_type, aromatic_atom_flag, stereo_config
    FROM model_component_atom WHERE key_tag = ?
    ORDER BY component_key, atom_key;
)sql"sv;

inline constexpr auto kSelectModelComponentBondSql = R"sql(
    SELECT component_key, bond_key, bond_id, bond_type, bond_order, aromatic_atom_flag, stereo_config
    FROM model_component_bond WHERE key_tag = ?
    ORDER BY component_key, bond_key;
)sql"sv;

inline constexpr auto kSelectModelAtomSql = R"sql(
    SELECT
        serial_id, sequence_id, component_id, atom_id, chain_id, indicator,
        occupancy, temperature, element, structure, is_special_atom,
        is_selected,
        position_x, position_y, position_z, component_key, atom_key,
        standard_qscore
)sql"sv;

inline constexpr auto kSelectModelBondSql = R"sql(
    SELECT atom_serial_id_1, atom_serial_id_2, bond_key, bond_type, bond_order,
        is_special_bond, is_selected
    FROM model_bond WHERE key_tag = ?
    ORDER BY atom_serial_id_1, atom_serial_id_2;
)sql"sv;

class SQLiteStatementBatch
{
    SQLiteWrapper & m_database;
    SQLiteWrapper::StatementGuard m_guard;

public:
    SQLiteStatementBatch(SQLiteWrapper & database, const std::string & sql) :
        m_database{ database },
        m_guard{ database }
    {
        m_database.Prepare(sql);
    }

    template <typename Binder>
    void Execute(Binder && binder)
    {
        std::forward<Binder>(binder)(m_database);
        m_database.StepOnce();
        m_database.Reset();
    }
};

void DeleteRecord(SQLiteWrapper & database, const std::string & key_tag, const std::string & kind)
{
    // All payload rows cascade. A different record kind must never be overwritten.
    database.Prepare("DELETE FROM model_object WHERE key_tag = ? AND record_kind = ?;");
    SQLiteWrapper::StatementGuard guard(database);
    database.Bind<std::string>(1, key_tag);
    database.Bind<std::string>(2, kind);
    database.StepOnce();
}

void SaveModelObjectRow(
    SQLiteWrapper & database,
    const ModelObject & model_obj,
    const std::string & key_tag)
{
    SQLiteStatementBatch batch{ database, std::string(kInsertModelObjectSql) };
    batch.Execute([&](SQLiteWrapper & statement_db)
    {
        statement_db.Bind<std::string>(1, key_tag);
        statement_db.Bind<std::string>(2, model_obj.GetPdbID());
        statement_db.Bind<std::string>(3, model_obj.GetEmdID());
        statement_db.Bind<double>(4, model_obj.GetResolution());
        statement_db.Bind<std::string>(5, model_obj.GetResolutionMethod());
        statement_db.Bind<double>(6, model_obj.GetStandardAverageQScore());
        statement_db.Bind<double>(7, model_obj.GetReferenceHeight());
        statement_db.Bind<double>(8, model_obj.GetReferenceOffset());
    });
}

void SaveChainMap(
    SQLiteWrapper & database,
    const ModelObject & model_obj,
    const std::string & key_tag)
{
    SQLiteStatementBatch batch{ database, std::string(kInsertModelChainMapSql) };
    for (const auto & chain_entry : model_obj.GetChainIDListMap())
    {
        const auto & entity_id{ chain_entry.first };
        const auto & chain_id_list{ chain_entry.second };
        for (size_t ordinal = 0; ordinal < chain_id_list.size(); ordinal++)
        {
            batch.Execute([&](SQLiteWrapper & statement_db)
            {
                statement_db.Bind<std::string>(1, key_tag);
                statement_db.Bind<std::string>(2, entity_id);
                statement_db.Bind<int>(3, static_cast<int>(ordinal));
                statement_db.Bind<std::string>(4, chain_id_list.at(ordinal));
            });
        }
    }
}

void SaveChemicalComponentEntryList(
    SQLiteWrapper & database,
    const ModelObject & model_obj,
    const std::string & key_tag)
{
    SQLiteStatementBatch batch{ database, std::string(kInsertModelComponentSql) };
    for (const auto component_key : model_obj.GetComponentKeyList())
    {
        const auto * component_entry{ model_obj.FindChemicalComponentEntry(component_key) };
        if (component_entry == nullptr) continue;
        batch.Execute([&](SQLiteWrapper & statement_db)
        {
            statement_db.Bind<std::string>(1, key_tag);
            statement_db.Bind<ComponentKey>(2, component_key);
            statement_db.Bind<std::string>(3, component_entry->GetComponentId());
            statement_db.Bind<std::string>(4, component_entry->GetComponentName());
            statement_db.Bind<std::string>(5, component_entry->GetComponentType());
            statement_db.Bind<std::string>(6, component_entry->GetComponentFormula());
            statement_db.Bind<double>(7, component_entry->GetComponentMolecularWeight());
            statement_db.Bind<int>(8, static_cast<int>(component_entry->IsStandardMonomer()));
        });
    }
}

void SaveComponentAtomEntryList(
    SQLiteWrapper & database,
    const ModelObject & model_obj,
    const std::string & key_tag)
{
    SQLiteStatementBatch batch{ database, std::string(kInsertModelComponentAtomSql) };
    for (const auto component_key : model_obj.GetComponentKeyList())
    {
        const auto * component_entry{ model_obj.FindChemicalComponentEntry(component_key) };
        if (component_entry == nullptr) continue;
        for (const auto & atom_map_entry : component_entry->AtomEntries())
        {
            const auto & atom_key{ atom_map_entry.first };
            const auto & atom_entry{ atom_map_entry.second };
            batch.Execute([&](SQLiteWrapper & statement_db)
            {
                statement_db.Bind<std::string>(1, key_tag);
                statement_db.Bind<ComponentKey>(2, component_key);
                statement_db.Bind<AtomKey>(3, atom_key);
                statement_db.Bind<std::string>(4, atom_entry.atom_id);
                statement_db.Bind<int>(5, static_cast<int>(atom_entry.element_type));
                statement_db.Bind<int>(6, static_cast<int>(atom_entry.aromatic_atom_flag));
                statement_db.Bind<int>(7, static_cast<int>(atom_entry.stereo_config));
            });
        }
    }
}

void SaveComponentBondEntryList(
    SQLiteWrapper & database,
    const ModelObject & model_obj,
    const std::string & key_tag)
{
    SQLiteStatementBatch batch{ database, std::string(kInsertModelComponentBondSql) };
    for (const auto component_key : model_obj.GetComponentKeyList())
    {
        const auto * component_entry{ model_obj.FindChemicalComponentEntry(component_key) };
        if (component_entry == nullptr) continue;
        for (const auto & bond_map_entry : component_entry->BondEntries())
        {
            const auto & bond_key{ bond_map_entry.first };
            const auto & bond_entry{ bond_map_entry.second };
            batch.Execute([&](SQLiteWrapper & statement_db)
            {
                statement_db.Bind<std::string>(1, key_tag);
                statement_db.Bind<ComponentKey>(2, component_key);
                statement_db.Bind<BondKey>(3, bond_key);
                statement_db.Bind<std::string>(4, bond_entry.bond_id);
                statement_db.Bind<int>(5, static_cast<int>(bond_entry.bond_type));
                statement_db.Bind<int>(6, static_cast<int>(bond_entry.bond_order));
                statement_db.Bind<int>(7, static_cast<int>(bond_entry.aromatic_atom_flag));
                statement_db.Bind<int>(8, static_cast<int>(bond_entry.stereo_config));
            });
        }
    }
}

void SaveAtomObjectList(
    SQLiteWrapper & database,
    const ModelObject & model_obj,
    const std::string & key_tag)
{
    SQLiteStatementBatch batch{ database, std::string(kInsertModelAtomSql) };
    int ordinal{};
    const std::unordered_set<const AtomObject *> selected_atoms{
        model_obj.GetSelectedAtoms().begin(), model_obj.GetSelectedAtoms().end() };
    for (const auto & atom_object : model_obj.GetAtomList())
    {
        batch.Execute([&](SQLiteWrapper & statement_db)
        {
            statement_db.Bind<std::string>(1, key_tag);
            statement_db.Bind<int>(2, atom_object->GetSerialID());
            statement_db.Bind<int>(3, atom_object->GetSequenceID());
            statement_db.Bind<std::string>(4, atom_object->GetComponentID());
            statement_db.Bind<std::string>(5, atom_object->GetAtomID());
            statement_db.Bind<std::string>(6, atom_object->GetChainID());
            statement_db.Bind<std::string>(7, atom_object->GetIndicator());
            statement_db.Bind<double>(8, atom_object->GetOccupancy());
            statement_db.Bind<double>(9, atom_object->GetTemperature());
            statement_db.Bind<int>(10, static_cast<int>(atom_object->GetElement()));
            statement_db.Bind<int>(11, static_cast<int>(atom_object->GetStructure()));
            statement_db.Bind<int>(12, static_cast<int>(atom_object->GetSpecialAtomFlag()));
            statement_db.Bind<int>(
                13, static_cast<int>(selected_atoms.contains(atom_object.get())));
            statement_db.Bind<double>(14, atom_object->GetPosition().at(0));
            statement_db.Bind<double>(15, atom_object->GetPosition().at(1));
            statement_db.Bind<double>(16, atom_object->GetPosition().at(2));
            statement_db.Bind<int>(17, static_cast<int>(atom_object->GetComponentKey()));
            statement_db.Bind<int>(18, static_cast<int>(atom_object->GetAtomKey()));
            // SQLite stores NaN as NULL.
            statement_db.Bind<double>(19, atom_object->GetStandardQScore());
            statement_db.Bind<int>(20, ordinal++);
            statement_db.Bind<int>(21, static_cast<int>(atom_object->GetResidue()));
        });
    }
}

void SaveBondObjectList(
    SQLiteWrapper & database,
    const ModelObject & model_obj,
    const std::string & key_tag)
{
    SQLiteStatementBatch batch{ database, std::string(kInsertModelBondSql) };
    const std::unordered_set<const BondObject *> selected_bonds{
        model_obj.GetSelectedBonds().begin(), model_obj.GetSelectedBonds().end() };
    for (const auto & bond_object : model_obj.GetBondList())
    {
        batch.Execute([&](SQLiteWrapper & statement_db)
        {
            statement_db.Bind<std::string>(1, key_tag);
            statement_db.Bind<int>(2, bond_object->GetAtomSerialID1());
            statement_db.Bind<int>(3, bond_object->GetAtomSerialID2());
            statement_db.Bind<int>(4, bond_object->GetBondKey());
            statement_db.Bind<int>(5, static_cast<int>(bond_object->GetBondType()));
            statement_db.Bind<int>(6, static_cast<int>(bond_object->GetBondOrder()));
            statement_db.Bind<int>(7, static_cast<int>(bond_object->GetSpecialBondFlag()));
            statement_db.Bind<int>(
                8, static_cast<int>(selected_bonds.contains(bond_object.get())));
        });
    }
}

void LoadModelObjectRow(
    SQLiteWrapper & database,
    ModelObject & model_obj,
    const std::string & key_tag)
{
    database.Prepare(std::string(kSelectModelObjectSql));
    SQLiteWrapper::StatementGuard guard(database);
    database.Bind<std::string>(1, key_tag);
    const auto rc{ database.StepNext() };
    if (rc == SQLiteWrapper::StepDone())
    {
        throw std::runtime_error("Cannot find the row with key_tag = " + key_tag);
    }
    if (rc != SQLiteWrapper::StepRow())
    {
        throw std::runtime_error("Step failed: " + database.ErrorMessage());
    }

    model_obj.SetKeyTag(database.GetColumn<std::string>(0));
    model_obj.SetPdbID(database.GetColumn<std::string>(1));
    model_obj.SetEmdID(database.GetColumn<std::string>(2));
    model_obj.SetResolution(database.GetColumn<double>(3));
    model_obj.SetResolutionMethod(database.GetColumn<std::string>(4));
    const auto score = [&](int i) {
        return database.IsNull(i) ? std::numeric_limits<double>::quiet_NaN() : database.GetColumn<double>(i);
    };
    model_obj.SetStandardAverageQScore(score(5));
    model_obj.SetReferenceHeight(score(6));
    model_obj.SetReferenceOffset(score(7));
}

void LoadChainMap(
    SQLiteWrapper & database,
    ModelObjectParts & parts,
    const std::string & key_tag)
{
    std::unordered_map<std::string, std::vector<std::string>> chain_map;
    database.Prepare(std::string(kSelectModelChainMapSql));
    SQLiteWrapper::StatementGuard guard(database);
    database.Bind<std::string>(1, key_tag);
    while (true)
    {
        const auto rc{ database.StepNext() };
        if (rc == SQLiteWrapper::StepDone())
        {
            break;
        }
        if (rc != SQLiteWrapper::StepRow())
        {
            throw std::runtime_error("Step failed: " + database.ErrorMessage());
        }
        auto & chain_id_list{ chain_map[database.GetColumn<std::string>(0)] };
        const auto ordinal{ database.GetColumn<int>(1) };
        if (static_cast<int>(chain_id_list.size()) <= ordinal)
        {
            chain_id_list.resize(static_cast<size_t>(ordinal + 1));
        }
        chain_id_list.at(static_cast<size_t>(ordinal)) = database.GetColumn<std::string>(2);
    }
    parts.chain_id_list_map = std::move(chain_map);
}

void LoadChemicalComponentEntryList(
    SQLiteWrapper & database,
    ModelObjectParts & parts,
    const std::string & key_tag)
{
    database.Prepare(std::string(kSelectModelComponentSql));
    SQLiteWrapper::StatementGuard guard(database);
    database.Bind<std::string>(1, key_tag);
    while (true)
    {
        const auto rc{ database.StepNext() };
        if (rc == SQLiteWrapper::StepDone())
        {
            break;
        }
        if (rc != SQLiteWrapper::StepRow())
        {
            throw std::runtime_error("Step failed: " + database.ErrorMessage());
        }

        auto component_entry{ std::make_unique<ChemicalComponentEntry>() };
        const auto component_key{ database.GetColumn<ComponentKey>(0) };
        const auto component_id{ database.GetColumn<std::string>(1) };
        component_entry->SetComponentId(component_id);
        component_entry->SetComponentName(database.GetColumn<std::string>(2));
        component_entry->SetComponentType(database.GetColumn<std::string>(3));
        component_entry->SetComponentFormula(database.GetColumn<std::string>(4));
        component_entry->SetComponentMolecularWeight(database.GetColumn<double>(5));
        component_entry->SetStandardMonomerFlag(static_cast<bool>(database.GetColumn<int>(6)));
        parts.chemical_component_entry_map[component_key] = std::move(component_entry);
        parts.component_key_system->RegisterComponent(component_id, component_key);
    }
}

void LoadComponentAtomEntryList(
    SQLiteWrapper & database,
    ModelObjectParts & parts,
    const std::string & key_tag)
{
    database.Prepare(std::string(kSelectModelComponentAtomSql));
    SQLiteWrapper::StatementGuard guard(database);
    database.Bind<std::string>(1, key_tag);
    while (true)
    {
        const auto rc{ database.StepNext() };
        if (rc == SQLiteWrapper::StepDone())
        {
            break;
        }
        if (rc != SQLiteWrapper::StepRow())
        {
            throw std::runtime_error("Step failed: " + database.ErrorMessage());
        }

        const auto component_key{ database.GetColumn<ComponentKey>(0) };
        const auto component_iter{ parts.chemical_component_entry_map.find(component_key) };
        if (component_iter == parts.chemical_component_entry_map.end() ||
            component_iter->second == nullptr)
        {
            continue;
        }

        auto * component_entry{ component_iter->second.get() };
        const ComponentAtomEntry atom_entry{
            database.GetColumn<std::string>(2),
            static_cast<Element>(database.GetColumn<int>(3)),
            static_cast<bool>(database.GetColumn<int>(4)),
            static_cast<StereoChemistry>(database.GetColumn<int>(5))
        };
        const auto atom_key{ database.GetColumn<AtomKey>(1) };
        component_entry->AddComponentAtomEntry(atom_key, atom_entry);
        parts.atom_key_system->RegisterAtom(atom_entry.atom_id, atom_key);
    }
}

void LoadComponentBondEntryList(
    SQLiteWrapper & database,
    ModelObjectParts & parts,
    const std::string & key_tag)
{
    database.Prepare(std::string(kSelectModelComponentBondSql));
    SQLiteWrapper::StatementGuard guard(database);
    database.Bind<std::string>(1, key_tag);
    while (true)
    {
        const auto rc{ database.StepNext() };
        if (rc == SQLiteWrapper::StepDone())
        {
            break;
        }
        if (rc != SQLiteWrapper::StepRow())
        {
            throw std::runtime_error("Step failed: " + database.ErrorMessage());
        }

        const auto component_key{ database.GetColumn<ComponentKey>(0) };
        const auto component_iter{ parts.chemical_component_entry_map.find(component_key) };
        if (component_iter == parts.chemical_component_entry_map.end() ||
            component_iter->second == nullptr)
        {
            continue;
        }

        auto * component_entry{ component_iter->second.get() };
        ComponentBondEntry bond_entry;
        const auto bond_key{ database.GetColumn<BondKey>(1) };
        bond_entry.bond_id = database.GetColumn<std::string>(2);
        bond_entry.bond_type = static_cast<BondType>(database.GetColumn<int>(3));
        bond_entry.bond_order = static_cast<BondOrder>(database.GetColumn<int>(4));
        bond_entry.aromatic_atom_flag = static_cast<bool>(database.GetColumn<int>(5));
        bond_entry.stereo_config =
            static_cast<StereoChemistry>(database.GetColumn<int>(6));
        component_entry->AddComponentBondEntry(bond_key, bond_entry);
        parts.bond_key_system->RegisterBond(bond_entry.bond_id, bond_key);
    }
}

std::vector<std::unique_ptr<AtomObject>> LoadAtomObjectList(
    SQLiteWrapper & database,
    const std::string & key_tag,
    std::unordered_set<int> & selected_atom_serial_ids, bool legacy)
{
    std::vector<std::unique_ptr<AtomObject>> atom_object_list;

    database.Prepare(std::string(kSelectModelAtomSql) + (legacy ?
        " FROM model_atom WHERE key_tag = ? ORDER BY serial_id;" :
        ", source_ordinal, residue FROM model_atom WHERE key_tag = ? ORDER BY source_ordinal;"));
    SQLiteWrapper::StatementGuard guard(database);
    database.Bind<std::string>(1, key_tag);
    while (true)
    {
        const auto rc{ database.StepNext() };
        if (rc == SQLiteWrapper::StepDone())
        {
            break;
        }
        if (rc != SQLiteWrapper::StepRow())
        {
            throw std::runtime_error("Step failed: " + database.ErrorMessage());
        }

        if (!legacy && database.GetColumn<std::uint64_t>(18) != atom_object_list.size())
            throw std::invalid_argument("Noncontiguous model source ordinals.");
        auto atom_object{ std::make_unique<AtomObject>() };
        atom_object->SetSerialID(database.GetColumn<int>(0));
        atom_object->SetSequenceID(database.GetColumn<int>(1));
        atom_object->SetComponentID(database.GetColumn<std::string>(2));
        // PDB stores the segment ID and the residue name in separate fields.
        if (!legacy) atom_object->SetResidue(static_cast<Residue>(database.GetColumn<int>(19)));
        atom_object->SetAtomID(database.GetColumn<std::string>(3));
        atom_object->SetChainID(database.GetColumn<std::string>(4));
        atom_object->SetIndicator(database.GetColumn<std::string>(5));
        atom_object->SetOccupancy(database.GetColumn<double>(6));
        atom_object->SetTemperature(database.GetColumn<double>(7));
        atom_object->SetElement(static_cast<Element>(database.GetColumn<int>(8)));
        atom_object->SetStructure(static_cast<Structure>(database.GetColumn<int>(9)));
        atom_object->SetSpecialAtomFlag(static_cast<bool>(database.GetColumn<int>(10)));
        if (static_cast<bool>(database.GetColumn<int>(11)))
        {
            selected_atom_serial_ids.insert(atom_object->GetSerialID());
        }
        atom_object->SetPosition(
            database.GetColumn<double>(12),
            database.GetColumn<double>(13),
            database.GetColumn<double>(14));
        atom_object->SetComponentKey(database.GetColumn<ComponentKey>(15));
        atom_object->SetAtomKey(database.GetColumn<AtomKey>(16));
        atom_object->SetStandardQScore(database.IsNull(17) ?
            std::numeric_limits<double>::quiet_NaN() : database.GetColumn<double>(17));
        atom_object_list.emplace_back(std::move(atom_object));
    }
    return atom_object_list;
}

std::vector<std::unique_ptr<BondObject>> LoadBondObjectList(
    SQLiteWrapper & database,
    const std::string & key_tag,
    const std::vector<std::unique_ptr<AtomObject>> & atom_list,
    std::set<std::pair<int, int>> & selected_bond_serial_pairs)
{
    std::vector<std::unique_ptr<BondObject>> bond_object_list;
    std::unordered_map<int, AtomObject *> atom_map;
    atom_map.reserve(atom_list.size());
    for (const auto & atom_object : atom_list)
    {
        atom_map.emplace(atom_object->GetSerialID(), atom_object.get());
    }

    database.Prepare(std::string(kSelectModelBondSql));
    SQLiteWrapper::StatementGuard guard(database);
    database.Bind<std::string>(1, key_tag);
    while (true)
    {
        const auto rc{ database.StepNext() };
        if (rc == SQLiteWrapper::StepDone())
        {
            break;
        }
        if (rc != SQLiteWrapper::StepRow())
        {
            throw std::runtime_error("Step failed: " + database.ErrorMessage());
        }

        const auto atom_serial_id_1{ database.GetColumn<int>(0) };
        const auto atom_serial_id_2{ database.GetColumn<int>(1) };
        auto atom_object_1{ atom_map.at(atom_serial_id_1) };
        auto atom_object_2{ atom_map.at(atom_serial_id_2) };
        auto bond_object{ std::make_unique<BondObject>(atom_object_1, atom_object_2) };
        bond_object->SetBondKey(database.GetColumn<BondKey>(2));
        bond_object->SetBondType(static_cast<BondType>(database.GetColumn<int>(3)));
        bond_object->SetBondOrder(static_cast<BondOrder>(database.GetColumn<int>(4)));
        bond_object->SetSpecialBondFlag(static_cast<bool>(database.GetColumn<int>(5)));
        if (static_cast<bool>(database.GetColumn<int>(6)))
        {
            selected_bond_serial_pairs.emplace(atom_serial_id_1, atom_serial_id_2);
        }
        bond_object_list.emplace_back(std::move(bond_object));
    }
    return bond_object_list;
}

void SaveStructure(
    SQLiteWrapper & database,
    const ModelObject & model_obj,
    const std::string & key_tag)
{
    SaveModelObjectRow(database, model_obj, key_tag);
    SaveChainMap(database, model_obj, key_tag);
    SaveChemicalComponentEntryList(database, model_obj, key_tag);
    SaveComponentAtomEntryList(database, model_obj, key_tag);
    SaveComponentBondEntryList(database, model_obj, key_tag);
    SaveAtomObjectList(database, model_obj, key_tag);
    SaveBondObjectList(database, model_obj, key_tag);
}

struct LoadedModelStructure
{
    ModelObjectParts parts;
    std::unordered_set<int> selected_atom_serial_ids;
    std::set<std::pair<int, int>> selected_bond_serial_pairs;
};

LoadedModelStructure LoadStructure(
    SQLiteWrapper & database,
    const std::string & key_tag, bool legacy)
{
    LoadedModelStructure structure;
    auto & parts{ structure.parts };
    LoadChemicalComponentEntryList(database, parts, key_tag);
    LoadComponentAtomEntryList(database, parts, key_tag);
    LoadComponentBondEntryList(database, parts, key_tag);
    parts.atom_list = LoadAtomObjectList(
        database, key_tag, structure.selected_atom_serial_ids, legacy);
    parts.bond_list = LoadBondObjectList(
        database,
        key_tag,
        parts.atom_list,
        structure.selected_bond_serial_pairs);
    LoadChainMap(database, parts, key_tag);
    return structure;
}

void ValidateJointAtoms(const ModelObject & model, const JointAnalysisResult & result)
{
    std::set<std::string> expected;
    for (const auto & atom:model.GetAtomList())
        if (atom->GetElement()!=Element::HYDROGEN) expected.insert(std::to_string(atom->GetSerialID()));
    // A selected-domain result contains only contributors, not the full catalogue.
    const std::set<std::string> contributors(result.atom_ids.begin(),result.atom_ids.end());
    if (!std::includes(expected.begin(),expected.end(),contributors.begin(),contributors.end()))
        throw std::invalid_argument("Joint result atom identities do not match the saved model.");
    const auto & domain=*result.selection_domain;
    if (!domain.buffer_indices.empty() || result.initialization.data_scope!="caller-provided-widths")
    {
        std::set<std::string> selected,outputs;
        for (const auto * atom:model.GetSelectedAtoms())
            if (atom->GetElement()!=Element::HYDROGEN) selected.insert(std::to_string(atom->GetSerialID()));
        for (const auto index:domain.output_indices) outputs.insert(result.atom_ids[index]);
        if (selected!=outputs)
            throw std::invalid_argument("Joint Output roles do not match the saved model selection.");
    }
    core::detail::ValidateSavedContributorReconstruction(result,&model);
}

void SaveGeometry(SQLiteWrapper & db, const ModelObject & model, const std::string & key)
{
    {
        SQLiteStatementBatch root(db, "INSERT INTO model_object(key_tag,record_kind,map_resolution,"
            "standard_average_qscore,reference_height,reference_offset) VALUES (?,'joint',?,NULL,NULL,NULL)");
        root.Execute([&](SQLiteWrapper & row) {
            row.Bind(1,key);
            row.Bind(2,model.GetResolution());
        });
    }
    SQLiteStatementBatch batch(db, "INSERT INTO model_joint_geometry VALUES (?,?,?,?,?,?,?,?)");
    std::unordered_set<const AtomObject *> selected(model.GetSelectedAtoms().begin(),model.GetSelectedAtoms().end());
    int ordinal{};
    for (const auto & atom:model.GetAtomList())
        batch.Execute([&](SQLiteWrapper & row) {
            row.Bind(1,key);
            row.Bind(2,ordinal++);
            row.Bind(3,atom->GetSerialID());
            const auto & position=atom->GetPositionRef();
            for (std::size_t axis=0;axis<3;++axis) row.Bind(static_cast<int>(axis)+4,position[axis]);
            row.Bind<int>(7,atom->GetElement()==Element::HYDROGEN);
            row.Bind<int>(8,selected.contains(atom.get()));
        });
}

LoadedModelStructure LoadGeometry(SQLiteWrapper & db, const std::string & key)
{
    LoadedModelStructure structure;
    db.Prepare("SELECT ordinal,serial_id,position_x,position_y,position_z,is_hydrogen,is_selected "
        "FROM model_joint_geometry WHERE key_tag=? ORDER BY ordinal");
    SQLiteWrapper::StatementGuard guard(db);
    db.Bind(1,key);
    auto & atoms=structure.parts.atom_list;
    int rc;
    while ((rc=db.StepNext())==SQLiteWrapper::StepRow())
    {
        if (db.ColumnType(0)!=SQLITE_INTEGER || db.GetColumn<std::uint64_t>(0)!=atoms.size())
            throw std::invalid_argument("Noncontiguous Joint geometry ordinals.");
        // SQLite integer accessors silently truncate fractional and oversized IDs.
        if (db.ColumnType(1)!=SQLITE_INTEGER || !std::in_range<int>(db.GetColumn<std::int64_t>(1)))
            throw std::invalid_argument("Invalid Joint geometry serial ID.");
        for (int i=2;i<=4;++i)
            if (db.ColumnType(i)!=SQLITE_FLOAT && db.ColumnType(i)!=SQLITE_INTEGER)
                throw std::invalid_argument("Invalid Joint geometry coordinate.");
        for (int i=5;i<=6;++i)
            if (db.ColumnType(i)!=SQLITE_INTEGER || db.GetColumn<std::uint64_t>(i)>1)
                throw std::invalid_argument("Invalid Joint geometry flag.");
        auto atom=std::make_unique<AtomObject>();
        atom->SetSerialID(db.GetColumn<int>(1));
        atom->SetSequenceID(-1); // Geometry alone cannot assign a residue to a QScore.
        atom->SetPosition(db.GetColumn<double>(2),db.GetColumn<double>(3),db.GetColumn<double>(4));
        if (db.GetColumn<int>(5)) atom->SetElement(Element::HYDROGEN);
        if (db.GetColumn<int>(6)) structure.selected_atom_serial_ids.insert(atom->GetSerialID());
        atom->SetStandardQScore(std::numeric_limits<double>::quiet_NaN());
        atoms.push_back(std::move(atom));
    }
    if (rc!=SQLiteWrapper::StepDone()) throw std::runtime_error(db.ErrorMessage());
    return structure;
}

// Each BLOB is a contiguous slice of the Original row domain, including excluded rows.
constexpr std::size_t ObservationChunkSize=65536;
using Hash=boost::hash2::sha2_256;

void SaveObservations(SQLiteWrapper & db,const std::string & key,std::span<const double> values,Hash & digest)
{
    SQLiteStatementBatch batch(db,"INSERT INTO model_joint_observation VALUES (?,?,?)");
    for (std::size_t first=0;first<values.size();first+=ObservationChunkSize)
    {
        const auto chunk=values.subspan(first,std::min(values.size()-first,ObservationChunkSize));
        auto bytes=std::as_bytes(chunk);
        std::vector<std::uint64_t> converted;
        if constexpr (std::endian::native==std::endian::big)
        {
            for (double value:chunk)
                converted.push_back(boost::endian::native_to_little(std::bit_cast<std::uint64_t>(value)));
            bytes=std::as_bytes(std::span(converted));
        }
        digest.update(bytes.data(),bytes.size());
        batch.Execute([&](SQLiteWrapper & row) {
            row.Bind(1,key);
            row.Bind<std::uint64_t>(2,first);
            row.Bind(3,bytes);
        });
    }
}

void LoadObservations(SQLiteWrapper & db,const std::string & key,JointAnalysisResult & result,Hash & digest)
{
    db.Prepare("SELECT first_row,values_f64le FROM model_joint_observation WHERE key_tag=? ORDER BY first_row");
    SQLiteWrapper::StatementGuard guard(db);
    db.Bind(1,key);
    auto & values=result.original_observations;
    const auto count=result.row_ids.size();
    int rc;
    while ((rc=db.StepNext())==SQLiteWrapper::StepRow())
    {
        const auto bytes=db.GetColumn<std::span<const std::byte>>(1);
        const auto first=values.size();
        const auto length=std::min(count-first,ObservationChunkSize);
        if (db.ColumnType(0)!=SQLITE_INTEGER || db.GetColumn<std::uint64_t>(0)!=first ||
            !length || bytes.size()!=length*sizeof(double))
            throw std::invalid_argument("Invalid Joint observation range.");
        digest.update(bytes.data(),bytes.size());
        if (first==0) values.reserve(count);
        values.resize(first+length);
        std::memcpy(values.data()+first,bytes.data(),bytes.size());
        if constexpr (std::endian::native==std::endian::big)
            for (auto & value:std::span(values).subspan(first))
                value=std::bit_cast<double>(boost::endian::little_to_native(std::bit_cast<std::uint64_t>(value)));
    }
    if (rc!=SQLiteWrapper::StepDone()) throw std::runtime_error(db.ErrorMessage());
    if (!values.empty() && values.size()!=count) throw std::invalid_argument("Incomplete Joint observations.");
}

void ValidatePublication(const ModelObject & model, Kind kind)
{
    const auto & data=ModelAnalysisData::Of(model);
    if (!data.joint_result) throw std::invalid_argument("Missing Joint parent.");
    const auto & result=*data.joint_result;
    const auto & metadata=result.metadata;
    if (result.joint_run_id.empty() || !result.selection_domain || !result.selection_domain->IsValid(result.atom_ids.size()) ||
        !metadata.model_sha256 || !metadata.map_sha256 ||
        !metadata.map_normalization || !metadata.software || metadata.support_sha256.empty() ||
        metadata.map_normalization->requested==metadata.simulation ||
        metadata.geometry_sha256!=JointGeometrySha256(model) || metadata.selection_sha256!=JointSelectionSha256(model) ||
        result.original_observations.size()!=result.row_ids.size() ||
        !std::ranges::all_of(result.original_observations,[](double value) { return std::isfinite(value); }))
        throw std::invalid_argument("Missing or inconsistent Joint geometry, selection, source or observations.");
    static_cast<void>(core::detail::OriginalJointGrid(result));
    const bool qualified=IsQualifiedJointAnalysisResult(result);
    if (qualified)
    {
        using namespace core::joint_component;
        if (ConvergenceStatus(result.evidence,JointEvidenceScope::AssembledGlobal,true)!=JointCheckStatus::Passed ||
            TargetConvergence(result.target_evidence,result.assembled_state.has_value())!=JointCheckStatus::Passed)
            throw std::invalid_argument("Missing Joint endpoint or replay certification.");
        for (const auto & c:result.components)
            if (!c.search_completed || ConvergenceStatus(c.evidence,JointEvidenceScope::ComponentLocal)!=JointCheckStatus::Passed ||
                TargetConvergence(c.target_evidence,c.state.has_value())!=JointCheckStatus::Passed)
                throw std::invalid_argument("Missing Joint component certification.");
    }
    const auto & initial=result.initialization;
    if (initial.data_scope!="contributor-local-sampling-may-read-outside-target-domain" ||
        data.AtomLocalEntries().size()!=(qualified ? result.atom_ids.size() : initial.atoms.size()))
        throw std::invalid_argument("Incomplete Initial or Joint stage records.");
    for (const auto & atom:initial.atoms)
    {
        const auto * entry=data.FindAtomLocalEntry(*model.FindAtomPtr(std::stoi(atom.id)));
        if (!entry || entry->InitialStageEstimate().source.atom_id!=atom.id ||
            entry->InitialStageEstimate().source.role!=atom.role || !entry->SampleGeometryAvailable() ||
            entry->SamplingEntries().empty() ||
            static_cast<std::size_t>(std::ranges::count_if(entry->SamplingEntries(),
                [](const auto & sample){return sample.point.is_selected;}))!=atom.sample_count ||
            (std::isfinite(atom.alpha) && entry->InitialStageAlphaR()!=atom.alpha) ||
            (atom.original_tau && entry->InitialStageMDPDEModel().GetWidth()!=*atom.original_tau))
            throw std::invalid_argument("Initial evidence and raw samples disagree for atom "+atom.id);
    }
    const bool rhbm=kind==Kind::Rhbm;
    if (rhbm!=result.contributor_reconstruction.has_value() ||
        (rhbm && (!IsQualifiedJointAnalysisResult(result) ||
            result.contributor_reconstruction->joint_run_id!=result.joint_run_id)))
        throw std::invalid_argument("Invalid reconstruction or parent for the record kind.");
    const bool grouped=rhbm && !HasUnavailableJointContributorReconstruction(result);
    for (const auto & [id,entry]:data.AtomLocalEntries())
    {
        const auto & stage=entry->JointStageEstimate();
        if ((!qualified && (stage.point || stage.source.method==EstimateMethod::JointComponents)) ||
            (qualified && stage.source.atom_id!=std::to_string(id)))
            throw std::invalid_argument("Invalid Joint atom publication.");
        if ((!rhbm && entry->PostJointQScore()) || (!grouped && (entry->PostFitPeeling() ||
            entry->PostJointLocalResult() || entry->GroupMemberResult())))
            throw std::invalid_argument("Unexpected RHBM results for this publication.");
    }
    const auto & groups=data.AtomGroupEntry();
    std::unordered_map<GroupKey,std::vector<AtomObject *>> expected;
    if (grouped)
        for (auto * atom:model.GetSelectedAtoms())
        {
            const auto * entry=data.FindAtomLocalEntry(*atom);
            if (!entry || !entry->PostFitPeeling() || !entry->PostJointLocalResult())
                throw std::invalid_argument("Missing RHBM Output stage results.");
            expected[data_internal::GetGroupKey(atom)].push_back(atom);
        }
    if (groups.GroupCount()!=expected.size()) throw std::invalid_argument("Invalid RHBM group count.");
    for (const auto & [key,members]:expected)
        if (!groups.HasGroup(key) || groups.GetMembers(key)!=members)
            throw std::invalid_argument("RHBM group members or order differ from the Output selection.");
}

struct RhbmRun
{
    std::string id,source_sha256,reconstruction;
};

void UpdateDigest(Hash & hash,const std::string & joint,const std::string & stage,const RhbmRun & run,
    const ModelObject & model)
{
    const auto append=[&](const auto &... fields) {
        (boost::hash2::hash_append(hash,boost::hash2::little_endian_flavor{},fields),...);
    };
    append(joint,stage,run.id,run.source_sha256,run.reconstruction,model.GetResolution());
    if (run.id.empty()) return;
    // Detached RHBM exports and evaluation consume the stored labels and scores.
    const auto score=[](double x) { return std::isnan(x) ? std::numeric_limits<double>::quiet_NaN() : x; };
    append(model.GetPdbID(),model.GetEmdID(),model.GetResolutionMethod(),score(model.GetStandardAverageQScore()),
        score(model.GetReferenceHeight()),score(model.GetReferenceOffset()));
    for (const auto & atom:model.GetAtomList())
        append(atom->GetSerialID(),atom->GetSequenceID(),atom->GetComponentID(),atom->GetAtomID(),
            atom->GetChainID(),atom->GetIndicator(),atom->GetElement(),atom->GetStructure(),atom->GetSpecialAtomFlag(),
            atom->GetComponentKey(),atom->GetAtomKey(),atom->GetResidue(),score(atom->GetStandardQScore()));
}

std::string ReadJointJson(SQLiteWrapper & db,const std::string & key)
{
    db.Prepare("SELECT result_json FROM model_joint_result WHERE key_tag=?");
    SQLiteWrapper::StatementGuard guard(db);
    db.Bind(1,key);
    const auto rc=db.StepNext();
    if (rc==SQLiteWrapper::StepDone()) return {};
    if (rc!=SQLiteWrapper::StepRow()) throw std::runtime_error(db.ErrorMessage());
    auto json=db.GetColumn<std::string>(0);
    if (json.empty()) throw std::invalid_argument("Empty Joint result.");
    return json;
}

void SaveDocuments(SQLiteWrapper & db,const std::string & key,const ModelObject & model,
    const std::string & joint_json,Kind kind,const RhbmRun & run={})
{
    const auto stage=stage_result_io::Encode(model);
    Hash digest;
    if (!joint_json.empty())
    {
        {
            SQLiteStatementBatch batch(db,"INSERT INTO model_joint_result VALUES (?,?)");
            batch.Execute([&](SQLiteWrapper & row) { row.Bind(1,key); row.Bind(2,joint_json); });
        }
        const auto & result=*ModelAnalysisData::Of(model).joint_result;
        SaveObservations(db,key,result.original_observations,digest);
    }
    {
        SQLiteStatementBatch batch(db,"INSERT INTO model_stage_result VALUES (?,?)");
        batch.Execute([&](SQLiteWrapper & row) { row.Bind(1,key); row.Bind(2,stage); });
    }
    if (kind==Kind::Model) return;
    UpdateDigest(digest,joint_json,stage,run,model);
    db.Prepare("UPDATE model_object SET record_kind=?,rhbm_run_id=NULLIF(?,''),payload_sha256=? WHERE key_tag=?");
    SQLiteWrapper::StatementGuard guard(db);
    db.Bind<std::string>(1,kind==Kind::Joint ? "joint":"rhbm");
    db.Bind(2,run.id);
    db.Bind(3,boost::hash2::to_string(digest.result()));
    db.Bind(4,key);
    db.StepOnce();
}

RhbmRun LoadRhbmRun(SQLiteWrapper & db,const std::string & key,JointAnalysisResult & result,
    const std::string & parent_payload={})
{
    const bool linked=!parent_payload.empty();
    db.Prepare("SELECT r.rhbm_run_id,r.source_sha256,r.reconstruction_json,r.parent_joint_run_id,"
        "r.version,r.status,r.reason"+std::string(linked ? ",r.parent_payload_sha256":"")+
        " FROM model_rhbm_run r JOIN model_object m "
        "ON m.rhbm_run_id=r.rhbm_run_id AND m.key_tag=r.key_tag WHERE m.key_tag=?");
    SQLiteWrapper::StatementGuard guard(db);
    db.Bind(1,key);
    if (db.StepNext()!=SQLiteWrapper::StepRow()) throw std::invalid_argument("Missing RHBM run.");
    RhbmRun run{db.GetColumn<std::string>(0),db.GetColumn<std::string>(1),db.GetColumn<std::string>(2)};
    const auto status=db.GetColumn<std::string>(5);
    const auto reason=db.GetColumn<std::string>(6);
    if (run.id.empty() || run.id==result.joint_run_id || run.source_sha256.size()!=64 ||
        db.GetColumn<std::string>(3)!=result.joint_run_id ||
        db.GetColumn<int>(4)!=(linked ? persistence_schema::RhbmRun : persistence_schema::Rhbm) ||
        (linked && db.GetColumn<std::string>(7)!=parent_payload) ||
        !((status=="completed" && reason.empty()) || (status=="unavailable" && reason==NoQualifiedReconstructionDonors)))
        throw std::invalid_argument("Invalid RHBM run provenance.");
    joint_result_io::DecodeReconstruction(result,run.reconstruction);
    if (status=="unavailable")
        result.evidence.push_back({std::string(JointContributorReconstructionEvidenceName),
            JointCheckStatus::Unavailable,JointEvidenceScope::AssembledGlobal,{}, {},reason});
    return run;
}

std::unique_ptr<ModelObject> LoadStructureModel(SQLiteWrapper & database,const std::string & key_tag,Kind kind)
{
    auto structure=kind==Kind::Joint ? LoadGeometry(database,key_tag) : LoadStructure(database,key_tag,kind==Kind::Legacy);
    auto model_object{
        std::make_unique<ModelObject>(AssembleModelObject(std::move(structure.parts))) };
    model_object->SelectAtoms([&structure](const AtomObject & atom)
    {
        return structure.selected_atom_serial_ids.contains(atom.GetSerialID());
    });
    model_object->SelectBonds([&structure](const BondObject & bond)
    {
        return structure.selected_bond_serial_pairs.contains(
            { bond.GetAtomSerialID1(), bond.GetAtomSerialID2() });
    });
    LoadModelObjectRow(database, *model_object, key_tag);
    return model_object;
}

std::string PayloadSha256(SQLiteWrapper & db,const std::string & key)
{
    db.Prepare("SELECT payload_sha256 FROM model_object WHERE key_tag=?");
    SQLiteWrapper::StatementGuard guard(db);
    db.Bind(1,key);
    if (db.StepNext()!=SQLiteWrapper::StepRow() || db.IsNull(0))
        throw std::invalid_argument("Missing publication fingerprint.");
    return db.GetColumn<std::string>(0);
}

// Hash the persisted annotations in primary-key order, including SQL NULLs and
// exact numeric values. Only the published run belongs to the current payload.
std::string RhbmDigest(SQLiteWrapper & db,const std::string & key,const std::string & stage)
{
    Hash hash;
    const auto append=[&](const auto & value) {
        boost::hash2::hash_append(hash,boost::hash2::little_endian_flavor{},value);
    };
    append(persistence_schema::RhbmSQLite);
    append(stage);
    for (const auto sql : {
        "SELECT key_tag,pdb_id,emd_id,map_resolution,resolution_method,standard_average_qscore,"
            "reference_height,reference_offset,record_kind,rhbm_run_id FROM model_object WHERE key_tag=?",
        "SELECT r.* FROM model_rhbm_run r JOIN model_object USING (key_tag,rhbm_run_id) WHERE key_tag=?",
        "SELECT * FROM model_chain_map WHERE key_tag=? ORDER BY entity_id,chain_ordinal",
        "SELECT * FROM model_component WHERE key_tag=? ORDER BY component_key",
        "SELECT * FROM model_component_atom WHERE key_tag=? ORDER BY component_key,atom_key",
        "SELECT * FROM model_component_bond WHERE key_tag=? ORDER BY component_key,bond_key",
        "SELECT * FROM model_atom WHERE key_tag=? ORDER BY serial_id",
        "SELECT * FROM model_bond WHERE key_tag=? ORDER BY atom_serial_id_1,atom_serial_id_2"})
    {
        db.Prepare(sql);
        SQLiteWrapper::StatementGuard guard(db);
        db.Bind(1,key);
        int rc;
        while ((rc=db.StepNext())==SQLiteWrapper::StepRow())
            for (int i=0;i<db.ColumnCount();++i)
            {
                const int type=db.ColumnType(i);
                append(type);
                switch (type)
                {
                    case SQLITE_NULL: break;
                    case SQLITE_INTEGER: append(db.GetColumn<std::int64_t>(i)); break;
                    case SQLITE_FLOAT: append(db.GetColumn<double>(i)); break;
                    case SQLITE_TEXT: append(db.GetColumn<std::string>(i)); break;
                    default: throw std::invalid_argument("Unexpected RHBM column type.");
                }
            }
        if (rc!=SQLiteWrapper::StepDone()) throw std::runtime_error(db.ErrorMessage());
        append(0); // End of table, distinct from every SQLite type.
    }
    return boost::hash2::to_string(hash.result());
}

std::unique_ptr<ModelObject> RestoreRhbm(SQLiteWrapper & db,const std::string & key,
    ModelObject & parent,const std::string & parent_payload)
{
    model_storage::RecordKind(db,key,true);
    auto & upstream=ModelAnalysisData::Of(parent);
    auto & joint=*upstream.joint_result;
    if (!IsQualifiedJointAnalysisResult(joint))
        throw std::invalid_argument("RHBM requires a qualified Joint parent.");
    LoadRhbmRun(db,key,joint,parent_payload);
    std::string stage;
    {
        db.Prepare("SELECT result_json FROM model_stage_result WHERE key_tag=?");
        SQLiteWrapper::StatementGuard guard(db);
        db.Bind(1,key);
        if (db.StepNext()!=SQLiteWrapper::StepRow()) throw std::invalid_argument("Missing RHBM stage.");
        stage=db.GetColumn<std::string>(0);
    }
    if (RhbmDigest(db,key,stage)!=PayloadSha256(db,key))
        throw std::invalid_argument("RHBM payload fingerprint mismatch.");
    auto model=LoadStructureModel(db,key,Kind::Rhbm);
    if (JointGeometrySha256(*model)!=joint.metadata.geometry_sha256 ||
        JointSelectionSha256(*model)!=joint.metadata.selection_sha256 ||
        (joint.metadata.simulation && model->GetResolution()!=parent.GetResolution()))
        throw std::invalid_argument("RHBM annotations differ from the Joint geometry or selection.");
    ValidateJointAtoms(*model,joint);
    auto & data=ModelAnalysisData::Of(*model);
    data.joint_result=std::move(upstream.joint_result);
    data.joint_parent_sha256=std::move(upstream.joint_parent_sha256);
    for (auto & [serial,entry]:upstream.AtomLocalEntries())
        data.SetAtomLocalEntry(*model->FindAtomPtr(serial),std::move(entry));
    stage_result_io::DecodeRhbm(*model,stage);
    ValidatePublication(*model,Kind::Rhbm);
    return model;
}

} // namespace

namespace model_storage {

void CreateStageTable(SQLiteWrapper & database)
{
    database.Execute("CREATE TABLE IF NOT EXISTS model_stage_result (key_tag TEXT PRIMARY KEY, result_json TEXT NOT NULL, FOREIGN KEY(key_tag) REFERENCES model_object(key_tag) ON DELETE CASCADE);");
}

void CreateTables(SQLiteWrapper & database, bool linked)
{
    database.Execute(std::string(kCreateRhbmRunSql));
    if (linked)
        database.Execute("ALTER TABLE model_rhbm_run ADD COLUMN parent_payload_sha256 TEXT NOT NULL");
    else
        for (const auto sql : {kCreateGeometrySql,kCreateObservationSql,kCreateJointResultTableSql})
            database.Execute(std::string(sql));
    for (const auto create_sql : kCreateModelTableSqlList)
    {
        database.Execute(std::string(create_sql));
    }
    CreateStageTable(database);
    database.Execute("PRAGMA user_version=" + std::to_string(linked ? persistence_schema::RhbmSQLite : persistence_schema::SQLite) + ";");
}

Kind RecordKind(SQLiteWrapper & db,const std::string & key,bool linked)
{
    if (linked)
    {
        db.Prepare("SELECT 1 FROM model_object WHERE key_tag=? AND record_kind='rhbm' "
            "AND rhbm_run_id IS NOT NULL AND payload_sha256 IS NOT NULL");
        SQLiteWrapper::StatementGuard guard(db);
        db.Bind(1,key);
        if (db.StepNext()!=SQLiteWrapper::StepRow())
            throw std::invalid_argument("Missing or invalid RHBM publication for key "+key);
        return Kind::Rhbm;
    }
    db.Prepare("SELECT record_kind,rhbm_run_id,payload_sha256,"
        "standard_average_qscore IS NULL AND reference_height IS NULL AND reference_offset IS NULL AND "
        "pdb_id IS NULL AND emd_id IS NULL AND resolution_method IS NULL AND "
        "NOT EXISTS(SELECT 1 FROM model_chain_map WHERE key_tag=m.key_tag) AND "
        "NOT EXISTS(SELECT 1 FROM model_component WHERE key_tag=m.key_tag) AND "
        "NOT EXISTS(SELECT 1 FROM model_component_atom WHERE key_tag=m.key_tag) AND "
        "NOT EXISTS(SELECT 1 FROM model_component_bond WHERE key_tag=m.key_tag) AND "
        "NOT EXISTS(SELECT 1 FROM model_bond WHERE key_tag=m.key_tag),"
        "EXISTS(SELECT 1 FROM model_joint_geometry g WHERE g.key_tag=m.key_tag),"
        "EXISTS(SELECT 1 FROM model_atom a WHERE a.key_tag=m.key_tag) "
        "FROM model_object m WHERE key_tag=?");
    SQLiteWrapper::StatementGuard guard(db);
    db.Bind(1,key);
    if (db.StepNext()!=SQLiteWrapper::StepRow())
        throw std::runtime_error("Cannot find the row with key_tag = "+key);
    const auto kind=db.GetColumn<std::string>(0);
    const bool geometry=db.GetColumn<int>(4)!=0;
    const bool annotated=db.GetColumn<int>(5)!=0;
    if (kind=="model" && db.IsNull(1) && db.IsNull(2) && !geometry) return Kind::Model;
    if (kind=="joint" && db.IsNull(1) && !db.IsNull(2) && db.GetColumn<int>(3) && geometry && !annotated)
        return Kind::Joint;
    if (kind=="rhbm" && !db.IsNull(1) && !db.IsNull(2) && !geometry && annotated) return Kind::Rhbm;
    throw std::invalid_argument("Invalid model record kind or run reference.");
}

void Save(SQLiteWrapper & db,const ModelObject & model,const std::string & key)
{
    std::string joint_json;
    if (const auto & joint=ModelAnalysisData::Of(model).joint_result)
    {
        if (!joint->metadata.geometry_sha256.empty())
            throw std::invalid_argument("Use SaveJoint or SaveRhbm to preserve the Joint publication contract.");
        joint_json=joint_result_io::Encode(*joint);
        ValidateJointAtoms(model,*joint);
    }
    DeleteRecord(db,key,"model");
    SaveStructure(db,model,key);
    SaveDocuments(db,key,model,joint_json,Kind::Model);
}

void SaveJoint(SQLiteWrapper & db,const ModelObject & model,const std::string & key)
{
    ValidatePublication(model,Kind::Joint);
    const auto & joint=*ModelAnalysisData::Of(model).joint_result;
    const auto json=joint_result_io::Encode(joint);
    ValidateJointAtoms(model,joint);
    DeleteRecord(db,key,"joint");
    SaveGeometry(db,model,key);
    SaveDocuments(db,key,model,json,Kind::Joint);
}

void SaveRhbm(SQLiteWrapper & db,const ModelObject & model,const std::string & key,
    const std::string & run_id,const std::string & source_sha256,SQLiteWrapper & source)
{
    ValidatePublication(model,Kind::Rhbm);
    const auto & joint=*ModelAnalysisData::Of(model).joint_result;
    ValidateJointAtoms(model,joint);
    if (run_id.empty() || run_id==joint.joint_run_id)
        throw std::invalid_argument("An independent RHBM run ID is required.");
    auto parent=Load(source,key);
    const auto & upstream=*ModelAnalysisData::Of(*parent).joint_result;
    const auto & values=upstream.original_observations;
    if (!IsQualifiedJointAnalysisResult(upstream) || upstream.joint_run_id!=joint.joint_run_id ||
        values.size()!=joint.original_observations.size() ||
        std::memcmp(values.data(),joint.original_observations.data(),values.size()*sizeof(double))!=0)
        throw std::invalid_argument("RHBM parent or observations differ from the source Joint run.");
    // Compare all borrowed Joint fields without the branch-specific reconstruction.
    {
        auto original=joint;
        original.contributor_reconstruction.reset();
        std::erase_if(original.evidence,[](const JointCheck & check) {
            return check.name==JointContributorReconstructionEvidenceName;
        });
        if (joint_result_io::Encode(original)!=joint_result_io::Encode(upstream))
            throw std::invalid_argument("RHBM Joint document differs from its parent.");
    }
    stage_result_io::ValidateRhbmParent(model,*parent);
    const auto payload=PayloadSha256(source,key);
    const bool unavailable=HasUnavailableJointContributorReconstruction(joint);
    const RhbmRun run{run_id,source_sha256,joint_result_io::EncodeReconstruction(joint)};
    {
        SQLiteStatementBatch batch(db,"INSERT INTO model_rhbm_run VALUES (?,?,?,?,?,?,?,?,?)");
        batch.Execute([&](SQLiteWrapper & row) {
            row.Bind(1,run.id);
            row.Bind(2,key);
            row.Bind(3,joint.joint_run_id);
            row.Bind(4,run.source_sha256);
            row.Bind(5,persistence_schema::RhbmRun);
            row.Bind<std::string>(6,unavailable ? "unavailable":"completed");
            row.Bind<std::string_view>(7,unavailable ? NoQualifiedReconstructionDonors:""sv);
            row.Bind(8,run.reconstruction);
            row.Bind(9,payload);
        });
    }
    if (unavailable)
    {
        // The previous success may have a different parent. Verify the new attempt
        // independently and leave the current publication and its binding intact.
        db.Prepare("SELECT EXISTS(SELECT 1 FROM model_object JOIN model_rhbm_run USING (key_tag,rhbm_run_id) "
            "WHERE key_tag=? AND status='completed') FROM model_rhbm_run WHERE rhbm_run_id=? AND key_tag=? "
            "AND parent_joint_run_id=? AND source_sha256=? AND version=? AND status='unavailable' "
            "AND reason=? AND reconstruction_json=? AND parent_payload_sha256=?");
        SQLiteWrapper::StatementGuard guard(db);
        db.Bind(1,key);
        db.Bind(2,run.id);
        db.Bind(3,key);
        db.Bind(4,joint.joint_run_id);
        db.Bind(5,run.source_sha256);
        db.Bind(6,persistence_schema::RhbmRun);
        db.Bind(7,NoQualifiedReconstructionDonors);
        db.Bind(8,run.reconstruction);
        db.Bind(9,payload);
        if (db.StepNext()!=SQLiteWrapper::StepRow())
            throw std::invalid_argument("Invalid unavailable RHBM attempt.");
        if (db.GetColumn<int>(0)) return;
    }
    DeleteRecord(db,key,"rhbm");
    SaveStructure(db,model,key);
    {
        const auto stage=stage_result_io::EncodeRhbm(model);
        {
            SQLiteStatementBatch batch(db,"INSERT INTO model_stage_result VALUES (?,?)");
            batch.Execute([&](SQLiteWrapper & row) { row.Bind(1,key); row.Bind(2,stage); });
        }
        {
            db.Prepare("UPDATE model_object SET record_kind='rhbm',rhbm_run_id=? WHERE key_tag=?");
            SQLiteWrapper::StatementGuard guard(db);
            db.Bind(1,run.id);
            db.Bind(2,key);
            db.StepOnce();
        }
        const auto digest=RhbmDigest(db,key,stage);
        db.Prepare("UPDATE model_object SET payload_sha256=? WHERE key_tag=?");
        SQLiteWrapper::StatementGuard guard(db);
        db.Bind(1,digest);
        db.Bind(2,key);
        db.StepOnce();
    }
    RestoreRhbm(db,key,*parent,payload);
}

std::unique_ptr<ModelObject> LoadRhbm(SQLiteWrapper & db,const std::string & key,SQLiteWrapper & source)
{
    auto parent=Load(source,key);
    return RestoreRhbm(db,key,*parent,PayloadSha256(source,key));
}

#ifdef RHBM_GEM_TEST_INSTRUMENTATION
void SaveEmbeddedRhbmFixture(SQLiteWrapper & db,const ModelObject & model,const std::string & key,
    const std::string & source_sha256,SQLiteWrapper & source)
{
    const auto & joint=*ModelAnalysisData::Of(model).joint_result;
    const RhbmRun run{"embedded",source_sha256,joint_result_io::EncodeReconstruction(joint)};
    SQLiteWrapper::TransactionGuard transaction(db);
    CreateTables(db,false);
    {
        SQLiteStatementBatch batch(db,"INSERT INTO model_rhbm_run VALUES (?,?,?,?,1,'completed','',?)");
        batch.Execute([&](SQLiteWrapper & row) {
            row.Bind(1,run.id);
            row.Bind(2,key);
            row.Bind(3,joint.joint_run_id);
            row.Bind(4,source_sha256);
            row.Bind(5,run.reconstruction);
        });
    }
    SaveStructure(db,model,key);
    SaveDocuments(db,key,model,ReadJointJson(source,key),Kind::Rhbm,run);
    transaction.Commit();
}
#endif

std::unique_ptr<ModelObject> Load(SQLiteWrapper & database,const std::string & key_tag,bool legacy)
{
    ScopeTimer timer{ "model_storage::Load" };
    const auto kind=legacy ? Kind::Legacy : RecordKind(database,key_tag);
    auto model_object=LoadStructureModel(database,key_tag,kind);
    const bool publication=kind==Kind::Joint || kind==Kind::Rhbm;
    auto json=ReadJointJson(database,key_tag);
    auto & result=ModelAnalysisData::Of(*model_object).joint_result;
    Hash digest;
    RhbmRun run;
    if (!json.empty())
    {
        result=joint_result_io::Decode(json,legacy);
        if (kind==Kind::Model && !result->metadata.geometry_sha256.empty())
            throw std::invalid_argument("Joint publication stored as an ordinary model.");
        if (publication && result->contributor_reconstruction)
            throw std::invalid_argument("Source Joint document contains derived reconstruction.");
        if (!legacy) LoadObservations(database,key_tag,*result,digest);
        if (publication)
        {
            auto parent=digest;
            parent.update(json.data(),json.size());
            ModelAnalysisData::Of(*model_object).joint_parent_sha256=boost::hash2::to_string(parent.result());
        }
        if (kind==Kind::Rhbm) run=LoadRhbmRun(database,key_tag,*result);
        ValidateJointAtoms(*model_object,*result);
    }
    else if (publication) throw std::invalid_argument("Missing Joint document.");
    // Release SQLite's copy of the large Stage document before parsing it.
    std::string stage,expected_digest;
    {
        database.Prepare(legacy ? "SELECT result_json FROM model_stage_result WHERE key_tag=?" :
            "SELECT result_json,payload_sha256 FROM model_stage_result JOIN model_object USING (key_tag) WHERE key_tag=?");
        SQLiteWrapper::StatementGuard guard(database);
        database.Bind(1,key_tag);
        const auto rc=database.StepNext();
        if (rc==SQLiteWrapper::StepDone())
            throw std::invalid_argument("Missing current stage result document.");
        if (rc!=SQLiteWrapper::StepRow())
            throw std::runtime_error("Failed to read current stage result: "+database.ErrorMessage());
        stage=database.GetColumn<std::string>(0);
        if (publication) expected_digest=database.GetColumn<std::string>(1);
    }
    if (publication)
    {
        UpdateDigest(digest,json,stage,run,*model_object);
        if (boost::hash2::to_string(digest.result())!=expected_digest)
            throw std::invalid_argument("Joint observation, stage or run payload fingerprint mismatch.");
    }
    std::string{}.swap(json);
    stage_result_io::Decode(*model_object,stage,legacy);
    if (publication) ValidatePublication(*model_object,kind);
    return model_object;
}

} // namespace model_storage
} // namespace rhbm_gem

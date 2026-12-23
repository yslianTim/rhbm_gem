#include <rhbm_gem/data/io/DataRepository.hpp>

#include "sqlite/ModelObjectStorage.hpp"
#include "sqlite/SQLiteWrapper.hpp"
#include "detail/PersistenceSchema.hpp"
#include "utils/domain/FileFingerprint.hpp"

#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/ScopeTimer.hpp>

#include <algorithm>
#include <array>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace {

using namespace std::literals;

constexpr int kRhbmSchemaVersion = rhbm_gem::persistence_schema::RhbmSQLite;
constexpr int kCurrentSchemaVersion = rhbm_gem::persistence_schema::SQLite;
constexpr std::string_view kUserSchemaObjectCountSql =
    "SELECT COUNT(*) FROM sqlite_master WHERE name NOT GLOB 'sqlite_*';";
constexpr std::string_view kTableNamesSql =
    "SELECT name FROM sqlite_master WHERE type = 'table' AND name NOT GLOB 'sqlite_*' "
    "ORDER BY name;";
constexpr std::string_view kPragmaUserVersionSql = "PRAGMA user_version;";

constexpr std::array<std::string_view, 9> kModelTableNames{
    "model_atom",
    "model_bond",
    "model_chain_map",
    "model_component",
    "model_component_atom",
    "model_component_bond",
    "model_joint_result",
    "model_object",
    "model_stage_result"
};

constexpr std::array<std::string_view, 8> kModelChildTableNames{
    "model_atom",
    "model_bond",
    "model_chain_map",
    "model_component",
    "model_component_atom",
    "model_component_bond",
    "model_joint_result",
    "model_stage_result"
};

struct TableColumnInfo
{
    std::string name;
    int not_null;
    int primary_key_index;
};

struct ForeignKeyInfo
{
    std::string referenced_table;
    std::string from_column;
    std::string to_column;
    std::string on_delete;
};

int QuerySingleInt(rhbm_gem::SQLiteWrapper & database, const std::string & sql)
{
    database.Prepare(sql);
    rhbm_gem::SQLiteWrapper::StatementGuard guard(database);
    const auto rc{ database.StepNext() };
    if (rc == rhbm_gem::SQLiteWrapper::StepDone())
    {
        return 0;
    }
    if (rc != rhbm_gem::SQLiteWrapper::StepRow())
    {
        throw std::runtime_error("Step failed: " + database.ErrorMessage());
    }
    return database.GetColumn<int>(0);
}

int QueryUserVersion(rhbm_gem::SQLiteWrapper & database)
{
    return QuerySingleInt(database, std::string(kPragmaUserVersionSql));
}

bool IsDatabaseEmpty(rhbm_gem::SQLiteWrapper & database)
{
    return QuerySingleInt(database, std::string(kUserSchemaObjectCountSql)) == 0;
}

std::vector<std::string> QueryTableNames(rhbm_gem::SQLiteWrapper & database)
{
    std::vector<std::string> table_names;
    database.Prepare(std::string(kTableNamesSql));
    rhbm_gem::SQLiteWrapper::StatementGuard guard(database);
    while (true)
    {
        const auto rc{ database.StepNext() };
        if (rc == rhbm_gem::SQLiteWrapper::StepDone())
        {
            break;
        }
        if (rc != rhbm_gem::SQLiteWrapper::StepRow())
        {
            throw std::runtime_error("Step failed: " + database.ErrorMessage());
        }
        table_names.push_back(database.GetColumn<std::string>(0));
    }
    return table_names;
}

std::vector<TableColumnInfo> QueryTableInfo(
    rhbm_gem::SQLiteWrapper & database,
    std::string_view table_name)
{
    std::vector<TableColumnInfo> columns;
    database.Prepare("PRAGMA table_info(" + std::string(table_name) + ");");
    rhbm_gem::SQLiteWrapper::StatementGuard guard(database);
    while (true)
    {
        const auto rc{ database.StepNext() };
        if (rc == rhbm_gem::SQLiteWrapper::StepDone())
        {
            break;
        }
        if (rc != rhbm_gem::SQLiteWrapper::StepRow())
        {
            throw std::runtime_error("Step failed: " + database.ErrorMessage());
        }
        columns.push_back(TableColumnInfo{
            database.GetColumn<std::string>(1),
            database.GetColumn<int>(3),
            database.GetColumn<int>(5)
        });
    }
    return columns;
}

std::vector<ForeignKeyInfo> QueryForeignKeyList(
    rhbm_gem::SQLiteWrapper & database,
    std::string_view table_name)
{
    std::vector<ForeignKeyInfo> foreign_keys;
    database.Prepare("PRAGMA foreign_key_list(" + std::string(table_name) + ");");
    rhbm_gem::SQLiteWrapper::StatementGuard guard(database);
    while (true)
    {
        const auto rc{ database.StepNext() };
        if (rc == rhbm_gem::SQLiteWrapper::StepDone())
        {
            break;
        }
        if (rc != rhbm_gem::SQLiteWrapper::StepRow())
        {
            throw std::runtime_error("Step failed: " + database.ErrorMessage());
        }
        foreign_keys.push_back(ForeignKeyInfo{
            database.GetColumn<std::string>(2),
            database.GetColumn<std::string>(3),
            database.GetColumn<std::string>(4),
            database.GetColumn<std::string>(6)
        });
    }
    return foreign_keys;
}

void ValidateColumns(
    rhbm_gem::SQLiteWrapper & database,
    std::string_view table_name,
    std::initializer_list<std::string_view> expected_names)
{
    const auto columns{ QueryTableInfo(database, table_name) };
    if (columns.size() != expected_names.size())
    {
        throw std::runtime_error(
            "Current SQLite schema column mismatch for table: " + std::string(table_name));
    }

    auto column_iter{ columns.begin() };
    for (const auto expected_name : expected_names)
    {
        if (column_iter->name != expected_name)
        {
            throw std::runtime_error(
                "Current SQLite schema column mismatch for table: " + std::string(table_name));
        }
        ++column_iter;
    }
}

void ValidatePrimaryKey(
    rhbm_gem::SQLiteWrapper & database,
    std::string_view table_name,
    std::initializer_list<std::string_view> expected_names)
{
    std::vector<std::pair<int, std::string>> primary_key_columns;
    for (const auto & column : QueryTableInfo(database, table_name))
    {
        if (column.primary_key_index > 0)
        {
            primary_key_columns.emplace_back(column.primary_key_index, column.name);
        }
    }
    std::sort(primary_key_columns.begin(), primary_key_columns.end());
    if (primary_key_columns.size() != expected_names.size())
    {
        throw std::runtime_error(
            "Current SQLite schema primary key mismatch for table: " + std::string(table_name));
    }

    auto primary_key_iter{ primary_key_columns.begin() };
    for (const auto expected_name : expected_names)
    {
        if (primary_key_iter->second != expected_name)
        {
            throw std::runtime_error(
                "Current SQLite schema primary key mismatch for table: " + std::string(table_name));
        }
        ++primary_key_iter;
    }
}

void ValidateSelectionColumn(
    rhbm_gem::SQLiteWrapper & database,
    std::string_view table_name)
{
    for (const auto & column : QueryTableInfo(database, table_name))
    {
        if (column.name == "is_selected" && column.not_null != 0)
        {
            return;
        }
    }
    throw std::runtime_error(
        "Current SQLite schema requires a NOT NULL is_selected column on table: "
        + std::string(table_name));
}

void ValidateModelRootForeignKey(
    rhbm_gem::SQLiteWrapper & database,
    std::string_view table_name)
{
    for (const auto & foreign_key : QueryForeignKeyList(database, table_name))
    {
        if (foreign_key.referenced_table == "model_object"
            && foreign_key.from_column == "key_tag"
            && foreign_key.to_column == "key_tag"
            && foreign_key.on_delete == "CASCADE")
        {
            return;
        }
    }
    throw std::runtime_error(
        "Current SQLite schema model root foreign key mismatch for table: "
        + std::string(table_name));
}

void ValidateCurrentSchema(rhbm_gem::SQLiteWrapper & database, int version)
{
    const bool legacy = version == 28;
    const bool linked = version == kRhbmSchemaVersion;
    if (!legacy && !linked && version != kCurrentSchemaVersion)
        throw std::runtime_error("Unsupported SQLite schema. Expected v30, v29 or a read-only v28 database.");

    std::vector<std::string_view> expected(kModelTableNames.begin(), kModelTableNames.end());
    if (linked) std::erase(expected, "model_joint_result");
    if (!legacy) expected.emplace_back("model_rhbm_run");
    if (version == kCurrentSchemaVersion)
        expected.insert(expected.end(), {"model_joint_geometry", "model_joint_observation"});
    std::sort(expected.begin(), expected.end());
    if (QuerySingleInt(database, std::string(kUserSchemaObjectCountSql))
        != static_cast<int>(expected.size()))
    {
        throw std::runtime_error("Current SQLite schema contains an unexpected schema object.");
    }

    const auto table_names{ QueryTableNames(database) };
    if (!std::equal(
            table_names.begin(),
            table_names.end(),
            expected.begin(),
            expected.end()))
    {
        throw std::runtime_error("Current SQLite schema contains an unexpected table set.");
    }

    ValidateColumns(database, "model_stage_result", {"key_tag", "result_json"});
    ValidatePrimaryKey(database, "model_stage_result", {"key_tag"});
    if (QueryTableInfo(database, "model_stage_result").at(1).not_null != 1)
        throw std::runtime_error("Current SQLite schema requires NOT NULL stage result JSON.");
    if (legacy)
    {
        ValidateColumns(database, "model_object", {
            "key_tag", "pdb_id", "emd_id", "map_resolution", "resolution_method",
            "standard_average_qscore", "reference_height", "reference_offset" });
    }
    else
    {
        ValidateColumns(database, "model_object", {
            "key_tag", "pdb_id", "emd_id", "map_resolution", "resolution_method",
            "standard_average_qscore", "reference_height", "reference_offset",
            "record_kind", "rhbm_run_id", "payload_sha256" });
        if (linked)
            ValidateColumns(database, "model_rhbm_run", {"rhbm_run_id", "key_tag", "parent_joint_run_id",
                "source_sha256", "version", "status", "reason", "reconstruction_json", "parent_payload_sha256"});
        else
            ValidateColumns(database, "model_rhbm_run", {"rhbm_run_id", "key_tag", "parent_joint_run_id",
                "source_sha256", "version", "status", "reason", "reconstruction_json"});
        ValidatePrimaryKey(database, "model_rhbm_run", {"rhbm_run_id"});
    }
    if (version == kCurrentSchemaVersion)
    {
        ValidateColumns(database, "model_joint_geometry", {
            "key_tag", "ordinal", "serial_id", "position_x", "position_y", "position_z",
            "is_hydrogen", "is_selected" });
        ValidatePrimaryKey(database, "model_joint_geometry", {"key_tag", "ordinal"});
        ValidateSelectionColumn(database, "model_joint_geometry");
        ValidateModelRootForeignKey(database, "model_joint_geometry");
        ValidateColumns(database, "model_joint_observation", {"key_tag", "first_row", "values_f64le"});
        ValidatePrimaryKey(database, "model_joint_observation", {"key_tag", "first_row"});
        ValidateModelRootForeignKey(database, "model_joint_observation");
    }
    ValidateColumns(database, "model_chain_map", {
        "key_tag", "entity_id", "chain_ordinal", "chain_id" });
    ValidateColumns(database, "model_component", {
        "key_tag", "component_key", "id", "name", "type", "formula",
        "molecular_weight", "is_standard_monomer" });
    ValidateColumns(database, "model_component_atom", {
        "key_tag", "component_key", "atom_key", "atom_id", "element_type",
        "aromatic_atom_flag", "stereo_config" });
    ValidateColumns(database, "model_component_bond", {
        "key_tag", "component_key", "bond_key", "bond_id", "bond_type",
        "bond_order", "aromatic_atom_flag", "stereo_config" });
    if (legacy) ValidateColumns(database, "model_atom", {
        "key_tag", "serial_id", "sequence_id", "component_id", "atom_id",
        "chain_id", "indicator", "occupancy", "temperature", "element",
        "structure", "is_special_atom", "is_selected", "position_x",
        "position_y", "position_z", "component_key", "atom_key",
        "standard_qscore" });
    else ValidateColumns(database, "model_atom", {
        "key_tag", "serial_id", "sequence_id", "component_id", "atom_id",
        "chain_id", "indicator", "occupancy", "temperature", "element",
        "structure", "is_special_atom", "is_selected", "position_x",
        "position_y", "position_z", "component_key", "atom_key",
        "standard_qscore", "source_ordinal", "residue" });
    ValidateColumns(database, "model_bond", {
        "key_tag", "atom_serial_id_1", "atom_serial_id_2", "bond_key",
        "bond_type", "bond_order", "is_special_bond", "is_selected" });
    if (!linked)
    {
        ValidateColumns(database, "model_joint_result", { "key_tag", "result_json" });
        ValidatePrimaryKey(database, "model_joint_result", { "key_tag" });
        if (QueryTableInfo(database, "model_joint_result").at(1).not_null != 1)
            throw std::runtime_error("Current SQLite schema requires NOT NULL model_joint_result.result_json.");
    }
    ValidatePrimaryKey(database, "model_object", { "key_tag" });
    ValidatePrimaryKey(database, "model_chain_map", {
        "key_tag", "entity_id", "chain_ordinal" });
    ValidatePrimaryKey(database, "model_component", { "key_tag", "component_key" });
    ValidatePrimaryKey(database, "model_component_atom", {
        "key_tag", "component_key", "atom_key" });
    ValidatePrimaryKey(database, "model_component_bond", {
        "key_tag", "component_key", "bond_key" });
    ValidatePrimaryKey(database, "model_atom", { "key_tag", "serial_id" });
    ValidatePrimaryKey(database, "model_bond", {
        "key_tag", "atom_serial_id_1", "atom_serial_id_2" });
    ValidateSelectionColumn(database, "model_atom");
    ValidateSelectionColumn(database, "model_bond");
    for (const auto table_name : kModelChildTableNames)
    {
        if (linked && table_name == "model_joint_result") continue;
        ValidateModelRootForeignKey(database, table_name);
    }
}

int EnsureCurrentSchema(rhbm_gem::SQLiteWrapper & database, bool rhbm_output)
{
    auto version = QueryUserVersion(database);
    if (version == 0 && IsDatabaseEmpty(database))
    {
        rhbm_gem::SQLiteWrapper::TransactionGuard transaction(database);
        rhbm_gem::model_storage::CreateTables(database, rhbm_output);
        version = QueryUserVersion(database);
        ValidateCurrentSchema(database, version);
        transaction.Commit();
        return version;
    }
    if (rhbm_output && version != kRhbmSchemaVersion)
        throw std::runtime_error("RHBM output requires a new database or an existing v30 database.");
    if (version == 28)
        throw std::runtime_error("Unsupported SQLite schema. Schema v28 is read-only.");
    ValidateCurrentSchema(database, version);
    return version;
}

} // namespace

namespace rhbm_gem {

DataRepository::DataRepository(const std::filesystem::path & database_path) :
    DataRepository(database_path, Access::ReadWrite)
{
}

DataRepository::DataRepository(const std::filesystem::path & database_path, Access access) :
    m_database{ nullptr }
{
    if (access == Access::ReadOnly)
    {
        m_database = std::make_unique<SQLiteWrapper>(database_path, true);
        m_schema = QueryUserVersion(*m_database);
        ValidateCurrentSchema(*m_database, m_schema);
        return;
    }
    const auto resolved_database_path{
        database_path.empty() ? std::filesystem::path{ "database.sqlite" } : database_path
    };

    const auto parent_path{ resolved_database_path.parent_path() };
    if (!parent_path.empty())
    {
        std::error_code error_code;
        std::filesystem::create_directories(parent_path, error_code);
        if (error_code)
        {
            throw std::runtime_error(
                "Failed to create database parent directory '" + parent_path.string()
                + "': " + error_code.message());
        }
    }

    m_database = std::make_unique<SQLiteWrapper>(resolved_database_path);
    m_schema = EnsureCurrentSchema(*m_database, access == Access::RhbmOutput);
}

DataRepository::~DataRepository() = default;

DataRepository::Kind DataRepository::RecordKind(const std::string & key_tag) const
{
    std::lock_guard<std::mutex> lock(m_db_mutex);
    return m_schema == 28 ? Kind::Legacy :
        model_storage::RecordKind(*m_database, key_tag, m_schema == kRhbmSchemaVersion);
}

std::unique_ptr<ModelObject> DataRepository::LoadModel(const std::string & key_tag) const
{
    return LoadModel(key_tag, {});
}

std::unique_ptr<ModelObject> DataRepository::LoadModel(const std::string & key_tag,
    const std::filesystem::path & joint_database) const
{
    std::lock_guard<std::mutex> lock(m_db_mutex);
    SQLiteWrapper::TransactionGuard transaction(*m_database);
    if (m_schema != kRhbmSchemaVersion)
    {
        if (!joint_database.empty())
            throw std::invalid_argument("Only a v30 RHBM database accepts a separate Joint database.");
        return model_storage::Load(*m_database, key_tag, m_schema == 28);
    }
    if (joint_database.empty())
        throw std::invalid_argument("A v30 RHBM database requires --joint-database or --joint-database-for.");
    DataRepository source(joint_database, Access::ReadOnly);
    SQLiteWrapper::TransactionGuard read(*source.m_database);
    if (source.RecordKind(key_tag) != Kind::Joint)
        throw std::invalid_argument("RHBM requires the original Joint database and key.");
    return model_storage::LoadRhbm(*m_database, key_tag, *source.m_database);
}

void DataRepository::SaveModel(
    const ModelObject & model_object,
    const std::string & key_tag) const
{
    std::lock_guard<std::mutex> lock(m_db_mutex);
    SQLiteWrapper::TransactionGuard transaction(*m_database);
    if (m_schema != kCurrentSchemaVersion)
        throw std::invalid_argument("Model and Joint publications require a v29 database.");
    model_storage::Save(*m_database, model_object, key_tag);
    transaction.Commit();
}

void DataRepository::SaveJoint(const ModelObject & model, const std::string & key_tag) const
{
    std::lock_guard<std::mutex> lock(m_db_mutex);
    if (m_schema != kCurrentSchemaVersion)
        throw std::invalid_argument("Model and Joint publications require a v29 database.");
    ScopeTimer timer{"Joint publication and readback"};
    SQLiteWrapper::TransactionGuard transaction(*m_database);
    model_storage::SaveJoint(*m_database, model, key_tag);
    model_storage::Load(*m_database, key_tag);
    transaction.Commit();
}

void DataRepository::SaveRhbm(const ModelObject & model, const std::string & key_tag,
    const std::string & rhbm_run_id, const std::string & source_sha256,
    const std::filesystem::path & source_database) const
{
    std::lock_guard<std::mutex> lock(m_db_mutex);
    if (m_schema != kRhbmSchemaVersion)
        throw std::invalid_argument("RHBM publication requires a v30 database. Use Access::RhbmOutput.");
    if (std::filesystem::equivalent(source_database, m_database->Filename()))
        throw std::invalid_argument("RHBM requires a separate output database.");
    DataRepository source(source_database, Access::ReadOnly);
    SQLiteWrapper::TransactionGuard read(*source.m_database);
    if (source.RecordKind(key_tag) != Kind::Joint || FileSha256(source_database) != source_sha256)
        throw std::invalid_argument("RHBM requires the original Joint database and key.");
    ScopeTimer timer{"RHBM publication and readback"};
    SQLiteWrapper::TransactionGuard transaction(*m_database);
    model_storage::SaveRhbm(*m_database, model, key_tag, rhbm_run_id, source_sha256, *source.m_database);
    transaction.Commit();
}

} // namespace rhbm_gem

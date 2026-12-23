#pragma once

#include <filesystem>
#include <memory>
#include <mutex>
#include <string>

namespace rhbm_gem {

class ModelObject;
class SQLiteWrapper;

class DataRepository
{
    std::unique_ptr<SQLiteWrapper> m_database;
    mutable std::mutex m_db_mutex;
    int m_schema{};

public:
    enum class Access { ReadWrite, ReadOnly, RhbmOutput };
    enum class Kind { Model, Joint, Rhbm, Legacy };

    explicit DataRepository(const std::filesystem::path & database_path);
    DataRepository(const std::filesystem::path & database_path, Access access);
    ~DataRepository();
    DataRepository(const DataRepository &) = delete;
    DataRepository & operator=(const DataRepository &) = delete;

    Kind RecordKind(const std::string & key_tag) const;
    std::unique_ptr<ModelObject> LoadModel(const std::string & key_tag) const;
    std::unique_ptr<ModelObject> LoadModel(const std::string & key_tag,
        const std::filesystem::path & joint_database) const;
    void SaveModel(const ModelObject & model_object, const std::string & key_tag) const;
    void SaveJoint(const ModelObject & model, const std::string & key_tag) const;
    void SaveRhbm(const ModelObject & model, const std::string & key_tag,
        const std::string & rhbm_run_id, const std::string & source_sha256,
        const std::filesystem::path & source_database) const;
};

} // namespace rhbm_gem

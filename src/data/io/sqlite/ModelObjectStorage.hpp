#pragma once

#include <memory>
#include <string>
#include <rhbm_gem/data/io/DataRepository.hpp>

namespace rhbm_gem {

class SQLiteWrapper;
class ModelObject;

namespace model_storage {

void CreateTables(SQLiteWrapper & database);
DataRepository::Kind RecordKind(SQLiteWrapper & database, const std::string & key_tag);
void Save(SQLiteWrapper & database, const ModelObject & obj, const std::string & key_tag);
void SaveJoint(SQLiteWrapper & database, const ModelObject & model, const std::string & key_tag);
void SaveRhbm(SQLiteWrapper & database, const ModelObject & model, const std::string & key_tag,
    const std::string & run_id, const std::string & source_sha256, SQLiteWrapper & source);
std::unique_ptr<ModelObject> Load(SQLiteWrapper & database, const std::string & key_tag, bool legacy=false);

} // namespace model_storage

} // namespace rhbm_gem

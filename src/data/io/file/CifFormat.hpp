#pragma once

#include <memory>
#include <string>
#include <vector>

namespace rhbm_gem {

class ModelObject;

struct CifGeometryRows {
    int model_number{};
    std::vector<std::size_t> atom_site_rows;
};

class CifFormat {
  public:
    std::unique_ptr<ModelObject> ReadModel(std::istream& stream, const std::string& source_name,
                                          CifGeometryRows* rows = nullptr);
    std::unique_ptr<ModelObject> ReadGeometry(std::istream& stream, const std::string& source_name);
};

} // namespace rhbm_gem

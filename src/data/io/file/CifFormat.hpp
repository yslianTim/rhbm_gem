#pragma once

#include <iosfwd>
#include <memory>
#include <string>

namespace rhbm_gem {

class ModelObject;

class CifFormat {
  public:
    std::unique_ptr<ModelObject> ReadModel(std::istream& stream, const std::string& source_name);
    std::unique_ptr<ModelObject> ReadGeometry(std::istream& stream, const std::string& source_name);
};

} // namespace rhbm_gem

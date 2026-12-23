#pragma once

#include <memory>
#include <string>
#include <vector>

namespace rhbm_gem {

class ModelObject;
struct CifFormatState;

struct CifGeometryRows {
    int model_number{};
    std::vector<std::size_t> atom_site_rows;
};

class CifFormat {
  public:
    CifFormat();
    ~CifFormat();
    std::unique_ptr<ModelObject> ReadModel(std::istream& stream, const std::string& source_name,
                                          CifGeometryRows* rows = nullptr);
    std::unique_ptr<ModelObject> ReadGeometry(std::istream& stream, const std::string& source_name);
    void WriteModel(const ModelObject& model_object, std::ostream& stream, int par);

  private:
    std::unique_ptr<CifFormatState> m_read_state;
};

} // namespace rhbm_gem

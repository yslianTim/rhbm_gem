#pragma once

#include <string>
#include <memory>
#include <string_view>

namespace rhbm_gem {

class ModelImportState;
class ModelObject;

class PdbFormat {
    enum class PDB_HEADER { IGNORED, ATOM, HETATM, ENDMDL };

    enum class ATOM : unsigned int {
        SERIAL_ID = 6,
        ATOM_NAME = 12,
        INDICATOR = 16,
        RESIDUE_NAME = 17,
        CHAIN_ID = 21,
        RESIDUE_ID = 22,
        POSITION_X = 30,
        POSITION_Y = 38,
        POSITION_Z = 46,
        OCCUPANCY = 54,
        TEMPERATURE = 60,
        SEGMENT_ID = 72,
        ELEMENT = 76
    };

    struct AtomSite {
        int serial_id;
        char atom_name[5];
        char indicator;
        char residue_name[4];
        char chain_id;
        int sequence_id;
        double position_x, position_y, position_z;
        double occupancy;
        double temperature;
        char segment_id[5];
        char element[3];
    };

    std::unique_ptr<ModelImportState> m_data_block;

  public:
    explicit PdbFormat(std::istream * displacements = nullptr, double sigma = 0.);
    ~PdbFormat();
    std::unique_ptr<ModelObject> ReadModel(std::istream& stream, const std::string& source_name);
    static std::unique_ptr<ModelObject> ReadGeometry(std::istream& stream);

  private:
    std::istream * m_displacements;
    double m_sigma;
    void LoadAtomSiteData(std::istream& stream);
    static void ScanGeometryFields(const char* line, AtomSite& atom);
    void ScanAtomEntry(char* line, bool is_special, int model_number);
    static PDB_HEADER MapToHeaderType(std::string_view name);
};

} // namespace rhbm_gem

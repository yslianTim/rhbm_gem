#define _CRT_SECURE_NO_WARNINGS // To disable deprecation warnings for sscanf
#include "PdbFormat.hpp"

#include "ModelImportState.hpp"
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/StringHelper.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#include <istream>
#include <cstdio>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace rhbm_gem {

PdbFormat::PdbFormat(std::istream * displacements, double sigma)
    : m_displacements(displacements), m_sigma(sigma) {
}

PdbFormat::~PdbFormat() {
}

std::unique_ptr<ModelObject> PdbFormat::ReadModel(
    std::istream& stream, const std::string& source_name) {
    m_data_block = std::make_unique<ModelImportState>();
    // PDB atom records carry no resolution. Keep the model's unknown value.
    m_data_block->SetResolution("-1");
    if (!stream) {
        Logger::Log(LogLevel::Error, "Cannot read the file stream: " + source_name);
        throw std::runtime_error("PdbFormat::Read() failed: invalid input stream.");
    }
    LoadAtomSiteData(stream);
    if (m_displacements && !(*m_displacements >> std::ws).eof())
        throw std::runtime_error("Unexpected extra PDB displacement rows.");
    return m_data_block->TakeModelObject();
}

void PdbFormat::LoadAtomSiteData(std::istream& stream) {
    std::string line;
    auto model_number{1};
    while (std::getline(stream, line)) {
        string_helper::StripCarriageReturn(line);
        const auto header{MapToHeaderType(std::string_view{line}.substr(0, 6))};
        if (header == PDB_HEADER::ENDMDL) {
            model_number++;
        } else if (header == PDB_HEADER::ATOM || header == PDB_HEADER::HETATM) {
            // Missing trailing fields are blank in fixed-width PDB records.
            if (line.size() < 80) line.resize(80, ' ');
            ScanAtomEntry(line.data(), header == PDB_HEADER::HETATM, model_number);
        }
    }
}

void PdbFormat::ScanGeometryFields(const char* line, AtomSite& atom) {
    // scanf skips leading spaces before counting the field width.
    const auto field = [line](ATOM start, std::size_t width) {
        return std::string(line + static_cast<int>(start), width);
    };
    if (std::sscanf(field(ATOM::SERIAL_ID, 5).c_str(), "%d", &atom.serial_id) != 1 ||
        std::sscanf(field(ATOM::POSITION_X, 8).c_str(), "%lf", &atom.position_x) != 1 ||
        std::sscanf(field(ATOM::POSITION_Y, 8).c_str(), "%lf", &atom.position_y) != 1 ||
        std::sscanf(field(ATOM::POSITION_Z, 8).c_str(), "%lf", &atom.position_z) != 1)
        throw std::runtime_error("Invalid PDB atom serial or Cartesian coordinates.");
    std::sscanf(&line[static_cast<int>(ATOM::CHAIN_ID)], "%c", &atom.chain_id);
    std::sscanf(&line[static_cast<int>(ATOM::ELEMENT)], "%2c", &atom.element[0]);
}

std::unique_ptr<ModelObject> PdbFormat::ReadGeometry(std::istream& stream) {
    std::vector<std::unique_ptr<AtomObject>> atoms;
    std::string line;
    while (std::getline(stream, line)) {
        // Like ModelImportState, take the first nonempty model in ENDMDL order.
        if (line.starts_with("ENDMDL") && !atoms.empty()) break;
        if (!line.starts_with("ATOM  ") && !line.starts_with("HETATM")) continue;
        string_helper::StripCarriageReturn(line);
        line.resize(80, ' ');
        AtomSite site{};
        ScanGeometryFields(line.c_str(), site);
        auto atom{std::make_unique<AtomObject>()};
        atom->SetSerialID(site.serial_id);
        atom->SetPosition(site.position_x, site.position_y, site.position_z);
        atom->SetChainID(std::string(1, site.chain_id));
        if (string_helper::ConvertCharArrayToString(site.element) == "H")
            atom->SetElement(Element::HYDROGEN);
        atoms.emplace_back(std::move(atom));
    }
    return std::make_unique<ModelObject>(std::move(atoms));
}

void PdbFormat::ScanAtomEntry(char* line, bool is_special, int model_number) {
    AtomSite atom{};
    ScanGeometryFields(line, atom);
    std::sscanf(&line[static_cast<int>(ATOM::ATOM_NAME)], "%4c", &atom.atom_name[0]);
    std::sscanf(&line[static_cast<int>(ATOM::INDICATOR)], "%c", &atom.indicator);
    std::sscanf(&line[static_cast<int>(ATOM::RESIDUE_NAME)], "%3c", &atom.residue_name[0]);
    std::sscanf(&line[static_cast<int>(ATOM::RESIDUE_ID)], "%d", &atom.sequence_id);
    std::sscanf(&line[static_cast<int>(ATOM::OCCUPANCY)], "%8lf", &atom.occupancy);
    std::sscanf(&line[static_cast<int>(ATOM::TEMPERATURE)], "%8lf", &atom.temperature);
    std::sscanf(&line[static_cast<int>(ATOM::SEGMENT_ID)], "%4c", &atom.segment_id[0]);

    auto atom_object{std::make_unique<AtomObject>()};
    auto atom_name{string_helper::ConvertCharArrayToString(atom.atom_name)};
    auto element_name{string_helper::ConvertCharArrayToString(atom.element)};
    //if (element_name == "H") return; // Skip hydrogen atom
    auto indicator{(atom.indicator == ' ') ? "." : std::string(1, atom.indicator)};
    atom_object->SetElement(ChemicalDataHelper::GetElementFromString(element_name));
    atom_object->SetComponentID(atom.segment_id);
    atom_object->SetAtomID(atom_name);
    atom_object->SetResidue(
        ChemicalDataHelper::GetResidueFromString(
            string_helper::ConvertCharArrayToString(atom.residue_name), false));
    atom_object->SetIndicator(indicator);
    atom_object->SetSequenceID(atom.sequence_id);
    atom_object->SetSerialID(atom.serial_id);
    atom_object->SetChainID(std::string(1, atom.chain_id));
    if (m_displacements)
    {
        double dx, dy, dz;
        if (!(*m_displacements >> dx >> dy >> dz))
            throw std::runtime_error("Missing PDB displacement row.");
        atom.position_x += m_sigma * dx;
        atom.position_y += m_sigma * dy;
        atom.position_z += m_sigma * dz;
    }
    atom_object->SetPosition(atom.position_x, atom.position_y, atom.position_z);
    atom_object->SetOccupancy(atom.occupancy);
    atom_object->SetTemperature(atom.temperature);
    atom_object->SetSpecialAtomFlag(is_special);
    m_data_block->AddAtomObject(model_number, std::move(atom_object));
}

PdbFormat::PDB_HEADER PdbFormat::MapToHeaderType(std::string_view name) {
    static const std::unordered_map<std::string_view, PDB_HEADER> header_map{
        {"END", PDB_HEADER::IGNORED}, {"HEADER", PDB_HEADER::IGNORED}, {"OBSLTE", PDB_HEADER::IGNORED},
        {"TITLE ", PDB_HEADER::IGNORED}, {"SPLT  ", PDB_HEADER::IGNORED}, {"CAVEAT", PDB_HEADER::IGNORED},
        {"COMPND", PDB_HEADER::IGNORED}, {"SOURCE", PDB_HEADER::IGNORED}, {"KEYWDS", PDB_HEADER::IGNORED},
        {"EXPDTA", PDB_HEADER::IGNORED}, {"NUMMDL", PDB_HEADER::IGNORED}, {"MDLTYP", PDB_HEADER::IGNORED},
        {"AUTHOR", PDB_HEADER::IGNORED}, {"REVDAT", PDB_HEADER::IGNORED}, {"SPRSDE", PDB_HEADER::IGNORED},
        {"JRNL  ", PDB_HEADER::IGNORED}, {"REMARK", PDB_HEADER::IGNORED}, {"DBREF ", PDB_HEADER::IGNORED},
        {"SEQADV", PDB_HEADER::IGNORED}, {"SEQRES", PDB_HEADER::IGNORED}, {"MODRES", PDB_HEADER::IGNORED},
        {"HET   ", PDB_HEADER::IGNORED}, {"HETNAM", PDB_HEADER::IGNORED}, {"HETSYN", PDB_HEADER::IGNORED},
        {"FORMUL", PDB_HEADER::IGNORED}, {"HELIX ", PDB_HEADER::IGNORED}, {"SHEET ", PDB_HEADER::IGNORED},
        {"SSBOND", PDB_HEADER::IGNORED}, {"LINK  ", PDB_HEADER::IGNORED}, {"CISPEP", PDB_HEADER::IGNORED},
        {"SITE  ", PDB_HEADER::IGNORED}, {"CRYST1", PDB_HEADER::IGNORED}, {"ORIGX1", PDB_HEADER::IGNORED},
        {"ORIGX2", PDB_HEADER::IGNORED}, {"ORIGX3", PDB_HEADER::IGNORED}, {"SCALE1", PDB_HEADER::IGNORED},
        {"SCALE2", PDB_HEADER::IGNORED}, {"SCALE3", PDB_HEADER::IGNORED}, {"MTRIX1", PDB_HEADER::IGNORED},
        {"MTRIX2", PDB_HEADER::IGNORED}, {"MTRIX3", PDB_HEADER::IGNORED}, {"MODEL ", PDB_HEADER::IGNORED},
        {"ATOM  ", PDB_HEADER::ATOM}, {"HETATM", PDB_HEADER::HETATM}, {"ANISOU", PDB_HEADER::IGNORED},
        {"TER   ", PDB_HEADER::IGNORED}, {"ENDMDL", PDB_HEADER::ENDMDL}, {"CONECT", PDB_HEADER::IGNORED},
        {"MASTER", PDB_HEADER::IGNORED}, {"END   ", PDB_HEADER::IGNORED},
    };
    try {
        return header_map.at(name);
    } catch (const std::exception& except) {
        Logger::Log(LogLevel::Error, "Failed to map header type: " + std::string(name));
        Logger::Log(LogLevel::Error, "Exception: " + std::string(except.what()));
        return PDB_HEADER::IGNORED;
    }
}
} // namespace rhbm_gem

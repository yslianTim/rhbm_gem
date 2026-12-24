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
#include <string_view>
#include <unordered_set>
#include <vector>

namespace rhbm_gem {

PdbFormat::PdbFormat(std::istream * displacements, double sigma)
    : m_displacements(displacements), m_sigma(sigma) {
}

std::unique_ptr<ModelObject> PdbFormat::ReadModel(
    std::istream& stream, const std::string& source_name) {
    if (!stream) {
        Logger::Log(LogLevel::Error, "Cannot read the file stream: " + source_name);
        throw std::runtime_error("PdbFormat::Read() failed: invalid input stream.");
    }
    ModelImportState model;
    model.SetResolution("-1");
    return ReadAtomSites(stream, &model);
}

std::unique_ptr<ModelObject> PdbFormat::ReadGeometry(std::istream& stream) {
    return PdbFormat{}.ReadAtomSites(stream, nullptr);
}

std::unique_ptr<ModelObject> PdbFormat::ReadAtomSites(std::istream& stream, ModelImportState* full_model) {
    static const std::unordered_set<std::string_view> ignored_headers{
        "END", "HEADER", "OBSLTE", "TITLE ", "SPLT  ", "CAVEAT", "COMPND", "SOURCE",
        "KEYWDS", "EXPDTA", "NUMMDL", "MDLTYP", "AUTHOR", "REVDAT", "SPRSDE", "JRNL  ",
        "REMARK", "DBREF ", "SEQADV", "SEQRES", "MODRES", "HET   ", "HETNAM", "HETSYN",
        "FORMUL", "HELIX ", "SHEET ", "SSBOND", "LINK  ", "CISPEP", "SITE  ", "CRYST1",
        "ORIGX1", "ORIGX2", "ORIGX3", "SCALE1", "SCALE2", "SCALE3", "MTRIX1", "MTRIX2",
        "MTRIX3", "MODEL ", "ANISOU", "TER   ", "CONECT", "MASTER", "END   ",
    };
    std::vector<std::unique_ptr<AtomObject>> geometry;
    std::string line;
    auto model_number{1};
    while (std::getline(stream, line)) {
        string_helper::StripCarriageReturn(line);
        const auto header{std::string_view{line}.substr(0, 6)};
        if (header == "ENDMDL") {
            // Joint stops after the first nonempty model. Full imports validate all records.
            if (!full_model && !geometry.empty()) break;
            ++model_number;
            continue;
        }
        const bool is_special{header == "HETATM"};
        if (!is_special && header != "ATOM  ") {
            if (full_model && !ignored_headers.contains(header))
                Logger::Log(LogLevel::Error, "Failed to map header type: " + std::string(header));
            continue;
        }

        // Missing trailing fields are blank in fixed-width PDB records.
        if (line.size() < 80) line.resize(80, ' ');
        AtomSite site{};
        ScanGeometryFields(line.c_str(), site);
        auto atom{std::make_unique<AtomObject>()};
        atom->SetSerialID(site.serial_id);
        atom->SetChainID(std::string(1, site.chain_id));
        const auto element{string_helper::ConvertCharArrayToString(site.element)};
        if (full_model) {
            atom->SetElement(ChemicalDataHelper::GetElementFromString(element));
            ReadAnnotations(line.c_str(), site, *atom);
            atom->SetSpecialAtomFlag(is_special);
        } else if (element == "H") {
            atom->SetElement(Element::HYDROGEN);
        }
        if (m_displacements) {
            double dx, dy, dz;
            if (!(*m_displacements >> dx >> dy >> dz))
                throw std::runtime_error("Missing PDB displacement row.");
            site.position_x += m_sigma * dx;
            site.position_y += m_sigma * dy;
            site.position_z += m_sigma * dz;
        }
        atom->SetPosition(site.position_x, site.position_y, site.position_z);
        if (full_model) full_model->AddAtomObject(model_number, std::move(atom));
        else geometry.emplace_back(std::move(atom));
    }
    if (m_displacements && !(*m_displacements >> std::ws).eof())
        throw std::runtime_error("Unexpected extra PDB displacement rows.");
    if (full_model) return full_model->TakeModelObject();
    return std::make_unique<ModelObject>(std::move(geometry));
}

std::string PdbFormat::FixedField(const char* line, ATOM start, std::size_t width) {
    // scanf skips leading spaces before counting the field width.
    return std::string(line + static_cast<int>(start), width);
}

void PdbFormat::ScanGeometryFields(const char* line, AtomSite& atom) {
    if (std::sscanf(FixedField(line, ATOM::SERIAL_ID, 5).c_str(), "%d", &atom.serial_id) != 1 ||
        std::sscanf(FixedField(line, ATOM::POSITION_X, 8).c_str(), "%lf", &atom.position_x) != 1 ||
        std::sscanf(FixedField(line, ATOM::POSITION_Y, 8).c_str(), "%lf", &atom.position_y) != 1 ||
        std::sscanf(FixedField(line, ATOM::POSITION_Z, 8).c_str(), "%lf", &atom.position_z) != 1)
        throw std::runtime_error("Invalid PDB atom serial or Cartesian coordinates.");
    std::sscanf(&line[static_cast<int>(ATOM::CHAIN_ID)], "%c", &atom.chain_id);
    std::sscanf(&line[static_cast<int>(ATOM::ELEMENT)], "%2c", &atom.element[0]);
}

void PdbFormat::ReadAnnotations(const char* line, AtomSite& site, AtomObject& atom) {
    std::sscanf(&line[static_cast<int>(ATOM::ATOM_NAME)], "%4c", &site.atom_name[0]);
    std::sscanf(&line[static_cast<int>(ATOM::INDICATOR)], "%c", &site.indicator);
    std::sscanf(&line[static_cast<int>(ATOM::RESIDUE_NAME)], "%3c", &site.residue_name[0]);
    std::sscanf(FixedField(line, ATOM::RESIDUE_ID, 4).c_str(), "%d", &site.sequence_id);
    std::sscanf(FixedField(line, ATOM::OCCUPANCY, 6).c_str(), "%lf", &site.occupancy);
    std::sscanf(FixedField(line, ATOM::TEMPERATURE, 6).c_str(), "%lf", &site.temperature);
    std::sscanf(&line[static_cast<int>(ATOM::SEGMENT_ID)], "%4c", &site.segment_id[0]);

    atom.SetComponentID(site.segment_id);
    atom.SetAtomID(string_helper::ConvertCharArrayToString(site.atom_name));
    atom.SetResidue(ChemicalDataHelper::GetResidueFromString(
        string_helper::ConvertCharArrayToString(site.residue_name), false));
    atom.SetIndicator(site.indicator == ' ' ? "." : std::string(1, site.indicator));
    atom.SetSequenceID(site.sequence_id);
    atom.SetOccupancy(site.occupancy);
    atom.SetTemperature(site.temperature);
}

} // namespace rhbm_gem

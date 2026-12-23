#define _CRT_SECURE_NO_WARNINGS // To disable deprecation warnings for sscanf
#include "PdbFormat.hpp"

#include "ModelImportState.hpp"
#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/StringHelper.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#include <algorithm>
#include <cstring>
#include <cstdio>
#include <stdexcept>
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
        std::string header_str{line.substr(0, static_cast<size_t>(header_string_length))};
        if (header_str == "ENDMDL")
            model_number++;
        switch (MapToHeaderType(header_str)) {
        case PDB_HEADER::ATOM:
        case PDB_HEADER::HETATM:
            // Missing trailing element/charge fields are blank in fixed-width PDB records.
            if (line.size() < 80) line.resize(80, ' ');
            ScanAtomEntry(line.data(), header_str == "HETATM", model_number);
            break;
        default:
            break;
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
    auto atom{std::make_unique<AtomSite>()};
    ScanGeometryFields(line, *atom);
    std::sscanf(&line[static_cast<int>(ATOM::ATOM_NAME)], "%4c", &atom->atom_name[0]);
    std::sscanf(&line[static_cast<int>(ATOM::INDICATOR)], "%c", &atom->indicator);
    std::sscanf(&line[static_cast<int>(ATOM::RESIDUE_NAME)], "%3c", &atom->residue_name[0]);
    std::sscanf(&line[static_cast<int>(ATOM::RESIDUE_ID)], "%d", &atom->sequence_id);
    std::sscanf(&line[static_cast<int>(ATOM::CODE)], "%c", &atom->code);
    std::sscanf(&line[static_cast<int>(ATOM::OCCUPANCY)], "%8lf", &atom->occupancy);
    std::sscanf(&line[static_cast<int>(ATOM::TEMPERATURE)], "%8lf", &atom->temperature);
    std::sscanf(&line[static_cast<int>(ATOM::SEGMENT_ID)], "%4c", &atom->segment_id[0]);
    std::sscanf(&line[static_cast<int>(ATOM::CHARGE)], "%2c", &atom->charge[0]);

    auto atom_object{std::make_unique<AtomObject>()};
    auto atom_name{string_helper::ConvertCharArrayToString(atom->atom_name)};
    auto element_name{string_helper::ConvertCharArrayToString(atom->element)};
    //if (element_name == "H") return; // Skip hydrogen atom
    auto indicator{(atom->indicator == ' ') ? "." : std::string(1, atom->indicator)};
    atom_object->SetElement(ChemicalDataHelper::GetElementFromString(element_name));
    atom_object->SetComponentID(atom->segment_id);
    atom_object->SetAtomID(atom_name);
    atom_object->SetResidue(
        ChemicalDataHelper::GetResidueFromString(
            string_helper::ConvertCharArrayToString(atom->residue_name), false));
    atom_object->SetIndicator(indicator);
    atom_object->SetSequenceID(atom->sequence_id);
    atom_object->SetSerialID(atom->serial_id);
    atom_object->SetChainID(std::string(1, atom->chain_id));
    if (m_displacements)
    {
        double dx, dy, dz;
        if (!(*m_displacements >> dx >> dy >> dz))
            throw std::runtime_error("Missing PDB displacement row.");
        atom->position_x += m_sigma * dx;
        atom->position_y += m_sigma * dy;
        atom->position_z += m_sigma * dz;
    }
    atom_object->SetPosition(atom->position_x, atom->position_y, atom->position_z);
    atom_object->SetOccupancy(atom->occupancy);
    atom_object->SetTemperature(atom->temperature);
    atom_object->SetSpecialAtomFlag(is_special);
    m_data_block->AddAtomObject(model_number, std::move(atom_object));
}

void PdbFormat::WriteModel(const ModelObject& model_object, std::ostream& stream, int par) {
    if (!stream) {
        throw std::runtime_error("PdbFormat::Write() failed: invalid output stream.");
    }

    for (const auto& atom_ptr : model_object.GetAtomList()) {
        const auto* atom{atom_ptr.get()};
        if (atom == nullptr) {
            continue;
        }

        const auto group_pdb{atom->GetSpecialAtomFlag() ? "HETATM" : "ATOM"};
        auto atom_name{atom->GetAtomID()};
        if (atom_name.size() > 4)
            atom_name = atom_name.substr(0, 4);
        auto component_id{atom->GetComponentID()};
        auto residue_name{component_id.substr(0, std::min<size_t>(3, component_id.size()))};
        std::string segment_id{component_id.substr(0, std::min<size_t>(4, component_id.size()))};
        if (segment_id.empty())
            segment_id = "UNK";
        auto element_symbol{ChemicalDataHelper::GetLabel(atom->GetElement())};
        if (element_symbol.size() > 2)
            element_symbol = element_symbol.substr(0, 2);

        const auto indicator{atom->GetIndicator()};
        const auto alt_loc{
            (indicator.empty() || indicator == ".") ? ' ' : indicator.front()};
        const auto chain_id{atom->GetChainID().empty() ? ' ' : atom->GetChainID().front()};
        const auto sequence_id{atom->GetSequenceID() < 0 ? 0 : atom->GetSequenceID()};
        const auto position{atom->GetPosition()};
        const auto occupancy{atom->GetOccupancy()};
        double b_factor{atom->GetTemperature()};
        if (AtomLocalPotentialView::For(*atom).IsAvailable() && AtomLocalPotentialView::For(*atom).HasJointStageModel())
        {
            b_factor = AtomLocalPotentialView::For(*atom)
                .GetJointStageModel()
                .GetDisplayParameter(par);
        }

        char line[128];
        std::snprintf(
            line,
            sizeof(line),
            "%-6s%5d %-4s%c%3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f      %-4s%2s",
            group_pdb,
            atom->GetSerialID(),
            atom_name.c_str(),
            alt_loc,
            residue_name.c_str(),
            chain_id,
            sequence_id,
            position[0],
            position[1],
            position[2],
            occupancy,
            b_factor,
            segment_id.c_str(),
            element_symbol.c_str());
        stream << line << '\n';
    }
    stream << "END\n";
    if (!stream) {
        throw std::runtime_error("PdbFormat::Write() failed while writing output.");
    }
}

PdbFormat::PDB_HEADER PdbFormat::MapToHeaderType(const std::string& name) const {
    try {
        return header_map.at(name);
    } catch (const std::exception& except) {
        Logger::Log(LogLevel::Error, "Failed to map header type: " + name);
        Logger::Log(LogLevel::Error, "Exception: " + std::string(except.what()));
        return PDB_HEADER::UNK;
    }
}
} // namespace rhbm_gem

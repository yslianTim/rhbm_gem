#include "ModelImportState.hpp"
#include "data/detail/ModelObjectParts.hpp"
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/BondObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/data/object/ChemicalComponentEntry.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#include <algorithm>
#include <unordered_set>

namespace rhbm_gem {

ModelImportState::ModelImportState() : m_component_key_system{std::make_unique<ComponentKeySystem>()},
                                       m_atom_key_system{std::make_unique<AtomKeySystem>()},
                                       m_bond_key_system{std::make_unique<BondKeySystem>()} {
}

ModelImportState::~ModelImportState() {
}

void ModelImportState::AddAtomObject(
    int model_number,
    std::unique_ptr<AtomObject> atom_object,
    std::string connection_sequence_id) {
    if (!connection_sequence_id.empty()) {
        m_atom_object_in_tuple_map[model_number][{
            atom_object->GetChainID(), atom_object->GetComponentID(),
            std::move(connection_sequence_id), atom_object->GetAtomID()}] = atom_object.get();
    }
    m_atom_object_list_map[model_number].emplace_back(std::move(atom_object));
}

void ModelImportState::AddBondObject(
    std::unique_ptr<BondObject> bond_object) {
    m_bond_object_list.emplace_back(std::move(bond_object));
}

void ModelImportState::AddEntityTypeInEntityMap(
    const std::string& entity_id, Entity entity) {
    m_entity_type_map[entity_id] = entity;
}

void ModelImportState::AddChainIDInEntityMap(
    const std::string& entity_id, const std::string& chain_id) {
    m_chain_id_list_map[entity_id].emplace_back(chain_id);
}

void ModelImportState::AddSheetRange(
    const std::string& composite_sheet_id, const SheetRange& range) {
    m_struct_sheet_range_map[composite_sheet_id] = range;
}

void ModelImportState::AddHelixRange(
    const std::string& helix_id, const HelixRange& range) {
    m_struct_helix_range_map[helix_id] = range;
}

void ModelImportState::AddElementType(const Element& element) {
    m_element_type_list.emplace_back(element);
}

void ModelImportState::AddChemicalComponentEntry(
    ComponentKey comp_key, std::unique_ptr<ChemicalComponentEntry> entry) {
    m_chemical_component_entry_map[comp_key] = std::move(entry);
}

void ModelImportState::AddComponentAtomEntry(
    ComponentKey comp_key,
    AtomKey atom_key,
    const ComponentAtomEntry& atom_entry) {
    if (auto* entry = GetChemicalComponentEntryPtr(comp_key)) {
        entry->AddComponentAtomEntry(atom_key, atom_entry);
    }
}

void ModelImportState::AddComponentBondEntry(
    ComponentKey comp_key,
    BondKey bond_key,
    const ComponentBondEntry& bond_entry) {
    if (auto* entry = GetChemicalComponentEntryPtr(comp_key)) {
        entry->AddComponentBondEntry(bond_key, bond_entry);
    }
}

void ModelImportState::SetStructureInfo(AtomObject* atom_object) {
    auto chain_id{atom_object->GetChainID()};
    auto sequence_id{atom_object->GetSequenceID()};

    for (auto& [helix_id, range] : m_struct_helix_range_map) {
        (void)helix_id;
        if (chain_id == range.chain_id_beg || chain_id == range.chain_id_end) {
            if (sequence_id >= range.seq_id_beg && sequence_id <= range.seq_id_end) {
                atom_object->SetStructure(
                    ChemicalDataHelper::GetStructureFromString(range.conf_type));
                return;
            }
        }
    }

    for (auto& [composite_sheet_id, range] : m_struct_sheet_range_map) {
        (void)composite_sheet_id;
        if (chain_id == range.chain_id_beg || chain_id == range.chain_id_end) {
            if (sequence_id >= range.seq_id_beg && sequence_id <= range.seq_id_end) {
                atom_object->SetStructure(Structure::SHEET);
                return;
            }
        }
    }

    atom_object->SetStructure(Structure::FREE);
}

std::unique_ptr<ModelObject> ModelImportState::TakeModelObject() {
    constexpr int preferred_model_number = 1;
    if (m_atom_object_list_map.empty()
        && GetPdbID().empty()
        && GetChainIDListMap().empty()
        && GetElementTypeList().empty()) {
        throw std::runtime_error("No atom model found in the input model file.");
    }

    std::vector<std::unique_ptr<AtomObject>> atom_list;
    if (!m_atom_object_list_map.empty()) {
        auto selected{m_atom_object_list_map.find(preferred_model_number)};
        if (selected == m_atom_object_list_map.end()) {
            selected = std::min_element(m_atom_object_list_map.begin(), m_atom_object_list_map.end(),
                                        [](const auto& a, const auto& b) { return a.first < b.first; });
            Logger::Log(
                LogLevel::Warning,
                "Model " + std::to_string(preferred_model_number) + " not found. Fallback to model " + std::to_string(selected->first) + ".");
        }
        atom_list = std::move(selected->second);
    }

    if (!m_bond_object_list.empty()) {
        std::unordered_set<const AtomObject*> selected_atom_set;
        selected_atom_set.reserve(atom_list.size());
        for (const auto& atom : atom_list) {
            selected_atom_set.insert(atom.get());
        }
        std::erase_if(m_bond_object_list, [&](const auto& bond) {
            return !bond || !selected_atom_set.contains(bond->GetAtomObject1())
                         || !selected_atom_set.contains(bond->GetAtomObject2());
        });
    }

    ModelObjectParts parts;
    parts.atom_list = std::move(atom_list);
    parts.bond_list = std::move(m_bond_object_list);
    parts.chain_id_list_map = std::move(m_chain_id_list_map);
    parts.chemical_component_entry_map = std::move(m_chemical_component_entry_map);
    parts.bond_key_system = std::move(m_bond_key_system);
    auto model_object{ std::make_unique<ModelObject>(AssembleModelObject(std::move(parts))) };
    model_object->SetPdbID(GetPdbID());
    model_object->SetEmdID(GetEmdID());
    model_object->SetResolution(GetResolution());
    model_object->SetResolutionMethod(GetResolutionMethod());
    return model_object;
}

const std::string& ModelImportState::GetPdbID() const {
    return m_model_id;
}

const std::string& ModelImportState::GetEmdID() const {
    return m_map_id;
}

double ModelImportState::GetResolution() const {
    double resolution_value;
    try {
        resolution_value = std::stod(m_resolution);
    } catch (const std::exception& e) {
        Logger::Log(LogLevel::Error,
                    "ModelImportState::GetResolution()" + std::string(e.what()));
        Logger::Log(LogLevel::Error,
                    "Invalid resolution value: " + m_resolution + ". Setting resolution to -1.0");
        resolution_value = -1.0;
    }
    return resolution_value;
}

const std::string& ModelImportState::GetResolutionMethod() const {
    return m_resolution_method;
}

const std::vector<Element>& ModelImportState::GetElementTypeList() const {
    return m_element_type_list;
}

const std::unordered_map<std::string, Entity>&
ModelImportState::GetEntityTypeMap() const {
    return m_entity_type_map;
}

const std::unordered_map<std::string, std::vector<std::string>>&
ModelImportState::GetChainIDListMap() const {
    return m_chain_id_list_map;
}

const std::unordered_map<int, std::vector<std::unique_ptr<AtomObject>>>&
ModelImportState::GetAtomObjectMap() const {
    return m_atom_object_list_map;
}

const std::vector<std::unique_ptr<BondObject>>& ModelImportState::GetBondObjectList() const {
    return m_bond_object_list;
}

AtomObject* ModelImportState::GetAtomObjectPtrInTuple(
    int model_number,
    const std::string& chain_id,
    const std::string& comp_id,
    const std::string& seq_id,
    const std::string& atom_id) const {
    const auto model_iter{m_atom_object_in_tuple_map.find(model_number)};
    if (model_iter == m_atom_object_in_tuple_map.end()) {
        Logger::Log(LogLevel::Warning,
                    "Model number " + std::to_string(model_number) +
                        " not found in atom object map.");
        return nullptr;
    }
    auto atom_tuple_key{std::make_tuple(chain_id, comp_id, seq_id, atom_id)};
    const auto atom_iter{model_iter->second.find(atom_tuple_key)};
    if (atom_iter == model_iter->second.end()) {
        Logger::Log(LogLevel::Warning,
                    "Atom object (" + chain_id + ", " + comp_id + ", " + seq_id + ", " + atom_id + ") not found in atom object map.");
        return nullptr;
    }
    return atom_iter->second;
}

AtomObject* ModelImportState::GetAtomObjectPtrInAnyModel(
    const std::string& chain_id,
    const std::string& comp_id,
    const std::string& seq_id,
    const std::string& atom_id,
    int& model_number) const {
    auto atom_tuple_key{std::make_tuple(chain_id, comp_id, seq_id, atom_id)};
    for (const auto& [current_model_number, atoms] : m_atom_object_in_tuple_map) {
        const auto atom_iter{atoms.find(atom_tuple_key)};
        if (atom_iter == atoms.end())
            continue;
        model_number = current_model_number;
        return atom_iter->second;
    }
    return nullptr;
}

ChemicalComponentEntry* ModelImportState::GetChemicalComponentEntryPtr(ComponentKey key) const {
    const auto entry{m_chemical_component_entry_map.find(key)};
    if (entry == m_chemical_component_entry_map.end()) {
        Logger::Log(LogLevel::Warning,
                    "Chemical component key " + std::to_string(key) +
                        " not found in chemical component map.");
        return nullptr;
    }
    return entry->second.get();
}

const ComponentBondEntry* ModelImportState::GetComponentBondEntryPtr(
    ComponentKey comp_key, BondKey bond_key) const {
    auto comp_entry_ptr{GetChemicalComponentEntryPtr(comp_key)};
    if (comp_entry_ptr == nullptr) {
        Logger::Log(LogLevel::Warning,
                    "Component bond entry (comp_key: " + std::to_string(comp_key) + ", bond_key: " + std::to_string(bond_key) + ") not found in chemical component map.");
        return nullptr;
    }
    return comp_entry_ptr->FindComponentBondEntry(bond_key);
}

bool ModelImportState::HasChemicalComponentEntry(ComponentKey comp_key) const {
    return (m_chemical_component_entry_map.find(comp_key) != m_chemical_component_entry_map.end());
}

bool ModelImportState::HasComponentBondEntry(
    ComponentKey comp_key, BondKey bond_key) const {
    const auto entry{m_chemical_component_entry_map.find(comp_key)};
    return entry != m_chemical_component_entry_map.end() && entry->second->HasComponentBondEntry(bond_key);
}

} // namespace rhbm_gem

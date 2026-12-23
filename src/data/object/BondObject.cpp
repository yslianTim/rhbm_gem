#include <rhbm_gem/data/object/BondObject.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>

namespace rhbm_gem {

BondObject::BondObject() :
    m_is_selected{ false }, m_bond_key{ 0 },
    m_bond_type{ BondType::UNK }, m_bond_order{ BondOrder::UNK },
    m_atom_serial_id_1{ 0 }, m_atom_serial_id_2{ 0 },
    m_atom_object_1{ nullptr }, m_atom_object_2{ nullptr }
{

}

BondObject::BondObject(AtomObject * atom_object_1, AtomObject * atom_object_2) :
    m_is_selected{ false }, m_bond_key{ 0 },
    m_bond_type{ BondType::UNK }, m_bond_order{ BondOrder::UNK },
    m_atom_serial_id_1{ atom_object_1->GetSerialID() },
    m_atom_serial_id_2{ atom_object_2->GetSerialID() },
    m_atom_object_1{ atom_object_1 }, m_atom_object_2{ atom_object_2 }
{
}

BondObject::~BondObject()
{

}

BondObject::BondObject(const BondObject & other) :
    m_is_selected{ other.m_is_selected }, m_bond_key{ other.m_bond_key },
    m_bond_type{ other.m_bond_type }, m_bond_order{ other.m_bond_order },
    m_atom_serial_id_1{ other.m_atom_serial_id_1 },
    m_atom_serial_id_2{ other.m_atom_serial_id_2 },
    m_atom_object_1{ other.m_atom_object_1 }, m_atom_object_2{ other.m_atom_object_2 }
{
}

} // namespace rhbm_gem

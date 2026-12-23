#pragma once

#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>
#include <rhbm_gem/utils/domain/ComponentKeySystem.hpp>
#include <rhbm_gem/utils/domain/AtomKeySystem.hpp>
#include <rhbm_gem/utils/domain/BondKeySystem.hpp>

namespace rhbm_gem {

class AtomObject;
class BondObject;
class ModelAnalysisData;
class ModelObject;

class BondObject
{
    bool m_is_selected;
    bool m_is_special_bond;
    BondKey m_bond_key;
    BondType m_bond_type;
    BondOrder m_bond_order;
    int m_atom_serial_id_1;
    int m_atom_serial_id_2;
    AtomObject * m_atom_object_1;
    AtomObject * m_atom_object_2;

public:
    BondObject();
    explicit BondObject(AtomObject * atom_object_1, AtomObject * atom_object_2);
    ~BondObject();
    BondObject(const BondObject & other);

    void SetSpecialBondFlag(bool value) { m_is_special_bond = value; }
    void SetBondKey(BondKey value) { m_bond_key = value; }
    void SetBondType(BondType value) { m_bond_type = value; }
    void SetBondOrder(BondOrder value) { m_bond_order = value; }
    int GetAtomSerialID1() const { return m_atom_serial_id_1; }
    int GetAtomSerialID2() const { return m_atom_serial_id_2; }
    BondKey GetBondKey() const { return m_bond_key; }
    BondType GetBondType() const { return m_bond_type; }
    BondOrder GetBondOrder() const { return m_bond_order; }
    bool GetSpecialBondFlag() const { return m_is_special_bond; }
    AtomObject * GetAtomObject1() const { return m_atom_object_1; }
    AtomObject * GetAtomObject2() const { return m_atom_object_2; }

private:
    friend class ModelAnalysisData;
    friend class ModelObject;

    void SetSelectedFlag(bool value) { m_is_selected = value; }
};

} // namespace rhbm_gem

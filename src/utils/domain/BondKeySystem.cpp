#include <rhbm_gem/utils/domain/BondKeySystem.hpp>
#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#include <limits>
#include <unordered_set>

const BondKey BondKeySystem::k_dynamic_base{ 10000 };
const BondKey BondKeySystem::k_max_key{ std::numeric_limits<BondKey>::max() };

BondKeySystem::BondKeySystem() :
    m_next_dynamic_key{ k_dynamic_base }
{
    for (const auto & [bond_id, link] : ChemicalDataHelper::GetLinkMap())
    {
        auto bond_key{ static_cast<BondKey>(link) };
        m_id_to_key_map.emplace(bond_id, bond_key);
        m_key_to_id_map.emplace(bond_key, std::string{bond_id});
    }
}

BondKeySystem::BondKeySystem(const BondKeySystem & other) :
    m_next_dynamic_key{ other.m_next_dynamic_key },
    m_id_to_key_map{ other.m_id_to_key_map },
    m_key_to_id_map{ other.m_key_to_id_map }
{
}

BondKeySystem::~BondKeySystem()
{
}

void BondKeySystem::RegisterBond(
    const std::string & bond_id)
{
    std::lock_guard<std::mutex> lock(m_mutex);
    if (m_id_to_key_map.find(bond_id) != m_id_to_key_map.end()) return;
    if (m_next_dynamic_key >= k_max_key)
    {
        Logger::Log(LogLevel::Warning,
            "BondKeySystem::RegisterComponent() - Bond key overflow for " + bond_id
            + ", avoiding register new atom key duw to maximum key reached."
        );
        return;
    }
    BondKey new_bond_key{ m_next_dynamic_key++ };
    m_id_to_key_map[bond_id] = new_bond_key;
    m_key_to_id_map[new_bond_key] = bond_id;
}

void BondKeySystem::RegisterBond(
    const std::string & atom_id_1, const std::string & atom_id_2)
{
    auto bond_id{ BuildBondIdFromAtomIdPair(atom_id_1, atom_id_2) };
    RegisterBond(bond_id);
}

void BondKeySystem::RegisterBond(
    const std::string & bond_id, BondKey bond_key)
{
    std::lock_guard<std::mutex> lock(m_mutex);
    if (m_id_to_key_map.find(bond_id) != m_id_to_key_map.end()) return;
    m_id_to_key_map[bond_id] = bond_key;
    m_key_to_id_map[bond_key] = bond_id;
}

BondKey BondKeySystem::GetBondKey(
    const std::string & bond_id)
{
    std::lock_guard<std::mutex> lock(m_mutex);
    const auto found{ m_id_to_key_map.find(bond_id) };
    if (found == m_id_to_key_map.end())
    {
        static std::mutex unknown_mutex;
        static std::unordered_set<std::string> unknown_ids;
        std::lock_guard<std::mutex> guard(unknown_mutex);
        if (unknown_ids.insert(bond_id).second)
        {
            Logger::Log(LogLevel::Warning,
                "BondKeySystem::GetBondKey() - Unknown bond id: [" + bond_id + "]");
        }
        return static_cast<BondKey>(0);
    }
    return found->second;
}

BondKey BondKeySystem::GetBondKey(
    const std::string & atom_id_1, const std::string & atom_id_2)
{
    auto bond_id{ BuildBondIdFromAtomIdPair(atom_id_1, atom_id_2) };
    return GetBondKey(bond_id);
}

std::string BondKeySystem::GetBondId(BondKey bond_key)
{
    std::lock_guard<std::mutex> lock(m_mutex);
    const auto found{ m_key_to_id_map.find(bond_key) };
    if (found == m_key_to_id_map.end())
    {
        Logger::Log(LogLevel::Warning, 
            "BondKeySystem::GetBondId() - Unknown bond key: "+ std::to_string(bond_key));
        return "UNK";
    }
    return found->second;
}

bool BondKeySystem::IsRegistedBond(
    const std::string & atom_id_1, const std::string & atom_id_2) const
{
    auto bond_id{ BuildBondIdFromAtomIdPair(atom_id_1, atom_id_2) };
    return m_id_to_key_map.contains(bond_id);
}

std::string BondKeySystem::BuildBondIdFromAtomIdPair(
    const std::string & atom_id_1, const std::string & atom_id_2) const
{
    return atom_id_1 +"_"+ atom_id_2;
}

#pragma once

#include <optional>
#include <vector>
#include <unordered_map>

#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>

enum class ChargeTable { Buried, Helix, Sheet, Amber95 };

enum class ChargeLookupStatus
{
    Found,
    UnsupportedResidue,
    UnsupportedStructure,
    UnsupportedSpot,
    TableDataMismatch
};

struct ChargeLookupResult
{
    std::optional<double> charge{};
    std::optional<ChargeTable> table{};
    ChargeLookupStatus status{ ChargeLookupStatus::Found };
};

class ComponentHelper
{
    static const std::unordered_map<Residue, std::vector<Spot>> m_spot_map;
    static const std::unordered_map<Residue, std::vector<Link>> m_link_map;
    static const std::unordered_map<Residue, std::vector<double>> m_amber95_partial_charge_map;
    static const std::unordered_map<Residue, std::vector<double>> m_buried_partial_charge_map;
    static const std::unordered_map<Residue, std::vector<double>> m_helix_partial_charge_map;
    static const std::unordered_map<Residue, std::vector<double>> m_sheet_partial_charge_map;

public:
    ComponentHelper() = default;
    ~ComponentHelper() = default;

    static ChargeLookupResult LookupPartialCharge(
        Residue residue, Spot spot, Structure structure, bool use_amber_table=false);
    static const std::vector<Link> & GetLinkList(Residue residue);

};

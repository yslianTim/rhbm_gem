#pragma once

#include <cstdint>
#include <tuple>
#include <type_traits>

#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>
#include <rhbm_gem/utils/domain/ComponentKeySystem.hpp>
#include <rhbm_gem/utils/domain/AtomKeySystem.hpp>

static_assert(std::is_same_v<GroupKey, uint64_t>);
static_assert(std::is_same_v<ComponentKey, uint8_t>);
static_assert(std::is_same_v<AtomKey, uint16_t>);

struct KeyPackerComponentAtomClass
{
    // Bits allocation
    // ┌─0~7─ComponentKey─┐┌─8~23─AtomKey─┐
    // | 8 bits           || 16 bits      |
    static GroupKey Pack(ComponentKey component_key, AtomKey atom_key)
    {
        return static_cast<GroupKey>(component_key)
            | (static_cast<GroupKey>(atom_key)      <<  8);
    }

    static std::tuple<ComponentKey, AtomKey> Unpack(GroupKey key)
    {
        constexpr GroupKey mask_8bit { 0xFF };
        constexpr GroupKey mask_16bit{ 0xFFFF };
        auto component_key{ static_cast<ComponentKey>( (key      ) & mask_8bit)  };
        auto atom_key{      static_cast<AtomKey>(      (key >>  8) & mask_16bit) };
        return { component_key, atom_key };
    }
};

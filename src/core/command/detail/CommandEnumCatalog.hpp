#pragma once

#include <rhbm_gem/core/CommandTypes.hpp>

#include <array>
#include <cstddef>
#include <string_view>

namespace rhbm_gem::core::command_internal {

template <typename EnumType, std::size_t AliasCount>
struct CommandEnumDefinition
{
    EnumType value;
    std::string_view binding_token;
    std::array<std::string_view, AliasCount> cli_aliases;
};

template <typename EnumType>
struct CommandEnumTraits;

template <>
struct CommandEnumTraits<PainterType>
{
    inline static constexpr std::array<CommandEnumDefinition<PainterType, 2>, 6> kOptions{{
        { PainterType::GAUS, "GAUS", { "0", "gaus" } },
        { PainterType::ATOM, "ATOM", { "4", "atom" } },
        { PainterType::COMPARISON, "COMPARISON", { "2", "comparison" } },
        { PainterType::DEMO, "DEMO", { "3", "demo" } },
        { PainterType::SIGNAL, "SIGNAL", { "5", "signal" } },
        { PainterType::COLLECTIVE, "COLLECTIVE", { "6", "collective" } }
    }};
};

template <>
struct CommandEnumTraits<PotentialModel>
{
    inline static constexpr std::array<CommandEnumDefinition<PotentialModel, 2>, 3> kOptions{{
        { PotentialModel::SINGLE_GAUS, "SINGLE_GAUS", { "0", "single" } },
        { PotentialModel::FIVE_GAUS_CHARGE, "FIVE_GAUS_CHARGE", { "1", "five" } },
        { PotentialModel::SINGLE_GAUS_USER, "SINGLE_GAUS_USER", { "2", "user" } }
    }};
};

template <>
struct CommandEnumTraits<PartialCharge>
{
    inline static constexpr std::array<CommandEnumDefinition<PartialCharge, 2>, 3> kOptions{{
        { PartialCharge::NEUTRAL, "NEUTRAL", { "0", "neutral" } },
        { PartialCharge::PARTIAL, "PARTIAL", { "1", "partial" } },
        { PartialCharge::AMBER, "AMBER", { "2", "amber" } }
    }};
};

template <>
struct CommandEnumTraits<SphereSamplingMethod>
{
    inline static constexpr std::array<
        CommandEnumDefinition<SphereSamplingMethod, 2>, 2> kOptions{{
        { SphereSamplingMethod::FibonacciDeterministic,
            "FIBONACCI_DETERMINISTIC",
            { "2", "fibonacci" } },
        { SphereSamplingMethod::SpiralDeterministic,
            "SPIRAL_DETERMINISTIC",
            { "3", "spiral" } }
    }};
};

} // namespace rhbm_gem::core::command_internal

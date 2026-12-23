#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <future>
#include <vector>

#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/ComponentHelper.hpp>
#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>

TEST(ComponentHelperTest, AlanineChargesMatchEachTable)
{
    constexpr std::array spots{ Spot::C, Spot::CA, Spot::N, Spot::O, Spot::CB };
    const auto check = [&](Structure structure, bool amber, const std::array<double, 5> & expected)
    {
        for (std::size_t i = 0; i < spots.size(); ++i)
        {
            const auto result{ ComponentHelper::LookupPartialCharge(Residue::ALA, spots[i], structure, amber) };
            ASSERT_TRUE(result.charge);
            EXPECT_DOUBLE_EQ(*result.charge, expected[i]);
        }
    };
    check(Structure::FREE, false, { 0.560, 0.267, -0.592, -0.673, -0.392 });
    check(Structure::SHEET, false, { 0.562, 0.264, -0.588, -0.661, -0.380 });
    for (const auto structure : { Structure::HELX_P, Structure::HELX_RH_PP_P })
        check(structure, false, { 0.559, 0.272, -0.598, -0.701, -0.400 });
    check(Structure::FREE, true, { 0.597, 0.034, -0.416, -0.568, -0.183 });
}

TEST(ComponentHelperTest, LookupIsIndependentOfStructureAndTableCallOrder)
{
    std::array structures{ Structure::FREE, Structure::HELX_P, Structure::SHEET, Structure::BEND, Structure::TURN_P };
    for (int pass = 0; pass < 2; ++pass)
    {
        for (const auto structure : structures)
        {
            const auto amber{ ComponentHelper::LookupPartialCharge(Residue::ALA, Spot::O, structure, true) };
            ASSERT_TRUE(amber.charge);
            EXPECT_DOUBLE_EQ(*amber.charge, -0.568);
            const auto result{ ComponentHelper::LookupPartialCharge(Residue::ALA, Spot::O, structure) };
            if (structure == Structure::BEND || structure == Structure::TURN_P)
            {
                EXPECT_EQ(result.status, ChargeLookupStatus::UnsupportedStructure);
                EXPECT_FALSE(result.charge);
                EXPECT_FALSE(result.table);
            }
            else
            {
                ASSERT_TRUE(result.charge);
                EXPECT_EQ(result.status, ChargeLookupStatus::Found);
                EXPECT_DOUBLE_EQ(*result.charge,
                    structure == Structure::FREE ? -0.673 : structure == Structure::SHEET ? -0.661 : -0.701);
            }
        }
        std::reverse(structures.begin(), structures.end());
    }
}

TEST(ComponentHelperTest, EveryChargeTableMatchesTheOriginalSpotValues)
{
    // Number of heavy atoms per amino acid in Residue order, from ALA through VAL.
    constexpr std::array<std::size_t, 20> expected_counts{
        5, 11, 8, 8, 6, 9, 9, 4, 10, 8, 8, 9, 8, 11, 7, 6, 7, 14, 12, 7 };
    std::vector<Spot> spots;
    for (const auto & entry : ChemicalDataHelper::GetSpotMap()) spots.push_back(entry.second);
    std::sort(spots.begin(), spots.end());

    // FNV-1a over the original tables in residue and spot order, low byte first.
    std::array<std::uint64_t, 4> hashes;
    hashes.fill(14695981039346656037ull);
    const auto add = [](std::uint64_t & hash, std::uint64_t word)
    {
        for (int byte = 0; byte < 8; ++byte)
        {
            hash ^= word & 255u;
            hash *= 1099511628211ull;
            word >>= 8;
        }
    };
    for (int id = static_cast<int>(Residue::ALA); id <= static_cast<int>(Residue::VAL); ++id)
    {
        const auto residue{ static_cast<Residue>(id) };
        std::size_t count{};
        for (const auto spot : spots)
        {
            const auto first{ ComponentHelper::LookupPartialCharge(residue, spot, Structure::FREE) };
            const bool present{ first.status == ChargeLookupStatus::Found };
            if (present) ++count;
            for (const auto structure : { Structure::FREE, Structure::HELX_RH_PP_P, Structure::SHEET })
            {
                for (const bool amber : { false, true })
                {
                    const auto result{ ComponentHelper::LookupPartialCharge(residue, spot, structure, amber) };
                    ASSERT_EQ(result.table, amber ? ChargeTable::Amber95
                        : structure == Structure::FREE ? ChargeTable::Buried
                        : structure == Structure::SHEET ? ChargeTable::Sheet : ChargeTable::Helix);
                    ASSERT_EQ(result.status, present ? ChargeLookupStatus::Found : ChargeLookupStatus::UnsupportedSpot)
                        << ChemicalDataHelper::GetLabel(residue) << " " << static_cast<int>(spot);
                    ASSERT_EQ(result.charge.has_value(), present);
                    if (!present) continue;
                    EXPECT_TRUE(std::isfinite(*result.charge));
                    if (amber && structure != Structure::FREE) continue;
                    auto & hash = hashes.at(static_cast<std::size_t>(*result.table));
                    add(hash, static_cast<std::uint64_t>(residue));
                    add(hash, static_cast<std::uint64_t>(spot));
                    add(hash, std::bit_cast<std::uint64_t>(*result.charge));
                }
            }
        }
        EXPECT_EQ(count, expected_counts.at(static_cast<std::size_t>(residue) - 1)) << ChemicalDataHelper::GetLabel(residue);
    }
    EXPECT_EQ(hashes[0], 11120707498625258254ull);
    EXPECT_EQ(hashes[1], 12533815830937593972ull);
    EXPECT_EQ(hashes[2], 4139195674392081402ull);
    EXPECT_EQ(hashes[3], 10589198323287882129ull);
}

TEST(ComponentHelperTest, LookupDistinguishesZeroFromMissingCharge)
{
    const auto zero{ ComponentHelper::LookupPartialCharge(Residue::VAL, Spot::CB, Structure::SHEET) };
    ASSERT_TRUE(zero.charge);
    EXPECT_DOUBLE_EQ(*zero.charge, 0.0);
    EXPECT_EQ(zero.status, ChargeLookupStatus::Found);
    for (const bool amber : { false, true })
    {
        const auto unknown{ ComponentHelper::LookupPartialCharge(Residue::UNK, Spot::O, Structure::FREE, amber) };
        EXPECT_FALSE(unknown.charge);
        EXPECT_EQ(unknown.table, amber ? ChargeTable::Amber95 : ChargeTable::Buried);
        EXPECT_EQ(unknown.status, ChargeLookupStatus::UnsupportedResidue);
    }
    const auto missing{ ComponentHelper::LookupPartialCharge(Residue::ALA, Spot::UNK, Structure::FREE) };
    EXPECT_FALSE(missing.charge);
    EXPECT_EQ(missing.status, ChargeLookupStatus::UnsupportedSpot);
}

TEST(ComponentHelperTest, ConcurrentLookupsDoNotShareMutableState)
{
    std::vector<std::future<bool>> workers;
    for (const auto structure : { Structure::FREE, Structure::HELX_P, Structure::SHEET })
    {
        workers.emplace_back(std::async(std::launch::async, [structure]
        {
            for (int repeat = 0; repeat < 1000; ++repeat)
            {
                const bool amber{ repeat % 2 == 0 };
                const auto expected{ amber ? -0.568
                    : structure == Structure::FREE ? -0.673 : structure == Structure::SHEET ? -0.661 : -0.701 };
                const auto result{ ComponentHelper::LookupPartialCharge(Residue::ALA, Spot::O, structure, amber) };
                if (result.charge != expected) return false;
            }
            return true;
        }));
    }
    for (auto & worker : workers) EXPECT_TRUE(worker.get());
}

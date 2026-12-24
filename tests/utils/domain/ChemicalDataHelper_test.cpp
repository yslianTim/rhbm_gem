#include <gtest/gtest.h>
#include <algorithm>
#include <thread>
#include <unordered_set>
#include <utility>

#include <rhbm_gem/utils/domain/AtomKeySystem.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>
#include <rhbm_gem/utils/domain/StringHelper.hpp>

class ChemicalDataHelperTest : public ::testing::Test {
  protected:
    LogLevel m_prev_level{};
    void SetUp() override {
        m_prev_level = Logger::GetLogLevel();
        Logger::SetLogLevel(LogLevel::Error);
    }

    void TearDown() override {
        Logger::SetLogLevel(m_prev_level);
    }
};

TEST_F(ChemicalDataHelperTest, BasicChecks) {
    EXPECT_EQ(ChemicalDataHelper::GetStandardAminoAcidList().size(),
              ChemicalDataHelper::GetStandardAminoAcidCount());
}

using ElementAtomicPair = std::pair<Element, int>;

class ChemicalDataHelperAtomicNumberTest : public ChemicalDataHelperTest,
                                           public ::testing::WithParamInterface<ElementAtomicPair> {
};

TEST_P(ChemicalDataHelperAtomicNumberTest, ReturnsExpectedAtomicNumber) {
    const auto [element, atomic_number]{GetParam()};
    EXPECT_EQ(atomic_number, ChemicalDataHelper::GetAtomicNumber(element));
}

INSTANTIATE_TEST_SUITE_P(AtomicNumberPairs, ChemicalDataHelperAtomicNumberTest,
                         ::testing::Values(
                             ElementAtomicPair{Element::HYDROGEN, 1},
                             ElementAtomicPair{Element::HELIUM, 2},
                             ElementAtomicPair{Element::LITHIUM, 3},
                             ElementAtomicPair{Element::BERYLLIUM, 4},
                             ElementAtomicPair{Element::BORON, 5},
                             ElementAtomicPair{Element::CARBON, 6},
                             ElementAtomicPair{Element::NITROGEN, 7},
                             ElementAtomicPair{Element::OXYGEN, 8},
                             ElementAtomicPair{Element::FLUORINE, 9},
                             ElementAtomicPair{Element::NEON, 10},
                             ElementAtomicPair{Element::SODIUM, 11},
                             ElementAtomicPair{Element::MAGNESIUM, 12},
                             ElementAtomicPair{Element::ALUMINUM, 13},
                             ElementAtomicPair{Element::SILICON, 14},
                             ElementAtomicPair{Element::PHOSPHORUS, 15},
                             ElementAtomicPair{Element::SULFUR, 16},
                             ElementAtomicPair{Element::CHLORINE, 17},
                             ElementAtomicPair{Element::ARGON, 18},
                             ElementAtomicPair{Element::POTASSIUM, 19},
                             ElementAtomicPair{Element::CALCIUM, 20},
                             ElementAtomicPair{Element::SCANDIUM, 21},
                             ElementAtomicPair{Element::TITANIUM, 22},
                             ElementAtomicPair{Element::VANADIUM, 23},
                             ElementAtomicPair{Element::CHROMIUM, 24},
                             ElementAtomicPair{Element::MANGANESE, 25},
                             ElementAtomicPair{Element::IRON, 26},
                             ElementAtomicPair{Element::COBALT, 27},
                             ElementAtomicPair{Element::NICKEL, 28},
                             ElementAtomicPair{Element::COPPER, 29},
                             ElementAtomicPair{Element::ZINC, 30}));

TEST_F(ChemicalDataHelperTest, InvalidElementReturnsZero) {
    EXPECT_EQ(0, ChemicalDataHelper::GetAtomicNumber(Element::UNK));
}

TEST_F(ChemicalDataHelperTest, StandardResidueList) {
    const auto& residue_list{ChemicalDataHelper::GetStandardAminoAcidList()};
    EXPECT_EQ(20u, residue_list.size());
    EXPECT_TRUE(std::find(residue_list.begin(), residue_list.end(), Residue::ALA) != residue_list.end());
}

TEST_F(ChemicalDataHelperTest, ElementLabelsRoundTripAsUppercaseSymbols) {
    const auto& labels{ChemicalDataHelper::GetElementLabelMap()};
    EXPECT_EQ(91u, labels.size()); // 90 elements plus UNK
    for (const auto& [element, label] : labels) {
        if (element == Element::UNK) continue;
        auto symbol{label};
        rhbm_gem::string_helper::ToUpperCase(symbol);
        EXPECT_EQ(element, ChemicalDataHelper::GetElementFromString(symbol)) << symbol;
    }
}

TEST_F(ChemicalDataHelperTest, ElementLabelMapIncludesHydrogen) {
    const auto& label_map{ChemicalDataHelper::GetElementLabelMap()};
    auto iter{label_map.find(Element::HYDROGEN)};
    ASSERT_NE(iter, label_map.end());
    EXPECT_EQ("H", iter->second);
}

TEST_F(ChemicalDataHelperTest, IsStandardElement) {
    for (auto element : {Element::HYDROGEN, Element::CARBON, Element::NITROGEN,
                         Element::OXYGEN, Element::SULFUR}) {
        EXPECT_TRUE(ChemicalDataHelper::IsStandardElement(element)) << static_cast<int>(element);
    }
    EXPECT_FALSE(ChemicalDataHelper::IsStandardElement(Element::ZINC));
    EXPECT_FALSE(ChemicalDataHelper::IsStandardElement(Element::PHOSPHORUS));
}

TEST_F(ChemicalDataHelperTest, IsStandardAminoAcid) {
    for (auto residue : ChemicalDataHelper::GetStandardAminoAcidList()) {
        EXPECT_TRUE(ChemicalDataHelper::IsStandardAminoAcid(residue))
            << static_cast<int>(residue);
    }
    EXPECT_FALSE(ChemicalDataHelper::IsStandardAminoAcid(Residue::UNK));
}

TEST_F(ChemicalDataHelperTest, MapsKnownStringsToEnums) {
    EXPECT_EQ(ChemicalDataHelper::GetSpotFromString("OP1"), Spot::OP1);
    EXPECT_EQ(ChemicalDataHelper::GetSpotFromString("OP2"), Spot::OP2);
    EXPECT_EQ(ChemicalDataHelper::GetSpotFromString("OP3"), Spot::OP3);
    EXPECT_EQ(ChemicalDataHelper::GetLabel(Spot::HH2), "HH2");
    EXPECT_EQ(ChemicalDataHelper::GetLabel(Spot::HH21), "HH21");
    EXPECT_EQ(ChemicalDataHelper::GetLabel(Spot::HH22), "HH22");
    EXPECT_EQ(ChemicalDataHelper::GetResidueFromString("ALA"), Residue::ALA);
    EXPECT_EQ(ChemicalDataHelper::GetElementFromString("H"), Element::HYDROGEN);
    EXPECT_EQ(ChemicalDataHelper::GetStructureFromString("BEND"), Structure::BEND);
    EXPECT_EQ(ChemicalDataHelper::GetEntityFromString("polymer"), Entity::POLYMER);
}

TEST_F(ChemicalDataHelperTest, SugarHydrogensHaveDistinctStableKeysAndLabels) {
    EXPECT_EQ(static_cast<AtomKey>(Spot::H2p), 32);
    EXPECT_EQ(static_cast<AtomKey>(Spot::H4p), 34);
    EXPECT_EQ(ChemicalDataHelper::GetSpotFromString("H2'"), Spot::H2p);
    EXPECT_EQ(ChemicalDataHelper::GetSpotFromString("H4'"), Spot::H4p);
    EXPECT_EQ(ChemicalDataHelper::GetLabel(Spot::H2p), "H2'");
    EXPECT_EQ(ChemicalDataHelper::GetLabel(Spot::H4p), "H4'");
}

TEST_F(ChemicalDataHelperTest, BuiltInAtomKeysMatchSpotsAndAreUnique) {
    AtomKeySystem keys;
    std::unordered_set<AtomKey> seen;
    for (const auto & [name, spot] : ChemicalDataHelper::GetSpotMap()) {
        const auto key = keys.GetAtomKey(std::string{name});
        EXPECT_EQ(key, static_cast<AtomKey>(spot)) << name;
        EXPECT_TRUE(seen.insert(key).second) << name << " shares atom key " << key;
    }
}

TEST_F(ChemicalDataHelperTest, MapsUnknownStringsToUNK) {
    EXPECT_EQ(ChemicalDataHelper::GetResidueFromString("XXX"), Residue::UNK);
    EXPECT_EQ(ChemicalDataHelper::GetElementFromString("Q"), Element::UNK);
    EXPECT_EQ(ChemicalDataHelper::GetStructureFromString("XXX"), Structure::UNK);
    EXPECT_EQ(ChemicalDataHelper::GetEntityFromString("XXX"), Entity::UNK);
}

TEST_F(ChemicalDataHelperTest, UnknownNamesWarnOncePerTypeAndThreadEvenAfterSilentLookup) {
    Logger::SetLogLevel(LogLevel::Warning);
    testing::internal::CaptureStderr();
    for (int i = 0; i < 2; ++i) {
        std::thread worker([] {
            ChemicalDataHelper::GetResidueFromString("UNLISTED", false);
            ChemicalDataHelper::GetResidueFromString("UNLISTED");
            ChemicalDataHelper::GetElementFromString("UNLISTED");
            ChemicalDataHelper::GetElementFromString("UNLISTED");
        });
        worker.join();
    }
    const std::string warning{ "[Warning] ChemicalDataHelper::GetElementFromString - Unknown string: UNLISTED\n" };
    EXPECT_EQ(testing::internal::GetCapturedStderr(), warning + warning);
}

TEST_F(ChemicalDataHelperTest, KnownResidueReturnsLabel) {
    EXPECT_EQ(ChemicalDataHelper::GetLabel(Residue::ALA), "ALA");
}

TEST_F(ChemicalDataHelperTest, KnownElementReturnsLabel) {
    EXPECT_EQ(ChemicalDataHelper::GetLabel(Element::CARBON), "C");
}

TEST_F(ChemicalDataHelperTest, ResidueUNKReturnsLabel) {
    EXPECT_EQ(ChemicalDataHelper::GetLabel(Residue::UNK), "UNK");
}

TEST_F(ChemicalDataHelperTest, UnknownResidueReturnsQuestionMark) {
    EXPECT_EQ(ChemicalDataHelper::GetLabel(static_cast<Residue>(255)), "?");
}

TEST_F(ChemicalDataHelperTest, UnknownElementReturnsQuestionMark) {
    EXPECT_EQ(ChemicalDataHelper::GetLabel(static_cast<Element>(255)), "?");
    EXPECT_EQ(ChemicalDataHelper::GetLabel(Element::UNK), "UNK");
}

TEST_F(ChemicalDataHelperTest, ElementDisplayAttributes) {
    EXPECT_NE(1, ChemicalDataHelper::GetDisplayColor(Element::CARBON));
    EXPECT_NE(1, ChemicalDataHelper::GetDisplayMarker(Element::CARBON));
    EXPECT_EQ(1, ChemicalDataHelper::GetDisplayColor(Element::UNK));
    EXPECT_EQ(1, ChemicalDataHelper::GetDisplayMarker(Element::UNK));
}

TEST_F(ChemicalDataHelperTest, ConversionHelpersReturnUnkForUnknownStrings) {
    const std::string unknown{"unknown"};
    EXPECT_EQ(Residue::UNK, ChemicalDataHelper::GetResidueFromString(unknown));
    EXPECT_EQ(Element::UNK, ChemicalDataHelper::GetElementFromString(unknown));
    EXPECT_EQ(Structure::UNK, ChemicalDataHelper::GetStructureFromString(unknown));
    EXPECT_EQ(Entity::UNK, ChemicalDataHelper::GetEntityFromString(unknown));
}

#include <gtest/gtest.h>

#include "core/classifier/AtomEmbeddingFeatures.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace rhbm_gem::core::classifier {

namespace {

constexpr double kInverseMadFactor{ 1.0 / 1.482602218505602 };


std::optional<PreparedAtomEmbeddingInput> PrepareColumns(
    std::span<const double> first, std::string & error, std::span<const double> second = {})
{
    std::vector<AtomEmbeddingFeatureRow> rows(first.size());
    std::vector<std::unique_ptr<AtomObject>> atoms;
    for (std::size_t row = 0; row < rows.size(); ++row)
    {
        auto atom{ std::make_unique<AtomObject>() };
        const auto serial{ static_cast<int>(row + 1) };
        atom->SetSerialID(serial);
        atoms.push_back(std::move(atom));
        rows[row].serial_id = serial;
        rows[row].features[0] = first[row];
        rows[row].features[1] = second.empty() ? 0.0 : second[row];
        rows[row].features[3] = std::numeric_limits<double>::max();
    }
    const ModelObject model{ std::move(atoms) };
    return BuildAndStandardizeInput(model, std::move(rows), "mad-fixture", 4, error);
}

} // namespace

TEST(AtomEmbeddingFeaturesTest, FiltersRequiredFeaturesAndUsesMadScalingInRowOrder)
{
    constexpr auto missing{ std::numeric_limits<double>::quiet_NaN() };
    const std::array feature_values{
        std::array{ 1.0, 8.0, missing, 9.0, 10.0, 2.0, 3.0, 2.0, -1.0 },
        std::array{ 50.0, 5.0, 0.0, missing, 10.0, 2.0, 3.0, missing, -1.0 },
        std::array{ 3.0, 8.0, 1.0, 3.0, 10.0, 2.0, 3.0, 2.0, 0.0 },
        std::array{ 5.0, 8.0, 2.0, 6.0, 10.0, 2.0, 3.0, 3.0, -1.0 },
        std::array{ 1.0, 8.0, 3.0, 9.0, 10.0, 2.0, 3.0, 4.0, 1.0 },
    };
    std::vector<std::unique_ptr<AtomObject>> atoms;
    std::vector<AtomEmbeddingFeatureRow> rows;
    for (std::size_t index = 0; index < feature_values.size(); ++index)
    {
        const auto serial_id{ static_cast<int>(index + 1) };
        auto atom{ std::make_unique<AtomObject>() };
        atom->SetSerialID(serial_id);
        atom->SetElement(index == 1 ? Element::NITROGEN : Element::CARBON);
        atoms.push_back(std::move(atom));
        AtomEmbeddingFeatureRow row;
        row.serial_id = serial_id;
        row.residue = "ALA";
        row.spot = "CA";
        row.features = feature_values[index];
        rows.push_back(std::move(row));
    }
    rows[1].unavailable_reasons[FeatureIndex(AtomEmbeddingFeature::TailPeelingRatio)] = "fixture-tail-missing";
    auto atom_without_features{ std::make_unique<AtomObject>() };
    atom_without_features->SetSerialID(6);
    atom_without_features->SetElement(Element::OXYGEN);
    atoms.push_back(std::move(atom_without_features));
    const ModelObject model{ std::move(atoms) };

    std::string error;
    const auto prepared{ BuildAndStandardizeInput(model, std::move(rows), "fixture", 15, error) };
    ASSERT_TRUE(prepared) << error;
    EXPECT_EQ(prepared->effective_neighbors, 2);
    EXPECT_EQ(prepared->excluded_rows, 2u);
    EXPECT_EQ(prepared->availability[FeatureIndex(AtomEmbeddingFeature::SignalPeelingRatio)].unavailable, 1u);
    EXPECT_EQ(prepared->availability[FeatureIndex(AtomEmbeddingFeature::TailPeelingRatio)].reasons.at("fixture-tail-missing"), 1u);
    EXPECT_EQ(prepared->availability[FeatureIndex(AtomEmbeddingFeature::RelativeMagnitude)].unavailable, 1u);
    EXPECT_EQ(prepared->constant_features, (std::vector<std::string_view>{
        "distance to closest neighbor", "relative amplitude", "relative width", "global-scale normalized charge" }));
    EXPECT_EQ(GetAtomEmbeddingFeatureNames(), (std::vector<std::string_view>{
        "neighbor distance sum in 2A", "distance to closest neighbor", "signal peeling ratio", "tail peeling ratio",
        "relative amplitude", "relative width", "global-scale normalized charge",
        "relative integrated magnitude", "integral charge fraction" }));

    ASSERT_EQ(prepared->feature_rows.size(), 3u);
    EXPECT_EQ(prepared->elements, (std::vector<Element>{ Element::CARBON, Element::CARBON, Element::CARBON }));
    EXPECT_EQ(prepared->feature_rows[0].serial_id, 3);
    EXPECT_EQ(prepared->feature_rows[1].serial_id, 4);
    EXPECT_EQ(prepared->feature_rows[2].serial_id, 5);
    EXPECT_DOUBLE_EQ(prepared->feature_rows.front().features[2],1.0);

    const auto z{ kInverseMadFactor };
    const std::array expected{
        0.0, 0.0, -z, -z, 0.0, 0.0, 0.0, -z, 0.0,
        z, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -z,
        -z, 0.0, z, z, 0.0, 0.0, 0.0, z, z,
    };
    EXPECT_EQ(prepared->features.column_count, kAtomEmbeddingFeatureCount);
    ASSERT_EQ(prepared->features.values.size(), expected.size());
    for (std::size_t index = 0; index < expected.size(); ++index)
    {
        EXPECT_NEAR(prepared->features.values[index], expected[index], 1e-15);
    }
}

TEST(AtomEmbeddingFeaturesTest, StandardizesOverTheFiniteDoubleRange)
{
    constexpr double largest{ std::numeric_limits<double>::max() };
    constexpr double smallest{ std::numeric_limits<double>::denorm_min() };
    const double adjacent{ std::nextafter(largest, 0.0) };
    const std::array opposite_extremes{ -largest, 0.0, largest };
    const std::array adjacent_extremes{ std::nextafter(adjacent, 0.0), adjacent, largest };
    const std::array subnormals{ smallest, 2 * smallest, 3 * smallest };
    std::vector<std::unique_ptr<AtomObject>> atoms;
    std::vector<AtomEmbeddingFeatureRow> rows(opposite_extremes.size());
    for (std::size_t row = 0; row < rows.size(); ++row)
    {
        rows[row].serial_id = static_cast<int>(row + 1);
        rows[row].features = { opposite_extremes[row], adjacent_extremes[row], subnormals[row],
            subnormals[row], 0.0, 0.0, 0.0 };
        auto atom{ std::make_unique<AtomObject>() };
        atom->SetSerialID(rows[row].serial_id);
        atoms.push_back(std::move(atom));
    }
    const ModelObject model{ std::move(atoms) };
    std::string error;
    const auto prepared{ BuildAndStandardizeInput(model, std::move(rows), "extremes", 2, error) };
    ASSERT_TRUE(prepared) << error;
    EXPECT_EQ(prepared->constant_features.size(), 5u);
    ASSERT_EQ(prepared->features.values.size(), opposite_extremes.size() * kAtomEmbeddingFeatureCount);
    for (std::size_t row = 0; row < opposite_extremes.size(); ++row)
    {
        for (std::size_t column = 0; column < 4; ++column)
            EXPECT_NEAR(prepared->features.values[row * kAtomEmbeddingFeatureCount + column],
                (static_cast<double>(row) - 1.) * kInverseMadFactor, 1e-14);
    }
}

TEST(AtomEmbeddingFeaturesTest, UsesPositiveDeviationMedianWhenMostValuesRepeat)
{
    const std::array inputs{ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 10.0 };
    std::string error;
    const auto prepared{ PrepareColumns(inputs, error) };
    ASSERT_TRUE(prepared) << error;
    EXPECT_EQ(prepared->features.zero_mad_fallback_features,
        (std::vector<std::string_view>{ "neighbor distance sum in 2A" }));
    EXPECT_EQ(prepared->constant_features, (std::vector<std::string_view>{
        "distance to closest neighbor", "signal peeling ratio", "tail peeling ratio", "relative amplitude",
        "relative width", "global-scale normalized charge", "relative integrated magnitude", "integral charge fraction" }));
    for (std::size_t row = 0; row < inputs.size(); ++row)
    {
        EXPECT_DOUBLE_EQ(prepared->feature_rows[row].features[0], inputs[row]);
        EXPECT_NEAR(prepared->features.values[row * kAtomEmbeddingFeatureCount], inputs[row] * kInverseMadFactor / 2, 1e-15);
        EXPECT_DOUBLE_EQ(prepared->features.values[row * kAtomEmbeddingFeatureCount + 2], 0.0);
    }
}

TEST(AtomEmbeddingFeaturesTest, AppliesZeroMadFallbackToBoundedTailRatios)
{
    const std::array ratios{0.25, 0.25, 0.25, 0.375, 0.75};
    std::vector<std::unique_ptr<AtomObject>> atoms;
    std::vector<AtomEmbeddingFeatureRow> rows(ratios.size());
    for (std::size_t i = 0; i < ratios.size(); ++i)
    {
        auto atom = std::make_unique<AtomObject>();
        rows[i].serial_id = static_cast<int>(i + 1);
        rows[i].features[3] = ratios[i];
        atom->SetSerialID(rows[i].serial_id);
        atoms.push_back(std::move(atom));
    }
    const ModelObject model{std::move(atoms)};
    std::string error;
    const auto prepared = BuildAndStandardizeInput(model, std::move(rows), "tail-zero-mad", 3, error);
    ASSERT_TRUE(prepared) << error;
    EXPECT_EQ(prepared->features.zero_mad_fallback_features,
        (std::vector<std::string_view>{"tail peeling ratio"}));
    for (std::size_t i = 0; i < ratios.size(); ++i)
    {
        EXPECT_EQ(prepared->feature_rows[i].features[3], ratios[i]);
        EXPECT_NEAR(prepared->features.values[i * kAtomEmbeddingFeatureCount + 3],
            (ratios[i] - 0.25) * kInverseMadFactor / 0.3125, 1e-15);
    }
}

TEST(AtomEmbeddingFeaturesTest, UsesEvenMidpointsAndIsInvariantToRepresentableAffineChanges)
{
    std::string error;
    const auto base{ PrepareColumns(std::array{ 1.0, 2.0, 4.0, 8.0 }, error) };
    ASSERT_TRUE(base) << error;
    const auto permuted{ PrepareColumns(std::array{ 50.0, 22.0, 34.0, 26.0 }, error) };
    ASSERT_TRUE(permuted) << error;
    const std::array centered{ -2.0, -1.0, 1.0, 5.0 };
    const std::array<std::size_t, 4> order{ 3, 0, 2, 1 };
    for (std::size_t row = 0; row < centered.size(); ++row)
    {
        EXPECT_NEAR(base->features.values[row * kAtomEmbeddingFeatureCount], centered[row] * kInverseMadFactor / 1.5, 1e-15);
        EXPECT_DOUBLE_EQ(permuted->features.values[row * kAtomEmbeddingFeatureCount], base->features.values[order[row] * kAtomEmbeddingFeatureCount]);
    }
}

TEST(AtomEmbeddingFeaturesTest, IncreasingOneFiniteOutlierPreservesOtherStandardizedValues)
{
    std::array values{ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 100.0 };
    std::string error;
    const auto base{ PrepareColumns(values, error) };
    ASSERT_TRUE(base) << error;
    values.back() = 1000000.0;
    const auto larger{ PrepareColumns(values, error) };
    ASSERT_TRUE(larger) << error;
    for (std::size_t row = 0; row + 1 < values.size(); ++row)
    {
        EXPECT_NEAR(base->features.values[row * kAtomEmbeddingFeatureCount], (values[row] - 5.5) * kInverseMadFactor / 2.5, 1e-15);
        EXPECT_DOUBLE_EQ(larger->features.values[row * kAtomEmbeddingFeatureCount], base->features.values[row * kAtomEmbeddingFeatureCount]);
    }
    EXPECT_DOUBLE_EQ(larger->features.values[9 * kAtomEmbeddingFeatureCount], (values.back() - 5.5) * kInverseMadFactor / 2.5);
}

TEST(AtomEmbeddingFeaturesTest, PreservesHalfUlpCentersAndMixedNormalAndSubnormalValues)
{
    constexpr auto largest{ std::numeric_limits<double>::max() };
    constexpr auto smallest{ std::numeric_limits<double>::denorm_min() };
    constexpr auto normal{ std::numeric_limits<double>::min() };
    const auto adjacent{ std::nextafter(largest, 0.0) };
    std::string error;
    const auto prepared{ PrepareColumns(std::array{ adjacent, largest, adjacent, largest },
        error, std::array{ 0.0, smallest, normal, 2 * smallest }) };
    ASSERT_TRUE(prepared) << error;
    const std::array expected{ -1.5, -0.5, normal / smallest - 1.5, 0.5 };
    for (std::size_t row = 0; row < expected.size(); ++row)
    {
        EXPECT_DOUBLE_EQ(prepared->features.values[row * kAtomEmbeddingFeatureCount], (row % 2 == 0 ? -1 : 1) * kInverseMadFactor);
        EXPECT_DOUBLE_EQ(prepared->features.values[row * kAtomEmbeddingFeatureCount + 1], expected[row] * kInverseMadFactor);
    }

    const auto opposite{ PrepareColumns(std::array{ -largest, largest, largest }, error) };
    ASSERT_TRUE(opposite) << error;
    EXPECT_DOUBLE_EQ(opposite->features.values[0], -kInverseMadFactor);
    EXPECT_EQ(opposite->features.zero_mad_fallback_features.size(), 1u);
}

TEST(AtomEmbeddingFeaturesTest, RejectsUnrepresentableScalingWithFeatureContext)
{
    constexpr double largest{ std::numeric_limits<double>::max() };
    constexpr double smallest{ std::numeric_limits<double>::denorm_min() };
    std::string error;
    EXPECT_FALSE(PrepareColumns(std::array{ 0.0, smallest, 2 * smallest, largest }, error));
    EXPECT_NE(error.find("UMAP MAD scaling for model key 'mad-fixture', atom serial "), std::string::npos);
    EXPECT_NE(error.find("column 'neighbor distance sum in 2A'"), std::string::npos);
    // Platforms with wider long double can retain the inputs but the output ratio still overflows double.
    EXPECT_NE(error.find(std::numeric_limits<long double>::max_exponent == std::numeric_limits<double>::max_exponent
        ? "column exponent scaling loses" : "standardized value exceeds"), std::string::npos);
}

TEST(AtomEmbeddingFeaturesTest, CertifiesSafeLargeDistancesAndRejectsUnsafeSpansAndSums)
{
    constexpr auto smallest{ std::numeric_limits<double>::denorm_min() };
    const std::array safe_wide{ -1.0, 0.0, 1.0, 1.7e154 };
    std::string error;
    const auto safe{ PrepareColumns(safe_wide, error) };
    ASSERT_TRUE(safe) << error;
    EXPECT_DOUBLE_EQ(safe->features.values[3 * kAtomEmbeddingFeatureCount], (safe_wide.back() - 0.5) * kInverseMadFactor);

    const auto tiny_mad{ PrepareColumns(std::array{ 0.0, smallest, 2 * smallest, 1e-171 }, error) };
    ASSERT_TRUE(tiny_mad) << error;
    EXPECT_DOUBLE_EQ(tiny_mad->features.values[3 * kAtomEmbeddingFeatureCount], (1e-171 / smallest) * kInverseMadFactor);

    EXPECT_FALSE(PrepareColumns(safe_wide, error, safe_wide));
    EXPECT_NE(error.find("cannot certify squared distances (bounding-box squared diagonal"), std::string::npos);

    EXPECT_FALSE(PrepareColumns(std::array{ -1.0, 0.0, 1.0, 1e155 }, error));
    EXPECT_NE(error.find("cannot certify squared distances (bounding-box span"), std::string::npos);

    EXPECT_FALSE(PrepareColumns(std::array{ -1.0, 0.0, 1e-200, 1.0, 2.0 }, error));
    EXPECT_NE(error.find("nonzero coordinate gap squares below the normal double range"), std::string::npos);
}

TEST(AtomEmbeddingFeaturesTest, ComputesIndependentFiniteFeatureMediansPerBin)
{
    constexpr auto missing{ std::numeric_limits<double>::quiet_NaN() };
    constexpr auto inf{ std::numeric_limits<double>::infinity() };
    constexpr auto large{ std::numeric_limits<double>::max() };
    const std::array source_values{
        std::array{ 3.0, 0.0, -3.0, inf, 5.0, missing, -6.0, missing, -5.0 },
        std::array{ 1.0, 0.0, missing, -2.0, -2.0, 0.0, missing, 3.0, -4.0 },
        std::array{ 3.0, 0.0, inf, -4.0, -2.0, -inf, inf, 1.0, -2.0 },
        std::array{ 3.0, 0.0, 6.0, 0.0, 0.0, 5.0, -inf, inf, 4.0 },
        std::array{ 9.0, missing, -6.0, 2.0, inf, 1.0, missing, 2.0, -inf },
        std::array{ missing, -inf, -inf, 4.0, missing, missing, missing, missing, missing },
        std::array{ -large, -2.0, 0.0, missing, large, -4.0, -2.0, 1.0, -8.0 },
        std::array{ large, -4.0, -1.0, 4.0, large / 2.0, 0.0, 2.0, missing, -2.0 },
        std::array{ inf, 7.0, 5.0, 0.0, -inf, 7.0, 2.0, inf, -0.5 },
    };
    std::vector<AtomEmbeddingFeatureRow> rows(source_values.size());
    for (std::size_t point = 0; point < rows.size(); ++point)
        rows[point].features = source_values[point];
    UmapBinning bins;
    bins.bins = {
        { { 0, 0 }, { { 0 }, 1 } },
        { { 0, 1 }, { { 1, 2, 3, 4, 5 }, 2 } },
        { { 1, 0 }, { { 6, 7 }, 3 } },
        { { 1, 1 }, { { 8 }, 4 } },
    };
    PopulateBinFeatureMedians(rows, bins);

    using Medians = std::array<std::optional<double>, kAtomEmbeddingFeatureCount>;
    EXPECT_EQ(bins.bins.at({ 0, 0 }).feature_medians,
        (Medians{ 3.0, 0.0, -3.0, std::nullopt, 5.0, std::nullopt, -6.0, std::nullopt, -5.0 }));
    EXPECT_EQ(bins.bins.at({ 0, 1 }).feature_medians,
        (Medians{ 3.0, 0.0, 0.0, 0.0, -2.0, 1.0, std::nullopt, 2.0, -2.0 }));
    EXPECT_EQ(bins.bins.at({ 1, 0 }).feature_medians,
        (Medians{ 0.0, -3.0, -0.5, 4.0, 0.75 * large, -2.0, 0.0, 1.0, -5.0 }));
    EXPECT_EQ(bins.bins.at({ 1, 1 }).feature_medians,
        (Medians{ std::nullopt, 7.0, 5.0, 0.0, std::nullopt, 7.0, 2.0, std::nullopt, -0.5 }));

    rows[0].features[0] = missing;
    rows[0].features[3] = -1.0;
    PopulateBinFeatureMedians(rows, bins);
    EXPECT_EQ(bins.bins.at({ 0, 0 }).feature_medians,
        (Medians{ std::nullopt, 0.0, -3.0, -1.0, 5.0, std::nullopt, -6.0, std::nullopt, -5.0 }));
}

static std::optional<PreparedAtomEmbeddingInput> PrepareSyntheticRows(std::vector<AtomEmbeddingFeatureRow> rows, std::string & error)
{
    std::vector<std::unique_ptr<AtomObject>> atoms;
    atoms.reserve(rows.size());
    for (std::size_t index = 0; index < rows.size(); ++index)
    {
        auto atom = std::make_unique<AtomObject>();
        rows[index].serial_id = static_cast<int>(index + 1);
        atom->SetSerialID(rows[index].serial_id);
        atoms.push_back(std::move(atom));
    }
    const ModelObject model(std::move(atoms));
    return BuildAndStandardizeInput(model, std::move(rows), "signal-fixture", 4, error);
}

TEST(AtomEmbeddingFeaturesTest, StandardizesAdjacentFloatingPointValues)
{
    std::vector<AtomEmbeddingFeatureRow> rows(8);
    for (auto & row : rows) row.features[2] = row.features[6] = 1.0;
    rows.back().features[2] = rows.back().features[6] = std::nextafter(1.0, 2.0);
    std::string error;
    const auto prepared = PrepareSyntheticRows(rows, error);
    ASSERT_TRUE(prepared) << error;
    const auto & features = prepared->features;
    ASSERT_EQ(features.column_count, kAtomEmbeddingFeatureCount);
    ASSERT_EQ(features.values.size(), rows.size() * features.column_count);
    for (std::size_t row = 0; row < rows.size(); ++row)
    {
        const double expected{ row == 7 ? kInverseMadFactor : 0.0 };
        EXPECT_NEAR(features.values[row * features.column_count + 2], expected, 1e-14);
        EXPECT_NEAR(features.values[row * features.column_count + 6], expected, 1e-14);
    }
}

TEST(AtomEmbeddingFeaturesTest, StandardizesSignalColumnsWithoutOverflowOrUnderflow)
{
    constexpr std::size_t row_count{ 20578 };
    constexpr std::size_t outlier_row{ 4371 };
    constexpr double largest{ std::numeric_limits<double>::max() };
    constexpr double outlier{ 1.6643458216483026e161 };
    constexpr double smaller{ 1.0097994934023054e144 };
    std::vector<AtomEmbeddingFeatureRow> rows(row_count);
    rows[outlier_row].features[4] = outlier;
    rows[1].features[4] = smaller;
    rows.front().features[5] = std::numeric_limits<double>::denorm_min();
    rows.front().features[6] = -largest;
    rows.back().features[6] = largest;

    std::string error;
    const auto prepared = PrepareSyntheticRows(std::move(rows), error);
    ASSERT_TRUE(prepared) << error;
    const auto & features = prepared->features;
    ASSERT_EQ(features.column_count, kAtomEmbeddingFeatureCount);
    ASSERT_EQ(features.values.size(), row_count * features.column_count);
    const double amplitude_scale{ 1.482602218505602 * std::midpoint(smaller, outlier) };
    EXPECT_NEAR(features.values[outlier_row * features.column_count + 4], outlier / amplitude_scale, 1e-14);
    EXPECT_NEAR(features.values[features.column_count + 4], smaller / amplitude_scale, 1e-30);
    EXPECT_NEAR(features.values[5], kInverseMadFactor, 1e-14);
    EXPECT_NEAR(features.values[6], -kInverseMadFactor, 1e-14);
    EXPECT_NEAR(features.values[(row_count - 1) * features.column_count + 6], kInverseMadFactor, 1e-14);
    EXPECT_EQ(features.zero_mad_fallback_features, (std::vector<std::string_view>{
        "relative amplitude", "relative width", "global-scale normalized charge" }));
    for (std::size_t row = 0; row < row_count; ++row)
    {
        for (std::size_t column = 0; column < 4; ++column)
            EXPECT_DOUBLE_EQ(features.values[row * features.column_count + column], 0.0);
    }
}

TEST(AtomEmbeddingFeaturesTest, RejectsUnsafeDistancesInSignalColumns)
{
    std::vector<AtomEmbeddingFeatureRow> rows(4);
    rows[0].features[4] = -1.0;
    rows[2].features[4] = 1.0;
    rows[3].features[4] = 1e155;
    std::string error;
    EXPECT_FALSE(PrepareSyntheticRows(std::move(rows), error));
    EXPECT_NE(error.find("UMAP Euclidean distance safety for model key 'signal-fixture', column 'relative amplitude'"),
        std::string::npos);
}

} // namespace rhbm_gem::core::classifier

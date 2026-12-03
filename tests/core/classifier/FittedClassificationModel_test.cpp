#include "core/classifier/FittedClassificationModel.hpp"
#include "support/CommandTestHelpers.hpp"

#include <gtest/gtest.h>

#include <bit>
#include <cstdint>
#include <fstream>

namespace rhbm_gem::core::classifier {
namespace {

TEST(FittedClassificationModel, LoadsFrozenReferenceStatesAndExactBinary64Values)
{
    const auto model = FittedClassificationModel::LoadBundled();
    ASSERT_EQ(model.Identities().size(), 12426u);
    EXPECT_EQ(model.Identities().front().accession, "6Z6U");
    EXPECT_EQ(model.Identities().front().serial, 1);
    EXPECT_EQ(model.Identities().front().label, 1u);
    EXPECT_EQ(model.FullGeometry().dimensions, 2u);
    EXPECT_EQ(model.QualifiedGeometry().dimensions, 2u);
    EXPECT_EQ(model.Integrated().dimensions, 5u);
    EXPECT_EQ(model.FullGeometry().references, model.QualifiedGeometry().references);
    EXPECT_EQ(std::bit_cast<std::uint64_t>(model.FullGeometry().references.front().front()),
        0xbfe588f178854b20ULL);
    EXPECT_EQ(model.Integrated().priors.back(), 48. / 12426.);
    EXPECT_EQ(model.Integrated().nonlinear[2].scale, 1.0000612115259375);
}

TEST(FittedClassificationModel, RejectsMissingAndUntrustedArtifactBytes)
{
    const command_test::ScopedTempDir temporary("invalid_fitted_classifier");
    const auto path = temporary.path() / "model.json";
    EXPECT_THROW(FittedClassificationModel::Load(path), std::runtime_error);
    std::ofstream(path, std::ios::binary) << std::string(2448902, ' ');
    try
    {
        FittedClassificationModel::Load(path);
        FAIL() << "Untrusted model was accepted";
    }
    catch (const std::invalid_argument & error)
    {
        EXPECT_NE(std::string_view(error.what()).find("SHA-256 mismatch"), std::string_view::npos);
    }
}

} // namespace
} // namespace rhbm_gem::core::classifier

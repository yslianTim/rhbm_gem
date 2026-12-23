#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>

#include <rhbm_gem/utils/domain/Constants.hpp>
#include <rhbm_gem/utils/math/GaussianModel3D.hpp>

namespace rg = rhbm_gem;

TEST(GaussianModel3DTest, ExportsCanonicalVector)
{
    const rg::GaussianModel3D model{ 9.0, 1.5, 0.25 };

    const auto parameters{ model.ToVector() };

    ASSERT_EQ(parameters.size(), rg::GaussianModel3D::ParameterSize());
    EXPECT_DOUBLE_EQ(parameters(rg::GaussianModel3D::AmplitudeIndex()), model.GetAmplitude());
    EXPECT_DOUBLE_EQ(parameters(rg::GaussianModel3D::WidthIndex()), model.GetWidth());
    EXPECT_DOUBLE_EQ(parameters(rg::GaussianModel3D::OffsetIndex()), model.GetOffset());
}

TEST(GaussianModel3DTest, DefaultsToZeroOffset)
{
    const rg::GaussianModel3D model{};

    EXPECT_DOUBLE_EQ(model.GetAmplitude(), 0.0);
    EXPECT_DOUBLE_EQ(model.GetWidth(), 1.0);
    EXPECT_DOUBLE_EQ(model.GetOffset(), 0.0);
    EXPECT_DOUBLE_EQ(model.GetModelParameter(rg::GaussianModel3D::OffsetIndex()), 0.0);
}

TEST(GaussianModel3DTest, RejectsInvalidSamplingModels)
{
    EXPECT_NO_THROW(rg::GaussianModel3D::RequireFinitePositiveWidthModel(
        rg::GaussianModel3D{ 1.0, 0.5, 0.0 }));
    EXPECT_THROW(
        rg::GaussianModel3D::RequireFinitePositiveWidthModel(
            rg::GaussianModel3D{ 1.0, 0.0, 0.0 }),
        std::invalid_argument);
    EXPECT_THROW(
        rg::GaussianModel3D::RequireFinitePositiveWidthModel(
            rg::GaussianModel3D{ 1.0, -0.5, 0.0 }),
        std::invalid_argument);
    EXPECT_THROW(
        rg::GaussianModel3D::RequireFinitePositiveWidthModel(
            rg::GaussianModel3D{ 1.0, std::numeric_limits<double>::infinity(), 0.0 }),
        std::invalid_argument);
}

TEST(GaussianModel3DTest, WithOffsetReturnsAdjustedCopy)
{
    const rg::GaussianModel3D model{ 9.0, 1.5, 0.25 };

    const auto adjusted{ model.WithOffset(0.5) };
    EXPECT_DOUBLE_EQ(adjusted.GetAmplitude(), model.GetAmplitude());
    EXPECT_DOUBLE_EQ(adjusted.GetWidth(), model.GetWidth());
    EXPECT_DOUBLE_EQ(adjusted.GetOffset(), 0.5);
    EXPECT_DOUBLE_EQ(model.GetOffset(), 0.25);
}

TEST(GaussianModel3DTest, ResponseMatchesClosedForm)
{
    const rg::GaussianModel3D model{ 9.0, 1.5, 0.25 };
    constexpr double distance{ 0.75 };
    const auto width_square{ model.GetWidth() * model.GetWidth() };
    const auto expected_response{
        model.GetAmplitude() *
            std::pow(Constants::two_pi * width_square, -1.5) *
            std::exp(-0.5 * distance * distance / width_square) +
            model.GetOffset() / distance *
                std::erf(distance / model.GetWidth() / std::sqrt(2.0))
    };

    EXPECT_DOUBLE_EQ(model.ResponseAtDistance(distance), expected_response);
}

TEST(GaussianModel3DTest, FusedEvaluationMatchesClosedFormAcrossCenterThreshold)
{
    const rg::GaussianModel3D model{ 9.0, 1.5, 0.25 };
    for (const auto distance : { 0.0, 0.999e-5, 1.001e-5, 0.75 })
    {
        const auto evaluation{ model.EvaluateAtDistance(distance) };
        const double width = model.GetWidth();
        const double signal = model.GetAmplitude() * std::pow(Constants::two_pi * width * width, -1.5)
            * std::exp(-0.5 * distance * distance / (width * width));
        const double basis = distance < 1.0e-5
            ? std::sqrt(4.0 / Constants::two_pi) / width
            : std::erf(distance / width / std::sqrt(2.0)) / distance;
        EXPECT_DOUBLE_EQ(evaluation.signal, signal);
        EXPECT_DOUBLE_EQ(evaluation.offset_basis, basis);
        EXPECT_DOUBLE_EQ(evaluation.response, model.ResponseAtDistance(distance));
        EXPECT_DOUBLE_EQ(
            evaluation.response,
            evaluation.signal + model.GetOffset() * evaluation.offset_basis);
    }
}

TEST(GaussianModel3DTest, SignalAndIntensityDeriveFromZeroOffsetResponse)
{
    const rg::GaussianModel3D model{ 9.0, 1.5, 0.25 };
    const auto zero_offset_model{ model.WithOffset(0.0) };
    constexpr double distance{ 0.75 };

    EXPECT_DOUBLE_EQ(
        model.Intensity(),
        zero_offset_model.ResponseAtDistance(0.0));
    EXPECT_DOUBLE_EQ(
        model.EvaluateAtDistance(distance).signal,
        zero_offset_model.ResponseAtDistance(distance));
}

TEST(GaussianModel3DTest, ZeroWidthKeepsExistingFallbackBehavior)
{
    const rg::GaussianModel3D model{ 9.0, 0.0, 0.25 };

    EXPECT_DOUBLE_EQ(model.Intensity(), 0.0);
    EXPECT_DOUBLE_EQ(model.EvaluateAtDistance(0.75).signal, 0.0);
    EXPECT_DOUBLE_EQ(model.ResponseAtDistance(0.75), model.GetOffset());
}

TEST(GaussianModel3DTest, DisplayParameterKeepsIntensitySeparateFromModelOffset)
{
    const rg::GaussianModel3D model{ 9.0, 1.5, 0.25 };

    EXPECT_DOUBLE_EQ(
        model.GetModelParameter(rg::GaussianModel3D::OffsetIndex()),
        model.GetOffset());
    EXPECT_DOUBLE_EQ(
        model.GetDisplayParameter(rg::GaussianModel3D::OffsetIndex()),
        model.Intensity());
}

TEST(GaussianModel3DTest, UncertaintyUsesCanonicalParameterIndices)
{
    const rg::GaussianModel3DUncertainty uncertainty{ 0.5, 0.2, 0.1 };

    EXPECT_DOUBLE_EQ(uncertainty.GetModelParameter(rg::GaussianModel3D::AmplitudeIndex()), 0.5);
    EXPECT_DOUBLE_EQ(uncertainty.GetModelParameter(rg::GaussianModel3D::WidthIndex()), 0.2);
    EXPECT_DOUBLE_EQ(uncertainty.GetModelParameter(rg::GaussianModel3D::OffsetIndex()), 0.1);
}

TEST(GaussianModel3DTest, WithUncertaintyComputesIntensityStandardDeviation)
{
    const rg::GaussianModel3D model{ 9.0, 1.5 };
    const rg::GaussianModel3DUncertainty standard_deviation{ 0.5, 0.2 };
    const rg::GaussianModel3DWithUncertainty gaussian{ model, standard_deviation };

    const auto expected_intensity{
        model.GetAmplitude()
        * std::pow(Constants::two_pi * model.GetWidth() * model.GetWidth(), -1.5) };
    const auto expected_intensity_standard_deviation{
        std::sqrt(
            std::pow(
                expected_intensity * standard_deviation.GetAmplitude() / model.GetAmplitude(),
                2)
            + std::pow(
                -3.0 * model.GetAmplitude() * std::pow(Constants::two_pi, -1.5)
                    * std::pow(model.GetWidth(), -4) * standard_deviation.GetWidth(),
                2))
    };

    EXPECT_DOUBLE_EQ(gaussian.GetModel().GetAmplitude(), model.GetAmplitude());
    EXPECT_DOUBLE_EQ(
        gaussian.GetStandardDeviationModel().GetWidth(),
        standard_deviation.GetWidth());
    EXPECT_DOUBLE_EQ(
        gaussian.GetDisplayStandardDeviation(rg::GaussianModel3D::OffsetIndex()),
        expected_intensity_standard_deviation);
}

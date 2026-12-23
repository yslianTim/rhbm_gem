#pragma once

#include <string_view>

#include <Eigen/Dense>

namespace rhbm_gem
{

struct GaussianModel3DEvaluation
{
    double signal{ 0.0 };
    double offset_basis{ 0.0 };
    double response{ 0.0 };
};

class GaussianModel3D
{
    double m_amplitude{ 0.0 };
    double m_width{ 1.0 };
    double m_offset{ 0.0 };

    static constexpr int kParameterSize{ 3 };
    static constexpr int kAmplitudeIndex{ 0 };
    static constexpr int kWidthIndex{ 1 };
    static constexpr int kOffsetIndex{ 2 };

public:
    GaussianModel3D() = default;
    GaussianModel3D(double amplitude, double width, double offset = 0.0);

    static constexpr int ParameterSize() { return kParameterSize; }
    static constexpr int AmplitudeIndex() { return kAmplitudeIndex; }
    static constexpr int WidthIndex() { return kWidthIndex; }
    static constexpr int OffsetIndex() { return kOffsetIndex; }

    static void RequireFinitePositiveWidthModel(
        const GaussianModel3D & model,
        std::string_view value_name = "GaussianModel3D");

    GaussianModel3D WithOffset(double value) const;

    double GetAmplitude() const { return m_amplitude; }
    double GetWidth() const { return m_width; }
    double GetOffset() const { return m_offset; }
    Eigen::VectorXd ToVector() const;
    double GetModelParameter(int par_id) const;
    double GetDisplayParameter(int par_id) const;
    double Intensity() const;
    GaussianModel3DEvaluation EvaluateAtDistance(double distance) const;
    double ResponseAtDistance(double distance) const;
};

class GaussianModel3DUncertainty
{
    double m_amplitude{ 0.0 };
    double m_width{ 0.0 };
    double m_offset{ 0.0 };

public:
    GaussianModel3DUncertainty() = default;
    GaussianModel3DUncertainty(double amplitude, double width, double offset = 0.0);

    double GetAmplitude() const { return m_amplitude; }
    double GetWidth() const { return m_width; }
    double GetOffset() const { return m_offset; }
    double GetModelParameter(int par_id) const;
};

class GaussianModel3DWithUncertainty
{
    GaussianModel3D m_model{ 0.0, 0.0 };
    GaussianModel3DUncertainty m_standard_deviation{};

public:
    GaussianModel3DWithUncertainty() = default;
    GaussianModel3DWithUncertainty(
        GaussianModel3D model,
        GaussianModel3DUncertainty standard_deviation);

    const GaussianModel3D & GetModel() const { return m_model; }
    const GaussianModel3DUncertainty & GetStandardDeviationModel() const { return m_standard_deviation; }
    double GetDisplayParameter(int par_id) const;
    double GetDisplayStandardDeviation(int par_id) const;
    double GetModelParameter(int par_id) const;
    double GetModelStandardDeviation(int par_id) const;
    double IntensityStandardDeviation() const;
};

} // namespace rhbm_gem

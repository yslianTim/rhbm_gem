#include <rhbm_gem/utils/math/GaussianModel3D.hpp>

#include <rhbm_gem/utils/domain/Constants.hpp>
#include <rhbm_gem/utils/math/NumericValidation.hpp>

#include <cmath>
#include <stdexcept>
#include <string>

namespace rhbm_gem
{

GaussianModel3D::GaussianModel3D(double amplitude, double width, double offset) :
    m_amplitude{ amplitude }, m_width{ width }, m_offset{ offset }
{
}

void GaussianModel3D::RequireFinitePositiveWidthModel(
    const GaussianModel3D & model,
    std::string_view value_name)
{
    const auto name{ std::string(value_name) };
    numeric_validation::RequireFinite(model.GetAmplitude(), name + " amplitude");
    numeric_validation::RequireFinitePositive(model.GetWidth(), name + " width");
    numeric_validation::RequireFinite(model.GetOffset(), name + " offset");
}

GaussianModel3D GaussianModel3D::WithOffset(double value) const
{
    return GaussianModel3D{ m_amplitude, m_width, value };
}

Eigen::VectorXd GaussianModel3D::ToVector() const
{
    Eigen::VectorXd parameters{ Eigen::VectorXd::Zero(kParameterSize) };
    parameters(kAmplitudeIndex) = m_amplitude;
    parameters(kWidthIndex) = m_width;
    parameters(kOffsetIndex) = m_offset;
    return parameters;
}

double GaussianModel3D::GetModelParameter(int par_id) const
{
    switch (par_id)
    {
    case kAmplitudeIndex:
        return m_amplitude;
    case kWidthIndex:
        return m_width;
    case kOffsetIndex:
        return m_offset;
    default:
        throw std::out_of_range("GaussianModel3D parameter index is out of range.");
    }
}

double GaussianModel3D::GetDisplayParameter(int par_id) const
{
    switch (par_id)
    {
    case kAmplitudeIndex:
        return m_amplitude;
    case kWidthIndex:
        return m_width;
    case kOffsetIndex:
        return Intensity();
    default:
        throw std::out_of_range("GaussianModel3D display parameter index is out of range.");
    }
}

double GaussianModel3D::Intensity() const
{
    return WithOffset(0.0).ResponseAtDistance(0.0);
}

GaussianModel3DEvaluation GaussianModel3D::EvaluateAtDistance(double distance) const
{
    double offset_basis{ 0.0 };
    if (distance < 1.0e-5)
    {
        offset_basis = std::sqrt(2.0/M_PI) / m_width;
    }
    else
    {
        offset_basis = std::erf(distance/m_width/std::sqrt(2.0)) / distance;
    }

    if (m_width == 0.0)
    {
        return GaussianModel3DEvaluation{ 0.0, offset_basis, m_offset };
    }
    const auto width_square{ m_width * m_width };
    const auto signal{
        m_amplitude *
        std::pow(Constants::two_pi * width_square, -1.5) *
        std::exp(-0.5 * distance * distance / width_square)
    };
    return GaussianModel3DEvaluation{
        signal,
        offset_basis,
        signal + m_offset * offset_basis
    };
}

double GaussianModel3D::ResponseAtDistance(double distance) const
{
    return EvaluateAtDistance(distance).response;
}

GaussianModel3DUncertainty::GaussianModel3DUncertainty(
    double amplitude,
    double width,
    double offset) :
    m_amplitude{ amplitude },
    m_width{ width },
    m_offset{ offset }
{
}

double GaussianModel3DUncertainty::GetModelParameter(int par_id) const
{
    switch (par_id)
    {
    case GaussianModel3D::AmplitudeIndex():
        return m_amplitude;
    case GaussianModel3D::WidthIndex():
        return m_width;
    case GaussianModel3D::OffsetIndex():
        return m_offset;
    default:
        throw std::out_of_range(
            "GaussianModel3DUncertainty parameter index is out of range.");
    }
}

GaussianModel3DWithUncertainty::GaussianModel3DWithUncertainty(
    GaussianModel3D model,
    GaussianModel3DUncertainty standard_deviation) :
    m_model{ model },
    m_standard_deviation{ standard_deviation }
{
}

double GaussianModel3DWithUncertainty::GetDisplayParameter(int par_id) const
{
    return m_model.GetDisplayParameter(par_id);
}

double GaussianModel3DWithUncertainty::GetModelParameter(int par_id) const
{
    return m_model.GetModelParameter(par_id);
}

double GaussianModel3DWithUncertainty::GetModelStandardDeviation(int par_id) const
{
    return m_standard_deviation.GetModelParameter(par_id);
}

double GaussianModel3DWithUncertainty::GetDisplayStandardDeviation(int par_id) const
{
    switch (par_id)
    {
    case GaussianModel3D::AmplitudeIndex():
        return m_standard_deviation.GetAmplitude();
    case GaussianModel3D::WidthIndex():
        return m_standard_deviation.GetWidth();
    case GaussianModel3D::OffsetIndex():
        return IntensityStandardDeviation();
    default:
        throw std::out_of_range(
            "GaussianModel3DWithUncertainty display standard deviation index is out of range.");
    }
}

double GaussianModel3DWithUncertainty::IntensityStandardDeviation() const
{
    const auto sigma_amplitude{ m_standard_deviation.GetAmplitude() };
    const auto sigma_width{ m_standard_deviation.GetWidth() };
    const auto amplitude{ m_model.GetAmplitude() };
    const auto width{ m_model.GetWidth() };
    return std::sqrt(
        std::pow(std::pow(Constants::two_pi * width * width, -1.5) * sigma_amplitude, 2) +
        std::pow(
            -3.0 * amplitude * std::pow(Constants::two_pi, -1.5)
                * std::pow(width, -4) * sigma_width,
            2));
}

} // namespace rhbm_gem

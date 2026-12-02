#pragma once

#include "SignalStudy.hpp"

#include <Eigen/SVD>
#include <numbers>

namespace rhbm_gem::core::classifier::study {

inline constexpr SignalSite kMatchedFitBaseline{{0.,0.,0.},0,{7.2,.70,.05}};
inline constexpr std::array kRadialCenters{0.,.30,.60,.90,1.20,1.50,1.80,2.10,2.40};
inline constexpr double kRadialWidth{.23};
inline constexpr std::array kMatchedFitReference{7.2,.70,.20};
inline constexpr double kMatchedFitMargin{.03};
inline constexpr double kMatchedFitMinContrast{.03};
inline constexpr double kMatchedFitMaxResponseFraction{.30};
inline constexpr double kMatchedFitMinResidualFraction{.70};
inline constexpr std::array kMatchedFitConditions{
    SignalCondition{"MF0",6.2,.50,0.,0.,0},
    SignalCondition{"MF1",6.2,.50,0.,.075,0},
    SignalCondition{"MF2",6.2,.50,0.,.0375,0},
    SignalCondition{"MF3-fine",6.2,.35,0.,.075,0},
    SignalCondition{"MF3-coarse",6.2,.75,0.,.075,0},
    SignalCondition{"MF3-noise5",6.2,.50,.05,.075,0},
    SignalCondition{"MF4-close",1.8,.50,0.,.075,0},
};

inline auto MatchedFitJacobian(double square)
{
    const auto [amplitude, width, charge] = kMatchedFitBaseline.parameters;
    const auto k = joint_component::EvaluateKernel(square,width,kSignalCutoff);
    // Production's width coordinate is log(tau).
    return Eigen::RowVector3d{k.gaussian, amplitude*k.d_gaussian_d_log_tau+charge*k.d_charge_d_log_tau,k.charge};
}

using RadialCoefficients = Eigen::Matrix<double, kRadialCenters.size(), 1>;

inline RadialCoefficients MatchedFitBasis(double square)
{
    RadialCoefficients result = RadialCoefficients::Zero();
    if (square >= kSignalCutoff*kSignalCutoff) return result;
    const auto r = std::sqrt(square);
    const auto taper = 1. - square/(kSignalCutoff*kSignalCutoff);
    const auto peak = [](double offset) {return std::exp(-.5*std::pow(offset/kRadialWidth,2));};
    for (std::size_t i = 0; i < kRadialCenters.size(); ++i)
        result(static_cast<Eigen::Index>(i)) = taper*taper*taper*
            (peak(r-kRadialCenters[i]) + peak(r+kRadialCenters[i]));
    return result;
}

inline std::vector<double> MatchedFitStencil(double spacing, std::array<double,3> center)
{
    const auto n = static_cast<int>(std::ceil(kSignalCutoff/spacing)) + 1;
    std::vector<double> squares;
    for (int x = -n; x <= n; ++x)
        for (int y = -n; y <= n; ++y)
            for (int z = -n; z <= n; ++z)
            {
                const auto square = simulation::SupportSquare({spacing*x,spacing*y,spacing*z},center);
                if (square <= kSignalCutoff*kSignalCutoff) squares.push_back(square);
            }
    return squares;
}

struct MatchedFitShapes
{
    std::array<RadialCoefficients,4> directions;
    Eigen::Index rank{};
    Eigen::Vector3d singular_values;
    std::array<double,4> tangent_fraction;
};

inline MatchedFitShapes MakeMatchedFitShapes(std::span<const double> squares)
{
    Eigen::MatrixXd j(squares.size(),3), phi(squares.size(),kRadialCenters.size());
    Eigen::VectorXd base(squares.size());
    for (std::size_t i = 0; i < squares.size(); ++i)
    {
        const auto row = static_cast<Eigen::Index>(i);
        j.row(row) = MatchedFitJacobian(squares[i]);
        phi.row(row) = MatchedFitBasis(squares[i]).transpose();
        base(row) = SignalValue(Response::Matched,kMatchedFitBaseline,squares[i]);
    }
    // Production uses equal residual weights, scaled by one common parent
    // observation norm. That scalar cancels in the null-space constraint.
    const Eigen::MatrixXd normal = j.transpose()*phi;
    Eigen::JacobiSVD<Eigen::MatrixXd> null(normal,Eigen::ComputeFullV);
    null.setThreshold(1e-10);
    MatchedFitShapes result;
    result.rank = null.rank();
    if (result.rank != 3)
        throw std::invalid_argument("Matched-fit design requires rank three on its radial basis");
    result.singular_values = null.singularValues();
    const auto v = null.matrixV().rightCols(null.matrixV().cols()-result.rank);
    auto & directions = result.directions;
    directions[0] = v*v.row(1).transpose();
    directions[2] = v*v.row(5).transpose();
    const Eigen::VectorXd first = phi*directions[0];
    if (!(first.squaredNorm() > 0.) || !first.allFinite())
        throw std::runtime_error("Degenerate first matched-fit direction");
    directions[2] -= directions[0]*(first.dot(phi*directions[2])/first.squaredNorm());
    for (const auto i : {0u,2u})
    {
        const auto norm = (phi*directions[i]).norm();
        if (!(norm > 0.) || !std::isfinite(norm))
            throw std::runtime_error("Degenerate matched-fit direction");
        directions[i] *= base.norm()/norm;
        directions[i+1] = -directions[i];
    }
    const Eigen::JacobiSVD<Eigen::MatrixXd> tangent(j,Eigen::ComputeThinU);
    const auto q = tangent.matrixU().leftCols(tangent.rank());
    for (unsigned i = 0; i < directions.size(); ++i)
    {
        const Eigen::VectorXd h = phi*directions[i];
        result.tangent_fraction[i] = (q.transpose()*h).norm()/h.norm();
    }
    return result;
}

inline double MatchedFitResponse(const SignalSite & site, double square, double strength, const MatchedFitShapes & shapes)
{
    return SignalValue(Response::Matched,site,square) + strength*MatchedFitBasis(square).dot(shapes.directions.at(site.label));
}

inline auto MatchedFitSites(const SignalCondition & condition, unsigned parent, unsigned rotation)
{
    auto sites = SignalSites(condition,parent,rotation);
    const auto angle = .06*(static_cast<double>(parent)-1.5);
    for (std::size_t i = 0; i < sites.size(); ++i)
    {
        auto & s = sites[i];
        if (condition.distance > 5.)
            s.position = {4.+6.2*static_cast<double>(i%6),4.+7.*static_cast<double>(i/6),3.7};
        const auto x = s.position[0]-21.;
        const auto y = s.position[1]-18.;
        s.position[0] = 21.+std::cos(angle)*x - std::sin(angle)*y + .137*parent;
        s.position[1] = 18.+std::sin(angle)*x + std::cos(angle)*y + .089*parent;
        s.position[2] += .073*parent;
        for (auto & coordinate : s.position) coordinate = std::round(1000.*coordinate)/1000.;
        s.parameters = kMatchedFitBaseline.parameters;
    }
    return sites;
}

} // namespace rhbm_gem::core::classifier::study

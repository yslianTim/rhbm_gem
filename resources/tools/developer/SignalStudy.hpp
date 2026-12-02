#pragma once

#include "core/estimator/joint_component/Numerics.hpp"
#include "core/command/detail/SimulationGeometry.hpp"

#include <rhbm_gem/data/object/MapObject.hpp>
#include <rhbm_gem/utils/math/ElectricPotential.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <optional>
#include <random>
#include <span>
#include <string_view>

namespace rhbm_gem::core::classifier::study {

enum class Response { Matched, NeutralFiveGaussian, CoreTail };
inline constexpr double kNeutralBlur{.60};

struct SignalCondition
{
    std::string_view name;
    double distance{1.8}, spacing{.5}, noise{}, scale{1.};
    int control{1};
    bool width_variation{}, normalized{};
    Response response{Response::Matched};
    double width_scale{1.}, neutral_blur{kNeutralBlur};
};

// Fixed before evaluation. Noise is a fraction of the clean full-grid RMS.
inline constexpr std::array kSignalConditions{
    SignalCondition{"M0",1.8,.5,0,1,0}, SignalCondition{"E1",6.2}, SignalCondition{"M1"},
    SignalCondition{"M2",1.8,.5,0,1,2}, SignalCondition{"E3-width",1.8,.5,0,1,1,true},
    SignalCondition{"E4-close",1.4}, SignalCondition{"E4-wide",3.5},
    SignalCondition{"E5-fine",1.8,.25}, SignalCondition{"E5-coarse",1.8,1.},
    SignalCondition{"E5-noise1",1.8,.5,.01}, SignalCondition{"E5-noise5",1.8,.5,.05},
    SignalCondition{"E5-noise10",1.8,.5,.10}, SignalCondition{"E5-fine-noise5",1.8,.25,.05},
    SignalCondition{"E6-half",1.8,.5,0,.5}, SignalCondition{"E6-double",1.8,.5,0,2.},
    SignalCondition{"E6-normalized",1.8,.5,0,1.,1,false,true},
    SignalCondition{"E6-normalized-half",1.8,.5,0,.5,1,false,true},
    SignalCondition{"E6-normalized-double",1.8,.5,0,2.,1,false,true},
    SignalCondition{"U-neutral",1.8,.5,0,1,1,false,false,Response::NeutralFiveGaussian},
    SignalCondition{"U-core-tail",1.8,.5,0,1,1,false,false,Response::CoreTail},
};
inline constexpr std::array kSignalElements{Element::CARBON, Element::NITROGEN, Element::OXYGEN, Element::SULFUR};
inline constexpr unsigned kSignalParents{4}, kSignalRotations{4}, kSignalSites{24};
inline constexpr double kSignalCutoff{2.5};
inline constexpr unsigned kAssignmentSeed{20261211}, kNoiseSeed{20261221};

struct SignalSite
{
    std::array<double, 3> position;
    unsigned label;
    std::array<double, 3> parameters; // A, tau, C for Response::Matched.
};

inline auto SignalSites(const SignalCondition & condition, unsigned parent, unsigned rotation)
{
    std::array<SignalSite, kSignalSites> sites{};
    std::array<unsigned, kSignalSites> assignment;
    for (unsigned i = 0; i < kSignalSites; ++i) assignment[i] = i % 4;
    std::mt19937 gen(kAssignmentSeed + parent);
    std::ranges::shuffle(assignment, gen);
    std::uniform_real_distribution<double> latent(-1., 1.);
    for (unsigned i = 0; i < sites.size(); ++i)
    {
        const auto block = i / 2;
        const double left = static_cast<double>(i % 2);
        const double distance = condition.distance + .07 * static_cast<double>(block % 4) + .04 * parent;
        const auto label = (assignment[i] + rotation) % 4;
        const double u = latent(gen);
        const double contrast = condition.control == 0 ? 0. : condition.control == 1 ? 2.5 : .35;
        const double shift = static_cast<double>(label) - 1.5;
        const double width = condition.width_variation ? .70 + .15 * u : .70;
        const double charge_noise = condition.control == 2 ? .075 * u + .09 * latent(gen) : .025 * u;
        sites[i] = {{4.11 + 13. * (block % 3) + left * distance + .03 * parent,
                        3.73 + (8.2 + .21 * parent) * (block / 3) + .017 * block,
                        3.4 + .09 * parent + .027 * block},
                    label, {7.2 + contrast * shift + (condition.control == 2 ? 1.7 : .28) * u,
                            condition.width_scale * width,
                            condition.control == 0 ? 0. : .04 * contrast * shift + charge_noise}};
    }
    return sites;
}

inline ElectricPotential NeutralPotential(double blur)
{
    ElectricPotential result;
    result.SetModelChoice(1);
    result.SetBlurringWidth(blur);
    return result;
}

inline double SignalValue(Response response, const SignalSite & site, double square,
    const ElectricPotential * neutral = nullptr)
{
    if (square > kSignalCutoff * kSignalCutoff) return 0.;
    const auto [amplitude, width, charge] = site.parameters;
    if (response == Response::NeutralFiveGaussian)
    {
        static const auto potential = NeutralPotential(kNeutralBlur);
        return (neutral ? *neutral : potential).GetPotentialValue(kSignalElements[site.label], std::sqrt(square), 0.);
    }
    const auto basis = joint_component::EvaluateKernel(square, width, kSignalCutoff);
    if (response == Response::CoreTail)
    {
        const double fraction = .14 + .09 * site.label;
        const auto tail = joint_component::EvaluateKernel(square, width * 1.75, kSignalCutoff);
        return amplitude * ((1. - fraction) * basis.gaussian + fraction * tail.gaussian);
    }
    return amplitude * basis.gaussian + charge * basis.charge;
}

inline MapObject SignalMap(const SignalCondition & condition, std::span<const SignalSite> sites,
    unsigned parent, unsigned rotation,
    const std::function<double(const SignalSite &, double)> & response = {})
{
    const auto spacing = condition.spacing;
    const std::array voxel{spacing, spacing, spacing}, origin{0., 0., 0.};
    const std::array dims{static_cast<int>(std::ceil(42. / spacing)),
        static_cast<int>(std::ceil(36. / spacing)), static_cast<int>(std::ceil(8. / spacing))};
    const auto size = static_cast<std::size_t>(dims[0] * dims[1] * dims[2]);
    const auto neutral = condition.response == Response::NeutralFiveGaussian ?
        std::optional{NeutralPotential(condition.neutral_blur)} : std::nullopt;
    auto values = std::make_unique<double[]>(size);
    for (const auto & site : sites)
    {
        std::array<int,3> lower{}, upper{};
        for (std::size_t axis = 0; axis < 3; ++axis)
        {
            lower[axis] = std::max(0, static_cast<int>(std::floor((site.position[axis] - kSignalCutoff) / spacing)));
            upper[axis] = std::min(dims[axis] - 1, static_cast<int>(std::ceil((site.position[axis] + kSignalCutoff) / spacing)));
        }
        for (int z = lower[2]; z <= upper[2]; ++z)
            for (int y = lower[1]; y <= upper[1]; ++y)
                for (int x = lower[0]; x <= upper[0]; ++x)
                {
                    const auto where = simulation::GridPosition({x, y, z}, voxel, origin);
                    const auto i = static_cast<std::size_t>(x + dims[0] * (y + dims[1] * z));
                    const auto square = simulation::SupportSquare(where, site.position);
                    values[i] += response ? response(site,square) :
                        SignalValue(condition.response,site,square,neutral ? &*neutral : nullptr);
                }
    }
    double square_sum{};
    for (std::size_t i = 0; i < size; ++i) square_sum += values[i] * values[i];
    std::mt19937 gen(kNoiseSeed + 31 * parent + (condition.control == 0 ? 0 : rotation));
    std::normal_distribution<double> standard_noise(0., 1.);
    const double noise_scale = condition.noise * std::sqrt(square_sum / static_cast<double>(size));
    for (std::size_t i = 0; i < size; ++i)
        values[i] = condition.scale * (values[i] + (noise_scale > 0. ? noise_scale * standard_noise(gen) : 0.));
    return MapObject(dims, voxel, origin, std::move(values));
}

inline std::optional<double> RelativeError(double estimated, double truth)
{
    return truth == 0. ? std::nullopt : std::optional{(estimated - truth) / std::abs(truth)};
}

} // namespace rhbm_gem::core::classifier::study

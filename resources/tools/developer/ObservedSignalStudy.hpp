#pragma once

#include "BoundedJointResponseStudy.hpp"
#include "core/estimator/joint_component/Numerics.hpp"
#include "data/detail/PostJointLocalValidation.hpp"

#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>

namespace rhbm_gem::core::classifier::study {

inline constexpr std::string_view kObservedSignalDefinition = "original-grid-paired-tail-magnitude-v1";

struct ObservedTail
{
    Ratio observed, fitted, difference;
    std::array<std::size_t, 2> candidates{}, available{};
    std::array<WideSignal, 2> observed_magnitude{}, fitted_magnitude{};
    std::size_t missing_contributors{};
    bool bounded_by_grid{};
    std::string failure;
};

inline ObservedTail PairedTailFractions(std::span<const PeelingSampleEstimate> samples,
    const GaussianModel3D & fit)
{
    ObservedTail result;
    if (!ValidSignalPoint({fit.GetAmplitude(),fit.GetWidth(),fit.GetOffset(),FittingRole::OutputTarget,{}, {}}))
    {
        result.failure = "invalid-fitted-point";
        return result;
    }
    bool matched = true;
    for (const auto & sample : samples)
    {
        const auto square = sample.observation.squared_distance;
        const auto signal = GetPeelingRegionBounds(PeelingRegion::Signal).ContainsSquaredDistance(square);
        const auto tail = GetPeelingRegionBounds(PeelingRegion::Tail).ContainsSquaredDistance(square);
        if (signal == tail)
        {
            result.failure = "invalid-support-region";
            return result;
        }
        const auto region = signal ? 0u : 1u;
        ++result.candidates[region];
        result.missing_contributors += sample.reason == "missing-contributor-state";
        if (!sample.response) continue;
        if (!std::isfinite(*sample.response))
        {
            result.failure = "nonfinite-observation";
            return result;
        }
        ++result.available[region];
        result.observed_magnitude[region] += abs(WideSignal(*sample.response));
        const auto basis = joint_component::EvaluateKernel(square, fit.GetWidth(), 2.5);
        if (!std::isfinite(basis.gaussian) || !std::isfinite(basis.charge) ||
            (fit.GetAmplitude() != 0. && basis.gaussian == 0.) || (fit.GetOffset() != 0. && basis.charge == 0.))
            matched = false;
        else result.fitted_magnitude[region] += abs(WideSignal(fit.GetAmplitude()) * basis.gaussian +
            WideSignal(fit.GetOffset()) * basis.charge);
    }
    if (!result.available[0] || !result.available[1])
    {
        result.failure = "empty-available-signal-or-tail-support";
        return result;
    }
    const auto observed_total = result.observed_magnitude[0] + result.observed_magnitude[1];
    const auto fitted_total = result.fitted_magnitude[0] + result.fitted_magnitude[1];
    std::optional<WideSignal> observed, fitted;
    if (observed_total > 0.)
    {
        observed = result.observed_magnitude[1] / observed_total;
        result.observed = NarrowSignal(*observed);
    }
    else result.observed.status = RatioStatus::ZeroDenominator;
    if (!matched) result.fitted.status = RatioStatus::InvalidNumerator;
    else if (fitted_total > 0.)
    {
        fitted = result.fitted_magnitude[1] / fitted_total;
        result.fitted = NarrowSignal(*fitted);
    }
    else result.fitted.status = RatioStatus::ZeroDenominator;
    if (result.observed.value && result.fitted.value) result.difference = NarrowSignal(*observed - *fitted);
    return result;
}

inline ObservedTail ExtractObservedTail(const JointAnalysisResult & joint,
    const JointSignalRun & run, const AtomObject & atom)
{
    ObservedTail result;
    const auto point = run.points.find(atom.GetSerialID());
    if (!run.complete || point == run.points.end() || point->second.role != FittingRole::OutputTarget)
    {
        result.failure = "accepted-output-unavailable";
        return result;
    }
    const auto local = AtomLocalPotentialView::For(atom);
    if (!local.IsAvailable() || !local.GetPostFitPeeling())
    {
        result.failure = "original-grid-peeling-unavailable";
        return result;
    }
    const auto & peeling = *local.GetPostFitPeeling();
    const auto & estimate = local.GetJointStageEstimate();
    if (!estimate.point || estimate.convergence != JointCheckStatus::Passed || peeling.source.run_id != run.run_id ||
        std::array{estimate.point->GetAmplitude(),estimate.point->GetWidth(),estimate.point->GetOffset()} !=
            std::array{point->second.amplitude,point->second.width,point->second.charge})
    {
        result.failure = "accepted-point-provenance-mismatch";
        return result;
    }
    const auto & center = atom.GetPositionRef();
    result.failure = data_internal::ValidatePostFitPeelingResult(peeling, estimate, &joint, &center);
    if (!result.failure.empty()) return result;
    result = PairedTailFractions(peeling.samples, *estimate.point);
    for (std::size_t axis = 0; axis < center.size(); ++axis)
    {
        const auto origin = joint.metadata.origin[axis];
        const auto last = origin + joint.metadata.grid_spacing[axis] * (joint.metadata.grid_size[axis] - 1);
        result.bounded_by_grid |= center[axis] - PostJointCandidateRadius < origin ||
            center[axis] + PostJointCandidateRadius > last;
    }
    return result;
}

} // namespace rhbm_gem::core::classifier::study

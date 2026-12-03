#include "core/classifier/ClassificationSignal.hpp"
#include "core/classifier/LocalFittingFeatures.hpp"
#include "core/estimator/joint_component/ContributorReconstruction.hpp"

#include <rhbm_gem/utils/math/GaussianModel3D.hpp>

#include <boost/multiprecision/cpp_bin_float.hpp>

#include <algorithm>
#include <cmath>
#include <numeric>

namespace rhbm_gem::core::classifier {

std::string_view RatioStatusName(RatioStatus status)
{
    constexpr std::array names{"available", "missing-point", "nonfinite-numerator", "invalid-denominator",
        "zero-denominator", "division-overflow", "nonzero-ratio-underflow"};
    return names.at(static_cast<std::size_t>(status));
}

Ratio SignalRatio(double numerator, double denominator)
{
    if (!std::isfinite(numerator)) return {{}, RatioStatus::InvalidNumerator};
    if (!std::isfinite(denominator) || denominator < 0.) return {{}, RatioStatus::InvalidDenominator};
    if (denominator == 0.) return {{}, RatioStatus::ZeroDenominator};
    const double value = numerator / denominator;
    if (!std::isfinite(value)) return {{}, RatioStatus::Overflow};
    if (value == 0. && numerator != 0.) return {{}, RatioStatus::Underflow};
    return {value, RatioStatus::Available};
}

namespace {

using WideSignal = boost::multiprecision::cpp_bin_float_quad;

Ratio NarrowSignal(const WideSignal & value)
{
    if (abs(value) > std::numeric_limits<double>::max()) return {{}, RatioStatus::Overflow};
    const auto narrowed = static_cast<double>(value);
    if (narrowed == 0. && value != 0.) return {{}, RatioStatus::Underflow};
    return {narrowed, RatioStatus::Available};
}

bool ValidSignalPoint(const AcceptedSignalPoint & point)
{
    return std::isfinite(point.amplitude) && point.amplitude >= 0. &&
        std::isfinite(point.width) && point.width > 0. && std::isfinite(point.charge);
}

Ratio BoundedSignedFraction(const WideSignal & gaussian, const WideSignal & charge)
{
    const WideSignal magnitude = gaussian + abs(charge);
    if (magnitude == 0.) return {{}, RatioStatus::ZeroDenominator};
    return NarrowSignal(charge / magnitude);
}

} // namespace

// As with the accepted width median, average the two middle values for even
// populations without overflowing. Zero is a legitimate amplitude.
std::optional<double> NonnegativeSignalMedian(std::vector<double> values)
{
    if (values.empty()) return {};
    const auto middle = values.begin() + static_cast<std::ptrdiff_t>(values.size() / 2);
    std::nth_element(values.begin(), middle, values.end());
    if (values.size() % 2) return *middle;
    return std::midpoint(*std::max_element(values.begin(), middle), *middle);
}

AcceptedJointSignal ExtractAcceptedJointSignal(const JointAnalysisResult & joint)
{
    using Status = JointCheckStatus;
    using Boundary = joint_component::WidthBoundaryStatus;
    AcceptedJointSignal run;
    if (joint.contributor_reconstruction)
        run.run_id = joint.contributor_reconstruction->joint_run_id;
    if (!joint.selection_domain) return run;
    const auto & domain = *joint.selection_domain;
    if (!domain.IsValid(joint.atom_ids.size())) return run;
    run.fixed_halos = joint.atom_ids.size() - domain.FittingCount();
    if (!IsQualifiedJointAnalysisResult(joint) || !joint.assembled_state || !joint.target_evidence ||
        joint.target_evidence->contract != JointTargetPointValidationContractVersion ||
        !domain.MatchesFittingContributors(joint.fitting_to_original_contributors))
        return run;

    const auto count = domain.FittingCount();
    if (joint.assembled_state->tau.size() != count) return run;
    std::vector<const JointAtomPointValidation *> quality(joint.atom_ids.size());
    for (const auto & point : joint.target_evidence->point_atoms)
    {
        if (point.atom >= quality.size() || quality[point.atom]) return run;
        quality[point.atom] = &point;
    }

    const auto bounds = detail::AcceptedWidthBounds(joint);
    std::vector<double> widths;
    std::vector<bool> assigned(joint.atom_ids.size());
    // Publication uses component state. Assembled tau can differ by one ULP
    // after recomputation even when the accepted component log_tau agrees.
    for (const auto & component : joint.components)
    {
        if (!component.state || component.runtime_convergence != Status::Passed ||
            component.target_runtime_convergence != Status::Passed) return run;
        const auto & atoms = component.layout ? component.layout->full_atoms : component.atoms;
        const auto & state = *component.state;
        if (state.ac.size() != 2 * atoms.size() || state.tau.size() != atoms.size() ||
            state.log_tau.size() != atoms.size()) return run;
        for (std::size_t i = 0; i < atoms.size(); ++i)
        {
            const auto atom = atoms[i];
            if (atom >= assigned.size() || assigned[atom]) return run;
            assigned[atom] = true;
            const auto role = domain.RoleOf(atom);
            if (!IsFittingTarget(role)) return run;
            const auto * point = quality[atom];
            const auto boundary = bounds.Classify(state.log_tau[i]);
            const auto width = state.tau[i];
            if (!point || point->component_convergence != Status::Passed || point->parameter_validity != Status::Passed ||
                !std::isfinite(width) || width <= 0. || boundary == Boundary::Unavailable) continue;
            const auto & identity = joint.atom_ids[atom];
            const auto serial = std::stoi(identity);
            if (std::to_string(serial) != identity ||
                !run.points.emplace(serial, AcceptedSignalPoint{state.ac[2 * i], width, state.ac[2 * i + 1],
                    role, boundary}).second)
                return run;
            widths.push_back(width);
        }
    }
    // The persisted, certified assembled state must account for the full optimized mapping.
    run.complete = run.points.size() == count;
    if (run.complete) run.median = NonnegativeSignalMedian(std::move(widths));
    return run;
}

IntegratedJointSignal IntegrateAcceptedJointSignal(const AcceptedSignalPoint & point)
{
    if (!ValidSignalPoint(point)) return {};
    IntegratedJointSignal result;
    const auto [center, gaussian, charge] = EvaluateJointModelResponseFeatures(
        GaussianModel3D{point.amplitude, point.width, point.charge});
    if (!std::isfinite(gaussian) || !std::isfinite(charge) || gaussian < 0.)
    {
        result.integral_fraction.status = result.integrated_magnitude.status = RatioStatus::InvalidNumerator;
        return result;
    }
    if ((gaussian == 0. && point.amplitude != 0.) || (charge == 0. && point.charge != 0.))
    {
        result.integral_fraction.status = result.integrated_magnitude.status = RatioStatus::Underflow;
        return result;
    }
    result.integral_fraction = BoundedSignedFraction(WideSignal{gaussian}, WideSignal{charge});
    result.integrated_magnitude = NarrowSignal(WideSignal{gaussian} + std::abs(charge));
    return result;
}

} // namespace rhbm_gem::core::classifier

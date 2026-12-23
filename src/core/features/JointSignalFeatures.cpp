#include "core/features/JointSignalFeatures.hpp"
#include "core/estimator/joint_component/ContributorReconstruction.hpp"

#include <rhbm_gem/utils/hrl/GaussianEstimationTypes.hpp>
#include <rhbm_gem/utils/math/GaussianModel3D.hpp>

#include <boost/math/constants/constants.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>

namespace rhbm_gem::core::features {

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

bool ValidSignalParameters(double amplitude, double width, double charge)
{
    return std::isfinite(amplitude) && amplitude >= 0. &&
        std::isfinite(width) && width > 0. && std::isfinite(charge);
}

bool ValidSignalPoint(const AcceptedSignalPoint & point)
{
    return ValidSignalParameters(point.amplitude, point.width, point.charge);
}

std::pair<double, double> IntegrateSphere(double amplitude, double width, double charge)
{
    // Integrate both signal components over the same 1 Å sphere.
    constexpr double radius{1.0};
    using boost::math::constants::pi;
    using boost::math::constants::root_two;
    using boost::math::constants::root_two_div_pi;
    static const WideSignal four_pi{ 4 * pi<WideSignal>() };
    const WideSignal inverse_width{ WideSignal{1} / width };
    WideSignal gaussian_mass, charge_volume;
    if (width >= radius)
    {
        const WideSignal x{ radius * inverse_width };
        const double y{ -0.5 * static_cast<double>(x * x) };
        double gaussian_sum{}, charge_sum{};
        // Integrate the exp and erf series term by term. For x <= 1 the
        // first omitted term is bounded by (1/2)^15 / (15! * 33) in each sum.
        for (int n = 14; n >= 0; --n)
        {
            const double step{ y / (n + 1) };
            gaussian_sum = 1.0 / (2 * n + 3) + step * gaussian_sum;
            charge_sum = 1.0 / ((2 * n + 1) * (2 * n + 3)) + step * charge_sum;
        }
        gaussian_mass = root_two_div_pi<WideSignal>() * x * x * x * gaussian_sum;
        charge_volume = four_pi * root_two_div_pi<WideSignal>() * (radius * radius) * x * charge_sum;
    }
    else if (width <= radius / 64.0)
    {
        // At x >= 64 the omitted exponential tails are below binary64
        // precision. The charge integral still has its algebraic width correction.
        gaussian_mass = 1;
        charge_volume = (four_pi / 2) * (radius * radius - WideSignal{width} * width);
    }
    else
    {
        const double x{ radius / width };
        const double erf{ std::erf(x / root_two<double>()) };
        const double exponential{ root_two_div_pi<double>() * std::exp(-0.5 * x * x) };
        gaussian_mass = erf - x * exponential;
        charge_volume = (four_pi / 2) *
            ((radius * radius - width * width) * erf + radius * width * exponential);
    }
    const auto narrow = [](const WideSignal & value) {
        if (abs(value) > std::numeric_limits<double>::max()) return std::numeric_limits<double>::quiet_NaN();
        return static_cast<double>(value);
    };
    return {narrow(gaussian_mass * amplitude), narrow(charge_volume * charge)};
}

Ratio BoundedSignedFraction(const WideSignal & gaussian, const WideSignal & charge)
{
    const WideSignal magnitude = gaussian + abs(charge);
    if (magnitude == 0.) return {{}, RatioStatus::ZeroDenominator};
    return NarrowSignal(charge / magnitude);
}

} // namespace

// Average the two middle values without overflowing.
std::optional<double> SignalMedian(std::vector<double> values)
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
            const AcceptedSignalPoint accepted{state.ac[2 * i], width, state.ac[2 * i + 1], role, boundary};
            if (!point || point->component_convergence != Status::Passed || point->parameter_validity != Status::Passed ||
                !ValidSignalPoint(accepted) || boundary == Boundary::Unavailable) continue;
            const auto & identity = joint.atom_ids[atom];
            const auto serial = std::stoi(identity);
            if (std::to_string(serial) != identity ||
                !run.points.emplace(serial, accepted).second)
                return run;
        }
    }
    // All fitted contributors must be assigned. A point can still lack qualified parameters.
    run.structurally_valid = std::ranges::all_of(joint.fitting_to_original_contributors,
        [&](std::size_t atom) { return assigned[atom]; });
    run.complete = run.structurally_valid && run.points.size() == count;
    return run;
}

bool MatchesAcceptedOutputPoint(const LocalStageEstimate & stage, const AcceptedSignalPoint & point)
{
    return stage.source.method == EstimateMethod::JointComponents &&
        stage.source.role == FittingRole::OutputTarget && stage.convergence == JointCheckStatus::Passed &&
        stage.point && stage.point->GetAmplitude() == point.amplitude &&
        stage.point->GetWidth() == point.width && stage.point->GetOffset() == point.charge;
}

IntegratedJointSignal IntegrateModelSignal(double amplitude, double width, double coefficient)
{
    if (!ValidSignalParameters(amplitude, width, coefficient)) return {};
    IntegratedJointSignal result;
    const auto [gaussian, charge] = IntegrateSphere(amplitude, width, coefficient);
    if (!std::isfinite(gaussian) || !std::isfinite(charge) || gaussian < 0.)
    {
        result.integral_fraction.status = result.integrated_magnitude.status = RatioStatus::InvalidNumerator;
        return result;
    }
    if ((gaussian == 0. && amplitude != 0.) || (charge == 0. && coefficient != 0.))
    {
        result.integral_fraction.status = result.integrated_magnitude.status = RatioStatus::Underflow;
        return result;
    }
    result.integral_fraction = BoundedSignedFraction(WideSignal{gaussian}, WideSignal{charge});
    result.integrated_magnitude = NarrowSignal(WideSignal{gaussian} + std::abs(charge));
    return result;
}

PreparedJointSignal PrepareJointSignalStatistics(const AcceptedJointSignal & run)
{
    using Boundary = joint_component::WidthBoundaryStatus;
    PreparedJointSignal prepared;
    auto & statistics = prepared.statistics;
    std::vector<double> widths, magnitudes;
    for (const auto & [serial, point] : run.points)
    {
        if (!ValidSignalPoint(point) || !IsFittingTarget(point.role)) continue;
        statistics.accepted_output += point.role == FittingRole::OutputTarget;
        statistics.accepted_buffer += point.role == FittingRole::BufferTarget;
        statistics.lower_bound += point.boundary == Boundary::LowerBound;
        statistics.upper_bound += point.boundary == Boundary::UpperBound;
        widths.push_back(point.width);
        const auto response = IntegrateModelSignal(point.amplitude, point.width, point.charge);
        prepared.responses.emplace(serial, response);
        if (response.integrated_magnitude.value) magnitudes.push_back(*response.integrated_magnitude.value);
    }
    if (run.complete && widths.size() == run.points.size())
    {
        statistics.median_width = SignalMedian(std::move(widths));
        if (magnitudes.size() == run.points.size())
            statistics.median_magnitude = SignalMedian(std::move(magnitudes));
    }
    return prepared;
}

NormalizedJointSignal NormalizeModelSignal(double width, const IntegratedJointSignal & response,
    const JointSignalStatistics & statistics)
{
    const auto & magnitude = statistics.median_magnitude;
    return {
        !response.integrated_magnitude.value ? response.integrated_magnitude :
            magnitude ? SignalRatio(*response.integrated_magnitude.value, *magnitude) : Ratio{},
        statistics.median_width ? SignalRatio(width, *statistics.median_width) : Ratio{},
        response.integral_fraction,
    };
}

NormalizedJointSignal NormalizeJointSignal(int serial, const AcceptedJointSignal & run,
    const PreparedJointSignal & prepared)
{
    const auto it = prepared.responses.find(serial);
    if (it == prepared.responses.end()) return {};
    const auto & point = run.points.at(serial);
    return NormalizeModelSignal(point.width, it->second, prepared.statistics);
}

} // namespace rhbm_gem::core::features

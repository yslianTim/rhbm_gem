#pragma once

#include "core/classifier/ClassificationEvaluation.hpp"
#include "core/estimator/joint_component/ContributorReconstruction.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

namespace rhbm_gem::core::classifier::study {

enum class RatioStatus { Available, MissingPoint, InvalidNumerator, InvalidDenominator, ZeroDenominator, Overflow, Underflow };

inline std::string_view RatioStatusName(RatioStatus status)
{
    constexpr std::array names{"available", "missing-point", "nonfinite-numerator", "invalid-denominator",
        "zero-denominator", "division-overflow", "nonzero-ratio-underflow"};
    return names.at(static_cast<std::size_t>(status));
}

struct Ratio
{
    std::optional<double> value;
    RatioStatus status{RatioStatus::MissingPoint};
};

inline Ratio SignalRatio(double numerator, double denominator)
{
    if (!std::isfinite(numerator)) return {{}, RatioStatus::InvalidNumerator};
    if (!std::isfinite(denominator) || denominator < 0.) return {{}, RatioStatus::InvalidDenominator};
    if (denominator == 0.) return {{}, RatioStatus::ZeroDenominator};
    const double value = numerator / denominator;
    if (!std::isfinite(value)) return {{}, RatioStatus::Overflow};
    if (value == 0. && numerator != 0.) return {{}, RatioStatus::Underflow};
    return {value, RatioStatus::Available};
}

inline std::optional<double> AcceptedWidthMedian(std::vector<double> widths)
{
    std::erase_if(widths, [](double width) { return !std::isfinite(width) || width <= 0.; });
    if (widths.empty()) return std::nullopt;
    const auto middle = widths.begin() + static_cast<std::ptrdiff_t>(widths.size() / 2);
    std::nth_element(widths.begin(), middle, widths.end());
    if (widths.size() % 2) return *middle;
    return std::midpoint(*std::max_element(widths.begin(), middle), *middle);
}

struct AcceptedSignalPoint
{
    double amplitude, width, charge;
    FittingRole role;
    joint_component::WidthBoundaryStatus boundary;
    std::string conditioning;
};

struct JointSignalRun
{
    std::string run_id;
    std::size_t outputs{}, buffers{}, fixed_halos{};
    bool complete{};
    std::map<int, AcceptedSignalPoint> points;
    std::optional<double> median, output_median, interior_median, adequate_median, calibration_q50;
};

inline JointSignalRun ExtractJointSignal(const JointAnalysisResult & joint)
{
    using Status = JointCheckStatus;
    using Boundary = joint_component::WidthBoundaryStatus;
    JointSignalRun run;
    if (joint.contributor_reconstruction)
        run.run_id = joint.contributor_reconstruction->joint_run_id;
    if (!joint.selection_domain) return run;
    const auto & domain = *joint.selection_domain;
    if (!domain.IsValid(joint.atom_ids.size())) return run;
    run.outputs = domain.output_indices.size();
    run.buffers = domain.buffer_indices.size();
    run.fixed_halos = joint.atom_ids.size() - domain.FittingCount();
    for (const auto & check : joint.evidence)
        if (check.name == "global-width-calibration" && check.status == Status::Passed)
            run.calibration_q50 = check.value;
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
    std::vector<double> widths, output, interior, adequate;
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
                    role, boundary, point->local_conditioning}).second)
                return run;
            widths.push_back(width);
            if (role == FittingRole::OutputTarget) output.push_back(width);
            if (boundary == Boundary::Interior) interior.push_back(width);
            if (point->local_conditioning == "Adequate") adequate.push_back(width);
        }
    }
    // The persisted, certified assembled state must account for the full optimized mapping.
    run.complete = run.points.size() == count;
    if (run.complete) run.median = AcceptedWidthMedian(std::move(widths));
    run.output_median = AcceptedWidthMedian(std::move(output));
    run.interior_median = AcceptedWidthMedian(std::move(interior));
    run.adequate_median = AcceptedWidthMedian(std::move(adequate));
    return run;
}

struct DerivedSignalRecord
{
    std::optional<AcceptedSignalPoint> point;
    Ratio charge_to_amplitude, relative_width;
};

inline DerivedSignalRecord ExtractDerivedSignal(const JointSignalRun & run, int serial)
{
    const auto it = run.points.find(serial);
    if (it == run.points.end()) return {};
    const auto & point = it->second;
    return {point, SignalRatio(point.charge, point.amplitude),
        run.median ? SignalRatio(point.width, *run.median) : Ratio{}};
}

enum class SignalColumn { Amplitude, Width, Charge, ChargeToAmplitude, RelativeWidth };
inline constexpr std::array kSignalColumnNames{"joint amplitude", "joint width", "joint charge coefficient",
    "joint charge-to-amplitude ratio", "joint width relative to global joint median"};
using SignalLayout = std::vector<SignalColumn>;

inline const std::array<SignalLayout, 8> kSignalLayouts{{
    {SignalColumn::Amplitude, SignalColumn::Width, SignalColumn::Charge},
    {SignalColumn::ChargeToAmplitude},
    {SignalColumn::RelativeWidth},
    {SignalColumn::ChargeToAmplitude, SignalColumn::RelativeWidth},
    {SignalColumn::Amplitude, SignalColumn::RelativeWidth, SignalColumn::Charge},
    {SignalColumn::ChargeToAmplitude, SignalColumn::Width},
    {SignalColumn::Amplitude, SignalColumn::ChargeToAmplitude, SignalColumn::RelativeWidth},
    {SignalColumn::Amplitude, SignalColumn::Width, SignalColumn::Charge, SignalColumn::ChargeToAmplitude,
        SignalColumn::RelativeWidth}
}};

inline ClassificationDataset::ResearchFeatures SignalFeatureRows(std::span<const DerivedSignalRecord> records,
    std::span<const SignalColumn> layout, bool robust)
{
    ClassificationDataset::ResearchFeatures result;
    for (const auto column : layout)
    {
        if (robust && column != SignalColumn::RelativeWidth) result.asinh_columns.set(result.names.size());
        result.names.emplace_back(kSignalColumnNames.at(static_cast<std::size_t>(column)));
    }
    result.rows.reserve(records.size());
    for (const auto & record : records)
    {
        auto & raw = result.rows.emplace_back();
        if (!record.point) continue;
        const auto & p = *record.point;
        const std::array<std::optional<double>, 5> values{p.amplitude, p.width, p.charge,
            record.charge_to_amplitude.value, record.relative_width.value};
        FeatureVector row{};
        bool complete = true;
        for (std::size_t i = 0; i < layout.size(); ++i)
        {
            const auto value = values.at(static_cast<std::size_t>(layout[i]));
            if (!value || !std::isfinite(*value))
            {
                complete = false;
                break;
            }
            row[i] = *value;
        }
        if (complete) raw = row;
    }
    return result;
}

inline ClassificationDataset WithSignalBlock(const ClassificationDataset & source,
    std::span<const DerivedSignalRecord> records, std::span<const SignalColumn> layout, bool peeling)
{
    auto dataset = source;
    auto rows = SignalFeatureRows(records, layout, true);
    // Keep a common canonical prefix so zero-weight block exclusion retains its existing mapping.
    for (std::size_t i = 0; i < rows.rows.size(); ++i)
    {
        auto & row = rows.rows[i];
        if (!row) continue;
        const auto & sample = source.samples.at(i);
        if (sample.missing[0] || sample.missing[1] || (peeling && (sample.missing[2] || sample.missing[3])))
        {
            row.reset();
            continue;
        }
        std::move_backward(row->begin(), row->begin() + static_cast<std::ptrdiff_t>(layout.size()),
            row->begin() + static_cast<std::ptrdiff_t>(4 + layout.size()));
        std::copy_n(sample.local_features.features.begin(), 2, row->begin());
        for (const auto axis : {2u,3u}) (*row)[axis] = peeling ? sample.local_features.features[axis] : 0.;
    }
    rows.asinh_columns <<= 4;
    rows.names.insert(rows.names.begin(), kLocalFittingFeatureNames.begin(), kLocalFittingFeatureNames.begin() + 4);
    dataset.research = std::move(rows);
    return dataset;
}

} // namespace rhbm_gem::core::classifier::study

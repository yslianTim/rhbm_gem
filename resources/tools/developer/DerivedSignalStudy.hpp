#pragma once

#include "core/classifier/ClassificationEvaluation.hpp"
#include "core/classifier/ClassificationSignal.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

namespace rhbm_gem::core::classifier::study {

inline std::optional<double> AcceptedWidthMedian(std::vector<double> widths)
{
    std::erase_if(widths, [](double width) { return !std::isfinite(width) || width <= 0.; });
    if (widths.empty()) return std::nullopt;
    const auto middle = widths.begin() + static_cast<std::ptrdiff_t>(widths.size() / 2);
    std::nth_element(widths.begin(), middle, widths.end());
    if (widths.size() % 2) return *middle;
    return std::midpoint(*std::max_element(widths.begin(), middle), *middle);
}

struct JointSignalRun : AcceptedJointSignal
{
    std::optional<double> output_median, interior_median, adequate_median, calibration_q50;
};

inline JointSignalRun ExtractJointSignal(const JointAnalysisResult & joint)
{
    using Boundary = joint_component::WidthBoundaryStatus;
    JointSignalRun run;
    static_cast<AcceptedJointSignal &>(run) = ExtractAcceptedJointSignal(joint);
    if (joint.selection_domain && joint.selection_domain->IsValid(joint.atom_ids.size()))
        for (const auto & check : joint.evidence)
            if (check.name == "global-width-calibration" && check.status == JointCheckStatus::Passed)
                run.calibration_q50 = check.value;
    std::vector<double> output, interior, adequate;
    for (const auto & [serial, point] : run.points)
    {
        if (point.role == FittingRole::OutputTarget) output.push_back(point.width);
        if (point.boundary == Boundary::Interior) interior.push_back(point.width);
        if (point.conditioning == "Adequate") adequate.push_back(point.width);
    }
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

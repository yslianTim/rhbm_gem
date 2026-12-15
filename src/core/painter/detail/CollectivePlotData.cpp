#include "CollectivePlotData.hpp"

#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>
#include <rhbm_gem/utils/domain/StringHelper.hpp>

#include <algorithm>
#include <cmath>
#include <sstream>

namespace rhbm_gem::painter_internal {
namespace {

SampleStatistics Summarize(const std::vector<double> & values)
{
    // Average incrementally, then accumulate the scaled norm without squaring large deviations.
    SampleStatistics result;
    for (std::size_t i = 0; i < values.size(); ++i)
        result.mean = std::lerp(result.mean, values[i], 1. / static_cast<double>(i + 1));
    if (values.size() > 1)
    {
        const double scale = std::sqrt(static_cast<double>(values.size() - 1));
        double sd{};
        for (const double value : values)
            sd = std::hypot(sd, (value - result.mean) / scale);
        if (std::isfinite(sd)) result.standard_deviation = sd;
    }
    return result;
}

CollectiveModelStatistics PrepareModel(const ModelObject & model)
{
    CollectiveModelStatistics result;
    result.model_key = model.GetKeyTag();
    auto method = model.GetResolutionMethod();
    auto emd = model.GetEmdID();
    string_helper::ToUpperCase(method);
    string_helper::ToUpperCase(emd);
    const bool fsc = method == "FSC" || method.starts_with("FSC ") ||
        method == "FOURIER SHELL CORRELATION" || method.starts_with("FOURIER SHELL CORRELATION ");
    if (fsc && emd.find("SIMULATION") == std::string::npos &&
        std::isfinite(model.GetResolution()) && model.GetResolution() > 0.)
    {
        result.fsc_resolution = model.GetResolution();
        result.fsc_0143 = method == "FSC 0.143 CUT-OFF" || method == "FSC 0.143";
    }
    const auto label = "CollectivePainter: " + result.model_key;
    if (!result.fsc_resolution)
        Logger::Log(LogLevel::Info, label + " omitted from FSC plots (no valid FSC resolution).");

    const auto groups = CollectMainChainGroupPlotPoints(model, false);
    for (std::size_t i = 0; i < result.spots.size(); ++i)
    {
        const auto spot = kMainChainGroupSpots[i];
        auto & stats = result.spots[i];
        stats = SummarizeGroupSignals(groups.points, spot);
        std::ostringstream message;
        message << label << " " << ChemicalDataHelper::GetLabel(spot) << " n=" << stats.residue_support.size();
        for (const auto residue : stats.residue_support) message << " " << ChemicalDataHelper::GetLabel(residue);
        if (stats.residue_support.size() < 2) message << " (skipped, sample SD requires at least two groups)";
        Logger::Log(LogLevel::Info, message.str());
    }
    return result;
}

} // namespace

CollectiveSpotStatistics SummarizeGroupSignals(const std::vector<GroupPlotPoint> & points, Spot spot)
{
    CollectiveSpotStatistics stats;
    std::vector<double> widths;
    std::array<std::vector<double>, 3> signals;
    for (const auto & point : points)
    {
        if (point.spot != spot || !ChemicalDataHelper::IsStandardAminoAcid(point.residue) ||
            !point.signal || !std::isfinite(point.width) || point.width <= 0. ||
            !std::ranges::all_of(*point.signal, [](double v) { return std::isfinite(v); })) continue;
        stats.residue_support.push_back(point.residue);
        widths.push_back(point.width);
        for (std::size_t i = 0; i < signals.size(); ++i) signals[i].push_back((*point.signal)[i]);
    }
    stats.width = Summarize(widths);
    for (std::size_t i = 0; i < signals.size(); ++i) stats.signal[i] = Summarize(signals[i]);
    return stats;
}

std::vector<CollectiveSeries> PrepareCollectivePlotData(
    const core::ModelObjectList & models, const core::ReferenceModelGroupMap & references)
{
    std::vector<CollectiveSeries> series;
    const auto append = [&](const std::string & name, const core::ModelObjectList & members) {
        auto & group = series.emplace_back(CollectiveSeries{name, {}});
        for (const auto * model : members) group.models.push_back(PrepareModel(*model));
    };
    append("Input models", models);
    std::vector<std::string> names;
    for (const auto & [name, members] : references) names.push_back(name);
    std::ranges::sort(names);
    for (const auto & name : names) append(name, references.at(name));
    return series;
}

std::optional<CollectiveGraphPoint> GetCollectiveGraphPoint(const CollectiveModelStatistics & model,
    std::size_t column, std::size_t row, CollectivePlot plot)
{
    const auto & spot = model.spots[column];
    const auto & y = plot == CollectivePlot::WidthToFsc ? spot.width : spot.signal[row];
    if (!y.standard_deviation) return std::nullopt;
    if (plot != CollectivePlot::SignalToWidth)
    {
        if (!model.fsc_resolution) return std::nullopt;
        return CollectiveGraphPoint{*model.fsc_resolution, y.mean, 0., *y.standard_deviation};
    }
    if (!spot.width.standard_deviation) return std::nullopt;
    return CollectiveGraphPoint{spot.width.mean, y.mean, *spot.width.standard_deviation, *y.standard_deviation};
}

} // namespace rhbm_gem::painter_internal

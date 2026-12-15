#include "GroupPlotData.hpp"

#include "core/features/JointSignalFeatures.hpp"
#include "core/features/LocalGeometry.hpp"
#include "data/detail/AtomClassifier.hpp"
#include "data/detail/ModelAnalysisData.hpp"
#include "SignalPlotData.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

namespace rhbm_gem::painter_internal {
namespace {

namespace features = core::features;

bool MatchesJointRun(const ModelObject & model, const GroupParameterSummary & summary,
    const features::AcceptedJointSignal & run)
{
    if (summary.source_id.empty() || summary.member_ids.empty() ||
        (!run.run_id.empty() && summary.source_id != run.run_id)) return false;
    return std::ranges::all_of(summary.member_ids, [&](int id) {
        const auto * stage = GetJointOutputEstimate(*model.FindAtomPtr(id));
        const auto point = run.points.find(id);
        return stage && stage->source.run_id == summary.source_id && point != run.points.end() &&
            point->second.role == FittingRole::OutputTarget &&
            features::MatchesAcceptedOutputPoint(*stage, point->second);
    });
}

} // namespace

MainChainGroupPlotData CollectMainChainGroupPlotPoints(const ModelObject & model, bool include_geometry)
{
    MainChainGroupPlotData data;
    const auto view = model.GetAnalysisView();
    const auto & groups = ModelAnalysisData::Of(model).AtomGroupEntry();
    const auto & joint = view.GetJointResult();
    const auto run = joint ? features::ExtractAcceptedJointSignal(*joint) : features::AcceptedJointSignal{};
    const auto statistics = features::PrepareJointSignalStatistics(run).statistics;
    std::optional<features::LocalGeometryContext> geometry_context;
    if (include_geometry) geometry_context.emplace(model);
    std::map<std::string, std::size_t> unavailable;
    for (const auto residue : ChemicalDataHelper::GetStandardAminoAcidList())
        data.residue_positions.try_emplace(residue);
    for (std::size_t spot_index = 0; spot_index < kMainChainGroupSpots.size(); ++spot_index)
    {
        const auto spot = kMainChainGroupSpots[spot_index];
        auto & keys = data.keys_by_spot[spot];
        for (const auto key : data_internal::GetMainChainGroupKeyList(spot_index))
        {
            if (!view.HasAtomGroup(key)) continue;
            keys.push_back(key);
            const auto residue = data_internal::GetResidueFromGroupKey(key);
            data.residue_positions.try_emplace(residue);
            const auto & summary = groups.GetParameterSummary(key);
            if (!summary || summary->status != EvidenceStatus::Available || !summary->inference)
            {
                ++unavailable["Group Prior unavailable"];
                continue;
            }
            const auto & prior = summary->inference->prior.GetModel();
            const double amplitude = prior.GetAmplitude(), width = prior.GetWidth(), charge = prior.GetOffset();
            if (!std::isfinite(amplitude) || amplitude <= 0. || !std::isfinite(width) ||
                width <= 0. || !std::isfinite(charge))
            {
                ++unavailable["invalid Group Prior"];
                continue;
            }

            auto & point = data.points.emplace_back(GroupPlotPoint{key, residue, spot, width, {}, {}});
            if (!run.complete)
                ++unavailable["complete accepted Joint population unavailable"];
            else if (!MatchesJointRun(model, *summary, run))
                ++unavailable["Group Prior source disagrees with the accepted Joint run"];
            else
            {
                const auto response = features::IntegrateModelSignal(amplitude, width, charge);
                const auto signal = features::NormalizeModelSignal(amplitude, width, charge, response, statistics);
                const auto & m = signal.magnitude;
                const auto & w = signal.width;
                const auto & f = signal.integral_fraction;
                if (m.value && w.value && f.value)
                    point.signal = std::array{*m.value, *w.value, *f.value};
                else if (!statistics.median_magnitude || !statistics.median_width)
                    ++unavailable["Joint normalization scale unavailable"];
                else
                    ++unavailable[std::string(features::RatioStatusName(!m.value ? m.status : !w.value ? w.status : f.status))];
            }

            if (!geometry_context) continue;
            std::vector<double> sums, distances;
            for (const int id : summary->member_ids)
            {
                const auto * atom = model.FindAtomPtr(id);
                if (atom->GetElement() == Element::HYDROGEN) continue;
                if (const auto geometry = geometry_context->FindNormalized(*atom))
                {
                    sums.push_back((*geometry)[0]);
                    distances.push_back((*geometry)[1]);
                }
            }
            if (!sums.empty())
                point.geometry = std::array{*features::NonnegativeSignalMedian(std::move(sums)),
                    *features::NonnegativeSignalMedian(std::move(distances))};
        }
    }
    int position{};
    for (auto & [residue, x] : data.residue_positions) x = position++;
    for (const auto & [reason, count] : unavailable)
        Logger::Log(LogLevel::Warning, "GroupPlotData: excluded " + std::to_string(count) +
            " group(s) from signal features for " + reason + ".");
    return data;
}

} // namespace rhbm_gem::painter_internal

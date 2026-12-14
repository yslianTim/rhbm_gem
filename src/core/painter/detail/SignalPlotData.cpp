#include "SignalPlotData.hpp"

#include "core/features/JointSignalFeatures.hpp"
#include "core/features/LocalGeometry.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#include <map>

namespace rhbm_gem::painter_internal {

const LocalStageEstimate * GetJointOutputEstimate(const AtomObject & atom)
{
    const auto view{ AtomLocalPotentialView::For(atom) };
    if (!view.IsAvailable()) return nullptr;
    const auto & stage{ view.GetJointStageEstimate() };
    return stage.source.method == EstimateMethod::JointComponents && stage.source.role == FittingRole::OutputTarget
        ? &stage : nullptr;
}

std::vector<SignalPlotPoint> CollectJointParameterPlotPoints(const ModelObject & model)
{
    std::vector<SignalPlotPoint> points;
    points.reserve(model.GetSelectedAtomCount());
    for (const auto * atom : model.GetSelectedAtoms())
    {
        const auto * stage{ GetJointOutputEstimate(*atom) };
        if (!stage || !stage->point) continue;
        const auto & point{ *stage->point };
        points.push_back({atom, {point.GetAmplitude(), point.GetWidth(), point.GetOffset()}});
    }
    return points;
}

std::vector<SignalPlotPoint> CollectNormalizedSignalPlotPoints(const ModelObject & model)
{
    namespace features = core::features;
    const auto & joint{ model.GetAnalysisView().GetJointResult() };
    if (!joint)
    {
        Logger::Log(LogLevel::Warning, "SignalPainter: no saved Joint result for signal features.");
        return {};
    }

    // Use the entire run, including unselected Output targets and accepted Buffer targets.
    const auto run{ features::ExtractAcceptedJointSignal(*joint) };
    if (!run.structurally_valid)
    {
        Logger::Log(LogLevel::Warning, "SignalPainter: no structurally valid accepted Joint population for signal features.");
        return {};
    }
    const auto prepared{ features::PrepareJointSignalStatistics(run) };
    if (!run.complete)
        Logger::Log(LogLevel::Warning, "SignalPainter: incomplete accepted Joint population for signal normalization.");

    std::vector<SignalPlotPoint> points;
    points.reserve(model.GetSelectedAtomCount());
    std::map<std::string, std::size_t> omitted;
    constexpr std::array labels{ "magnitude", "width", "charge fraction" };
    for (const auto * atom : model.GetSelectedAtoms())
    {
        if (atom->GetElement() == Element::HYDROGEN) continue;
        const auto * stage{ GetJointOutputEstimate(*atom) };
        if (!stage) continue;
        const auto serial{ atom->GetSerialID() };
        const auto point{ run.points.find(serial) };
        if (point != run.points.end() &&
            (point->second.role != FittingRole::OutputTarget ||
             (!run.run_id.empty() && stage->source.run_id != run.run_id) ||
             !features::MatchesAcceptedOutputPoint(*stage, point->second)))
        {
            ++omitted["JointStage point mismatch"];
            continue;
        }

        const auto signal{ features::NormalizeJointSignal(serial, run, prepared) };
        const std::array ratios{ signal.magnitude, signal.width, signal.integral_fraction };
        std::array<double, 3> values;
        bool available{ true };
        for (std::size_t i = 0; i < ratios.size(); ++i)
        {
            if (ratios[i].status == features::RatioStatus::Available && ratios[i].value)
            {
                values[i] = *ratios[i].value;
                continue;
            }
            ++omitted[std::string(labels[i]) + " " + std::string(features::RatioStatusName(ratios[i].status))];
            available = false;
        }
        if (available) points.push_back({atom, values});
    }
    for (const auto & [reason, count] : omitted)
        Logger::Log(LogLevel::Warning, "SignalPainter: excluded " + std::to_string(count) + " output atom(s) for " + reason + ".");
    return points;
}

std::vector<GeometryPlotPoint> CollectGeometryPlotPoints(const ModelObject & model)
{
    namespace features = core::features;
    const features::LocalGeometryContext context{model};
    std::vector<GeometryPlotPoint> points;
    points.reserve(model.GetSelectedAtomCount());
    for (const auto * atom : model.GetSelectedAtoms())
    {
        if (atom->GetElement() == Element::HYDROGEN || !GetJointOutputEstimate(*atom)) continue;
        auto geometry = context.Find(*atom);
        if (!geometry) continue;
        features::DecodeFeatureValues(*geometry);
        geometry->front() = features::NormalizeNeighborDistanceSum(geometry->front());
        points.push_back({atom, *geometry});
    }
    return points;
}

} // namespace rhbm_gem::painter_internal

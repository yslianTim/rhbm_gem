#include "core/classifier/ClassificationFeatures.hpp"
#include "core/classifier/ClassificationSignal.hpp"
#include "core/classifier/LocalGeometry.hpp"

#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>

namespace rhbm_gem::core::classifier {
namespace {

using Clock = std::chrono::steady_clock;
using AtomInventory = std::map<int, const AtomObject *>;

AcceptedJointSignal PrepareJointSignal(const JointAnalysisResult & joint,
    const AtomInventory & atoms, const AtomInventory & output)
{
    const auto & metadata = joint.metadata;
    const auto & normalization = metadata.map_normalization;
    const auto & solver = metadata.solver;
    if (!metadata.model_sha256 || !metadata.map_sha256 || !normalization ||
        !normalization->requested || !normalization->applied || !std::isfinite(normalization->divisor) ||
        normalization->divisor <= 0. || !metadata.software || !solver ||
        solver->contract_version != JointSolverProvenanceContractVersion || solver->sparse_backend != "EIGEN" ||
        solver->search_method != "gauss-seidel-bcd" || solver->bcd_policy_version != BcdPolicyContractVersion ||
        solver->bcd_core_atoms != 12 || solver->bcd_maximum_sweeps != 300 || solver->bcd_order != "forward" ||
        solver->bcd_local_search != BcdBoundedLocalSearchName)
        throw std::invalid_argument("Incompatible Joint Model/Map, solver or normalization provenance.");

    if (joint.parameterization_contract != JointBufferExpansionParameterizationContract ||
        !joint.selection_domain || !joint.selection_domain->IsValid(joint.atom_ids.size()) ||
        joint.selection_domain->contributor_policy != BufferExpansionContributorPolicy)
        throw std::invalid_argument("Invalid Joint selection or contributor role contract.");
    const auto & domain = *joint.selection_domain;
    std::set<int> contributors;
    std::size_t output_count{};
    for (std::size_t index = 0; index < joint.atom_ids.size(); ++index)
    {
        const auto & identity = joint.atom_ids[index];
        const auto serial = std::stoi(identity);
        if (std::to_string(serial) != identity || !atoms.contains(serial) || !contributors.insert(serial).second)
            throw std::invalid_argument("Invalid or duplicate Joint contributor identity.");
        if (domain.RoleOf(index) == FittingRole::OutputTarget)
        {
            if (!output.contains(serial))
                throw std::invalid_argument("Joint Output identities differ from the Model selection.");
            ++output_count;
        }
    }
    if (output_count != output.size())
        throw std::invalid_argument("Joint Output identities differ from the Model selection.");
    auto run = ExtractAcceptedJointSignal(joint);
    if (!IsQualifiedJointAnalysisResult(joint)) return run;

    const auto & reconstruction = joint.contributor_reconstruction;
    if (!reconstruction || run.run_id.empty() || reconstruction->contract != ContributorReconstructionContractVersion ||
        reconstruction->donor_policy != ContributorReconstructionDonorPolicy)
        throw std::invalid_argument("Invalid Joint run or Contributor Reconstruction provenance.");
    for (const std::string_view required : {"global-width-calibration", "endpoint-verification", "independent-replay"})
        if (std::ranges::count_if(joint.evidence, [&](const auto & check) { return check.name == required; }) != 1 ||
            std::ranges::none_of(joint.evidence, [&](const auto & check) {
                return check.name == required && check.status == JointCheckStatus::Passed;
            }))
            throw std::invalid_argument("Missing or inconsistent qualified Joint evidence: " + std::string(required));
    if (!run.complete)
        throw std::invalid_argument("Incomplete qualified Joint Output and Buffer population.");
    for (const auto & [serial, atom] : output)
    {
        const auto view = AtomLocalPotentialView::For(*atom);
        if (!view.IsAvailable()) throw std::invalid_argument("Missing qualified Joint Output estimate.");
        const auto & stage = view.GetJointStageEstimate();
        const auto & point = run.points.at(serial);
        if (stage.source.method != EstimateMethod::JointComponents || stage.source.role != FittingRole::OutputTarget ||
            stage.source.run_id != run.run_id || stage.convergence != JointCheckStatus::Passed ||
            !stage.point || stage.point->GetAmplitude() != point.amplitude || stage.point->GetWidth() != point.width ||
            stage.point->GetOffset() != point.charge)
            throw std::invalid_argument("Output estimate disagrees with the accepted Joint run.");
        if (const auto & peeling = view.GetPostFitPeeling(); peeling &&
            (peeling->mode != PostFitPeelingContract || peeling->source.run_id != run.run_id))
            throw std::invalid_argument("Original-grid peeling provenance disagrees with the accepted Joint run.");
    }
    return run;
}

} // namespace

PreparedClassificationFeatures PrepareClassificationFeatures(const ModelObject & model, std::span<const int> serials)
{
    const auto start = Clock::now();
    AtomInventory atoms, output;
    std::vector<const AtomObject *> context;
    for (const auto & atom : model.GetAtomList())
    {
        if (atom->GetElement() == Element::HYDROGEN) continue;
        if (!atoms.emplace(atom->GetSerialID(), atom.get()).second)
            throw std::invalid_argument("Duplicate Model atom serial in the non-hydrogen inventory.");
        if (std::ranges::all_of(atom->GetPositionRef(), [](double x) { return std::isfinite(x); }))
            context.push_back(atom.get());
    }
    for (const auto * atom : model.GetSelectedAtoms())
        if (atom->GetElement() != Element::HYDROGEN) output.emplace(atom->GetSerialID(), atom);

    auto selected = std::vector<int>(serials.begin(), serials.end());
    if (selected.empty())
        for (const auto & [serial, atom] : output) selected.push_back(serial);
    std::ranges::sort(selected);
    if (selected.empty() || std::ranges::adjacent_find(selected) != selected.end() ||
        !std::ranges::all_of(selected, [&](int serial) { return output.contains(serial); }))
        throw std::invalid_argument("Targets must be unique canonical serials from the non-hydrogen Output scope.");

    PreparedClassificationFeatures prepared;
    const auto tree = KDTreeAlgorithm<const AtomObject>::BuildKDTree(context);
    for (const auto serial : selected)
    {
        ClassificationFeatures row{ .serial = serial };
        const auto * atom = output.at(serial);
        if (std::ranges::all_of(atom->GetPositionRef(), [](double x) { return std::isfinite(x); }))
        {
            const auto g = FindLocalGeometry<const AtomObject>(tree.get(), atom, context.size());
            if (std::isfinite(g.sum) && std::isfinite(g.distance)) row.geometry = {g.sum, g.distance};
        }
        prepared.targets.push_back(std::move(row));
    }
    const auto joint_start = Clock::now();
    const auto & joint = model.GetAnalysisView().GetJointResult();
    if (!joint && std::ranges::any_of(output, [](const auto & target) {
            const auto view = AtomLocalPotentialView::For(*target.second);
            return view.IsAvailable() && view.GetJointStageEstimate().source.method == EstimateMethod::JointComponents;
        }))
        throw std::invalid_argument("Stored Joint stage estimates lack their Joint snapshot.");
    const auto run = joint ? PrepareJointSignal(*joint, atoms, output) : AcceptedJointSignal{};
    prepared.joint_run_id = run.run_id;
    prepared.fixed_halo = run.fixed_halos;
    prepared.median_width = run.median;
    std::map<int, IntegratedJointSignal> responses;
    std::vector<double> magnitudes;
    for (const auto & [serial, point] : run.points)
    {
        prepared.accepted_output += point.role == FittingRole::OutputTarget;
        prepared.accepted_buffer += point.role == FittingRole::BufferTarget;
        prepared.lower_bound += point.boundary == joint_component::WidthBoundaryStatus::LowerBound;
        prepared.upper_bound += point.boundary == joint_component::WidthBoundaryStatus::UpperBound;
        const auto response = IntegrateAcceptedJointSignal(point);
        responses.emplace(serial, response);
        if (response.integrated_magnitude.value) magnitudes.push_back(*response.integrated_magnitude.value);
    }
    if (run.complete && magnitudes.size() == run.points.size())
        prepared.median_magnitude = NonnegativeSignalMedian(std::move(magnitudes));
    const auto feature_start = Clock::now();
    for (auto & target : prepared.targets)
    {
        const auto it = responses.find(target.serial);
        if (it == responses.end())
        {
            target.signal_unavailable_reason = "missing-point";
            continue;
        }
        const auto & response = it->second;
        const auto relative_magnitude = !response.integrated_magnitude.value ? response.integrated_magnitude :
            prepared.median_magnitude ? SignalRatio(*response.integrated_magnitude.value, *prepared.median_magnitude) :
            Ratio{};
        const auto relative_width = run.median ? SignalRatio(run.points.at(target.serial).width, *run.median) : Ratio{};
        const auto & fraction = response.integral_fraction;
        if (relative_magnitude.value && relative_width.value && fraction.value)
            target.own_signal = {*relative_magnitude.value, *relative_width.value, *fraction.value};
        else
            target.signal_unavailable_reason = RatioStatusName(!relative_magnitude.value ? relative_magnitude.status :
                !relative_width.value ? relative_width.status : fraction.status);
    }
    prepared.geometry_seconds = std::chrono::duration<double>(joint_start - start).count();
    prepared.joint_statistics_seconds = std::chrono::duration<double>(feature_start - joint_start).count();
    prepared.feature_seconds = std::chrono::duration<double>(Clock::now() - feature_start).count();
    return prepared;
}

} // namespace rhbm_gem::core::classifier

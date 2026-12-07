#include "core/classifier/ClassificationFeatures.hpp"
#include "core/features/JointSignalFeatures.hpp"
#include "core/features/LocalGeometry.hpp"

#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <boost/json.hpp>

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

features::AcceptedJointSignal PrepareJointSignal(const JointAnalysisResult & joint,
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
    auto run = features::ExtractAcceptedJointSignal(joint);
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

FeatureVector DecodeClassificationFeatures(const std::array<double, 2> & geometry, std::span<const double> signal)
{
    const auto dimensions = geometry.size() + signal.size();
    if (dimensions > FeatureVector{}.size())
        throw std::invalid_argument("Incorrect number of classification features.");
    boost::json::array encoded;
    encoded.reserve(dimensions);
    for (std::size_t i = 0; i < dimensions; ++i)
    {
        const auto raw = i < geometry.size() ? geometry[i] : signal[i - geometry.size()];
        if (!std::isfinite(raw)) throw std::runtime_error("Nonfinite classification feature.");
        encoded.emplace_back(raw);
    }
    // The frozen fit consumed a decimal cache through Boost.JSON's imprecise
    // number decoder. Reproduce that boundary for fresh binary64 features.
    boost::json::parse_options options;
    options.numbers = boost::json::number_precision::imprecise;
    const auto decoded = boost::json::parse(boost::json::serialize(encoded), {}, options);
    FeatureVector packed{};
    for (std::size_t i = 0; i < dimensions; ++i) packed[i] = decoded.as_array()[i].as_double();
    return packed;
}

FeatureVector DecodeElementFeatures(const std::array<double, 2> & geometry, std::span<const double> signal)
{
    auto encoded = DecodeClassificationFeatures(geometry, signal);
    encoded[0] /= kClassificationNeighborRadius;
    return encoded;
}

std::optional<std::size_t> ClassificationLabel(Element element)
{
    switch (element)
    {
    case Element::CARBON: return 0;
    case Element::NITROGEN: return 1;
    case Element::OXYGEN: return 2;
    default: return {};
    }
}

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
            const auto g = features::FindLocalGeometry<const AtomObject>(tree.get(), atom, context.size());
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
    const auto run = joint ? PrepareJointSignal(*joint, atoms, output) : features::AcceptedJointSignal{};
    prepared.joint_run_id = run.run_id;
    prepared.fixed_halo = run.fixed_halos;
    const auto signals = features::PrepareJointSignalStatistics(run);
    const auto & statistics = signals.statistics;
    prepared.median_width = statistics.median_width;
    prepared.median_magnitude = statistics.median_magnitude;
    prepared.accepted_output = statistics.accepted_output;
    prepared.accepted_buffer = statistics.accepted_buffer;
    prepared.lower_bound = statistics.lower_bound;
    prepared.upper_bound = statistics.upper_bound;
    const auto feature_start = Clock::now();
    for (auto & target : prepared.targets)
    {
        const auto signal = features::NormalizeJointSignal(target.serial, run, signals);
        const auto & relative_magnitude = signal.magnitude;
        const auto & relative_width = signal.width;
        const auto & fraction = signal.integral_fraction;
        if (relative_magnitude.value && relative_width.value && fraction.value)
            target.own_signal = {*relative_magnitude.value, *relative_width.value, *fraction.value};
        else
            target.signal_unavailable_reason = features::RatioStatusName(!relative_magnitude.value ? relative_magnitude.status :
                !relative_width.value ? relative_width.status : fraction.status);
    }
    prepared.geometry_seconds = std::chrono::duration<double>(joint_start - start).count();
    prepared.joint_statistics_seconds = std::chrono::duration<double>(feature_start - joint_start).count();
    prepared.feature_seconds = std::chrono::duration<double>(Clock::now() - feature_start).count();
    return prepared;
}

} // namespace rhbm_gem::core::classifier

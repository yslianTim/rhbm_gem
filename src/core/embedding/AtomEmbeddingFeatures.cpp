#include "core/embedding/AtomEmbeddingFeatures.hpp"
#include "core/features/FeatureScaler.hpp"
#include "core/features/LocalGeometry.hpp"
#include "core/embedding/UmapSpotCategories.hpp"

#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>

namespace rhbm_gem::core::embedding {

namespace {

// Registry order also defines the raw CSV columns and bin medians.
constexpr auto kFeatureDefinitions = std::to_array<AtomEmbeddingFeatureDefinition>({
    { "neighbor distance sum in 2A", "Sum of Euclidean distances to other non-hydrogen neighbors within 2 Angstrom", true },
    { "distance to closest neighbor", "Euclidean distance in Angstrom to the closest other non-hydrogen atom", true },
    { "signal peeling ratio", "Signal L1 Component Occupancy Peeling Ratio", true },
    { "tail peeling ratio", "Tail L1 Component Occupancy Peeling Ratio", true },
    { "relative amplitude", "A / median(A), dimensionless", true },
    { "relative width", "tau / median(tau), dimensionless", true },
    { "global-scale normalized charge", "C * median(tau)^2 / median(A), signed dimensionless model coefficient", true },
    { "relative integrated magnitude", "M / median(M), dimensionless, with M = I_G + abs(I_C)", true },
    { "integral charge fraction", "I_C / M, signed model-response fraction in [-1, 1]", true },
});
static_assert(kFeatureDefinitions.size() == kAtomEmbeddingFeatureCount);
constexpr auto kSelectedFeatureCount = static_cast<std::size_t>(std::ranges::count_if(
    kFeatureDefinitions, &AtomEmbeddingFeatureDefinition::include_in_umap));
static_assert(kSelectedFeatureCount > 0, "At least one feature must be selected for UMAP.");

std::string FormatFeatureLocation(
    std::string_view model_key_tag,
    int serial_id,
    std::string_view column_name)
{
    return "model key '" + std::string(model_key_tag)
        + "', atom serial " + std::to_string(serial_id)
        + ", column '" + std::string(column_name) + "'";
}

double MedianOfValues(std::vector<double> & values)
{
    std::sort(values.begin(), values.end());
    const auto middle{ values.size() / 2 };
    return std::midpoint(values[(values.size() - 1) / 2], values[middle]);
}

class MadRobustScaler
{
public:
    MadRobustScaler(
        std::span<const AtomEmbeddingFeatureRow> rows,
        std::string_view model_key_tag)
        : rows_{ rows }, model_key_tag_{ model_key_tag }, scratch_(rows.size())
    {
    }

    // Returns whether the original column varies.
    bool ScaleColumn(
        std::string_view name,
        std::size_t column,
        AtomEmbeddingFeatureMatrix & matrix,
        const auto & input_at)
    {
        const auto output_at{ [&](std::size_t row) -> double &
        {
            return matrix.values[row * matrix.column_count + column];
        } };
        const auto column_location{ [&]
        {
            return "model key '" + std::string(model_key_tag_) + "', column '" + std::string(name) + "'";
        } };
        const auto error_at{ [&](std::optional<std::size_t> row, std::string_view reason)
        {
            return std::runtime_error(std::string("UMAP MAD scaling for ")
                + (row ? FormatFeatureLocation(model_key_tag_, rows_[*row].serial_id, name) : column_location())
                + ": " + std::string(reason) + ".");
        } };

        for (std::size_t row = 0; row < rows_.size(); ++row) scratch_[row] = input_at(row);
        features::MadColumn fitted;
        try { fitted = features::FitMadColumn(scratch_); }
        catch (const features::MadScalingError & error) { throw error_at(error.row, error.what()); }
        if (!fitted.active)
        {
            for (std::size_t row = 0; row < rows_.size(); ++row) output_at(row) = 0.0;
            return false;
        }

        constexpr auto max_double{ std::numeric_limits<double>::max() };
        const double min_gap{ std::sqrt(std::numeric_limits<double>::min()) };
        // Above this magnitude, even the smaller spacing at a power-of-two
        // boundary is at least min_gap.
        const double min_magnitude{ 2 * min_gap / std::numeric_limits<double>::epsilon() };
        double smallest{}, largest{};
        bool check_small_gaps{};
        for (std::size_t row = 0; row < rows_.size(); ++row)
        {
            double value;
            try { value = features::TransformMadValue(input_at(row), fitted); }
            catch (const features::MadScalingError & error) { throw error_at(row, error.what()); }
            output_at(row) = value;
            smallest = std::min(smallest, value);
            largest = std::max(largest, value);
            check_small_gaps |= value != 0 && std::abs(value) < min_magnitude;
        }

        const auto distance_error{ [&](std::string_view reason)
        {
            return std::runtime_error(std::string("UMAP Euclidean distance safety for ")
                + column_location() + ": cannot certify squared distances (" + std::string(reason) + ").");
        } };
        // knncolle sums squared double differences in feature order.
        // Halve first to check the span without overflow, then round the
        // squared terms and running sum upward to bound both separate and fused operations.
        if (largest * 0.5 - smallest * 0.5 > std::sqrt(max_double) * 0.5)
            throw distance_error("bounding-box span is too large");
        constexpr auto infinity{ std::numeric_limits<double>::infinity() };
        const double span{ largest - smallest };
        const auto squared_span{ std::nextafter(span * span, infinity) };
        if (squared_span >= max_double - squared_distance_bound_)
            throw distance_error("bounding-box squared diagonal is too large");
        squared_distance_bound_ = std::nextafter(squared_distance_bound_ + squared_span, infinity);
        if (!std::isfinite(squared_distance_bound_))
            throw distance_error("bounding-box squared diagonal is too large");

        if (check_small_gaps)
        {
            // Only unusual magnitudes need a sort to check the closest distinct
            // coordinates. A subnormal square can lose precision or round to zero.
            for (std::size_t row = 0; row < rows_.size(); ++row) scratch_[row] = output_at(row);
            std::sort(scratch_.begin(), scratch_.end());
            for (std::size_t row = 1; row < scratch_.size(); ++row)
            {
                const auto delta{ scratch_[row] - scratch_[row - 1] };
                if (delta > 0 && delta < min_gap)
                    throw distance_error("a nonzero coordinate gap squares below the normal double range");
            }
        }

        if (fitted.zero_mad_fallback)
        {
            matrix.zero_mad_fallback_features.push_back(name);
            Logger::Log(LogLevel::Warning, "UMAP feature '" + std::string(name)
                + "' has zero MAD and varies; using nonzero-deviation median scaling.");
        }
        return true;
    }

private:
    std::span<const AtomEmbeddingFeatureRow> rows_;
    std::string_view model_key_tag_;
    std::vector<long double> scratch_;
    double squared_distance_bound_{};
};

} // namespace

std::span<const AtomEmbeddingFeatureDefinition, kAtomEmbeddingFeatureCount> GetAtomEmbeddingFeatureDefinitions()
{
    return kFeatureDefinitions;
}

std::vector<std::string_view> GetAtomEmbeddingFeatureNames()
{
    std::vector<std::string_view> names;
    for (const auto & feature : kFeatureDefinitions)
        if (feature.include_in_umap) names.push_back(feature.name);
    return names;
}

std::optional<PreparedAtomEmbeddingInput> BuildAtomEmbeddingInput(
    const ModelObject & model, std::string_view model_key_tag,
    int requested_neighbors, std::string & error_message)
{
    const auto & joint = model.GetAnalysisView().GetJointResult();
    std::vector<AtomObject *> neighbors;
    neighbors.reserve(model.GetAtomList().size());
    std::map<int, const AtomObject *> atoms;
    for (const auto & atom : model.GetAtomList())
    {
        if (!atoms.emplace(atom->GetSerialID(), atom.get()).second)
            throw std::invalid_argument("Duplicate Model atom serial.");
        if (atom->GetElement() != Element::HYDROGEN)
            neighbors.push_back(atom.get());
    }

    std::map<int, FittingRole> roles;
    if (joint)
    {
        if (joint->parameterization_contract != JointBufferExpansionParameterizationContract ||
            !joint->selection_domain || !joint->selection_domain->IsValid(joint->atom_ids.size()) ||
            !joint->selection_domain->MatchesFittingContributors(joint->fitting_to_original_contributors))
            throw std::invalid_argument("Invalid Joint selection or contributor role contract.");
        for (std::size_t index = 0; index < joint->atom_ids.size(); ++index)
        {
            const auto & identity = joint->atom_ids[index];
            const auto serial = std::stoi(identity);
            if (std::to_string(serial) != identity || !atoms.contains(serial) ||
                !roles.emplace(serial, joint->selection_domain->RoleOf(index)).second)
                throw std::invalid_argument("Invalid or duplicate Joint contributor identity.");
        }
    }

    auto run = joint ? features::ExtractAcceptedJointSignal(*joint) : features::AcceptedJointSignal{};
    const bool qualified = joint && IsQualifiedJointAnalysisResult(*joint);
    if (qualified && !run.structurally_valid)
        throw std::invalid_argument("Inconsistent qualified Joint fitting component or evidence mapping.");
    if (joint && joint->contributor_reconstruction && run.run_id.empty())
        throw std::invalid_argument("Missing Joint reconstruction run identity.");
    for (const auto & [serial, atom] : atoms)
    {
        const auto view = AtomLocalPotentialView::For(*atom);
        const auto role = roles.find(serial);
        if (!view.IsAvailable() || view.GetJointStageEstimate().source.method != EstimateMethod::JointComponents)
        {
            if (qualified && role != roles.end() && IsFittingTarget(role->second))
                throw std::invalid_argument("Missing Joint stage record for a qualified fitting contributor.");
            continue;
        }
        const auto & source = view.GetJointStageEstimate().source;
        if (role == roles.end() || role->second != source.role || source.run_id.empty() ||
            (!run.run_id.empty() && run.run_id != source.run_id))
            throw std::invalid_argument("Joint stage identity, role or run disagrees with the Joint snapshot.");
        run.run_id = source.run_id;
        if (const auto & peeling = view.GetPostFitPeeling(); peeling &&
            (peeling->mode != PostFitPeelingContract || peeling->source.run_id != run.run_id ||
                peeling->source.role != source.role || peeling->source.method != source.method))
            throw std::invalid_argument("Original-grid peeling provenance disagrees with the Joint run.");
    }

    const auto signals = features::PrepareJointSignalStatistics(run);
    const auto tree = KDTreeAlgorithm<AtomObject>::BuildKDTree(neighbors);
    auto selected = model.GetSelectedAtoms();
    std::ranges::sort(selected, {}, &AtomObject::GetSerialID);
    std::vector<AtomEmbeddingFeatureRow> rows;
    rows.reserve(selected.size());
    constexpr auto missing = std::numeric_limits<double>::quiet_NaN();
    for (auto * atom : selected)
    {
        const int serial = atom->GetSerialID();
        if (joint && (!roles.contains(serial) || roles.at(serial) != FittingRole::OutputTarget))
            continue;
        AtomEmbeddingFeatureRow row{
            .serial_id = serial,
            .residue = ChemicalDataHelper::GetLabel(atom->GetResidue()),
            .spot = atom->GetAtomID(),
        };
        row.features.fill(missing);
        const auto set = [&](AtomEmbeddingFeature feature, std::optional<double> value, std::string_view reason)
        {
            const auto index = FeatureIndex(feature);
            row.features[index] = value.value_or(missing);
            if (!value) row.unavailable_reasons[index] = reason;
        };
        const auto view = AtomLocalPotentialView::For(*atom);
        if (view.IsAvailable())
        {
            const auto geometry = features::FindLocalGeometry(tree.get(), atom, neighbors.size());
            row.features[FeatureIndex(AtomEmbeddingFeature::NeighborDistanceSum)] = geometry.sum;
            row.features[FeatureIndex(AtomEmbeddingFeature::ClosestNeighborDistance)] = geometry.distance;
            const auto signal = view.AssessLocalFittingPeelingRatio(PeelingRegion::Signal);
            const auto tail = view.AssessLocalFittingPeelingRatio(PeelingRegion::Tail);
            set(AtomEmbeddingFeature::SignalPeelingRatio, signal.ratio, signal.reason);
            set(AtomEmbeddingFeature::TailPeelingRatio, tail.ratio, tail.reason);
        }
        else
        {
            for (const auto feature : {AtomEmbeddingFeature::NeighborDistanceSum, AtomEmbeddingFeature::ClosestNeighborDistance,
                    AtomEmbeddingFeature::SignalPeelingRatio, AtomEmbeddingFeature::TailPeelingRatio})
                set(feature, {}, "missing-local-analysis");
        }

        const auto normalized = features::NormalizeJointSignal(serial, run, signals);
        const auto set_ratio = [&](AtomEmbeddingFeature feature, const features::Ratio & ratio)
        {
            auto reason = features::RatioStatusName(ratio.status);
            if (ratio.status == features::RatioStatus::MissingPoint)
            {
                if (!joint) reason = "missing-joint-snapshot";
                else if (!qualified) reason = "unqualified-joint-run";
                else if (run.points.contains(serial))
                    reason = run.complete ? "missing-population-magnitude" : "incomplete-accepted-population";
            }
            set(feature, ratio.value, reason);
        };
        set_ratio(AtomEmbeddingFeature::RelativeAmplitude, normalized.amplitude);
        set_ratio(AtomEmbeddingFeature::RelativeWidth, normalized.width);
        set_ratio(AtomEmbeddingFeature::NormalizedCharge, normalized.charge);
        set_ratio(AtomEmbeddingFeature::RelativeMagnitude, normalized.magnitude);
        set_ratio(AtomEmbeddingFeature::IntegralChargeFraction, normalized.integral_fraction);
        rows.push_back(std::move(row));
    }

    auto prepared = BuildAndStandardizeInput(model, std::move(rows), model_key_tag, requested_neighbors, error_message);
    if (!prepared) return {};
    prepared->joint_run_id = std::move(run.run_id);
    prepared->fixed_halo = run.fixed_halos;
    prepared->accepted_population_complete = run.complete;
    prepared->joint_statistics = signals.statistics;
    if (joint)
    {
        prepared->map_normalization = joint->metadata.map_normalization;
        if (const auto & reconstruction = joint->contributor_reconstruction)
        {
            prepared->reconstruction_contract = reconstruction->contract;
            prepared->reconstruction_donor_policy = reconstruction->donor_policy;
            prepared->reconstruction_donors = reconstruction->qualified_donor_count;
            prepared->reconstructed_halos = reconstruction->replacements.size();
        }
    }
    return prepared;
}

std::optional<PreparedAtomEmbeddingInput> BuildAndStandardizeInput(
    const ModelObject & model_object,
    std::vector<AtomEmbeddingFeatureRow> source_rows,
    std::string_view model_key_tag,
    int requested_neighbors,
    std::string & error_message)
{
    std::vector<AtomEmbeddingFeatureRow> feature_rows;
    std::vector<std::optional<std::size_t>> configured_spot_indices;
    std::vector<Element> elements;
    feature_rows.reserve(source_rows.size());
    configured_spot_indices.reserve(source_rows.size());
    elements.reserve(source_rows.size());
    std::size_t excluded_rows{ 0 };
    std::array<AtomEmbeddingFeatureAvailability, kAtomEmbeddingFeatureCount> availability;

    for (auto & row : source_rows)
    {
        const auto configured_spot_index{
            FindConfiguredUmapSpotIndex(row.residue, row.spot)
        };
        bool valid{ true };
        for (std::size_t feature = 0; feature < kAtomEmbeddingFeatureCount; ++feature)
        {
            if (std::isfinite(row.features[feature])) continue;
            const auto & reason = row.unavailable_reasons[feature];
            ++availability[feature].unavailable;
            ++availability[feature].reasons[reason.empty() ? "nonfinite-or-unavailable" : reason];
            if (!kFeatureDefinitions[feature].include_in_umap) continue;
            valid = false;
            Logger::Log(LogLevel::Warning,
                FormatFeatureLocation(model_key_tag, row.serial_id, kFeatureDefinitions[feature].name)
                    + ": excluded; required feature unavailable" + (reason.empty() ? "." : " (" + reason + ")."));
        }
        if (!valid)
        {
            ++excluded_rows;
            continue;
        }

        elements.push_back(model_object.FindAtomPtr(row.serial_id)->GetElement());
        feature_rows.emplace_back(std::move(row));
        configured_spot_indices.push_back(configured_spot_index);
    }
    if (feature_rows.size() < 3)
    {
        error_message = "UMAP embedding requires at least 3 data rows; found "
            + std::to_string(feature_rows.size()) + ".";
        return std::nullopt;
    }
    if (feature_rows.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
    {
        error_message = "UMAP embedding input exceeds the supported number of rows.";
        return std::nullopt;
    }

    AtomEmbeddingFeatureMatrix features{
        std::vector<double>(feature_rows.size() * kSelectedFeatureCount), kSelectedFeatureCount, {} };
    std::vector<std::string_view> constant_features;
    try
    {
        MadRobustScaler scaler{ feature_rows, model_key_tag };
        std::size_t column{};
        for (std::size_t feature = 0; feature < kAtomEmbeddingFeatureCount; ++feature)
        {
            const auto & definition{ kFeatureDefinitions[feature] };
            if (!definition.include_in_umap) continue;
            if (!scaler.ScaleColumn(definition.name, column, features,
                [&](std::size_t row) { return feature_rows[row].features[feature]; }))
            {
                constant_features.push_back(definition.name);
            }
            ++column;
        }
    }
    catch (const std::runtime_error & error)
    {
        error_message = error.what();
        return std::nullopt;
    }
    if (constant_features.size() == kSelectedFeatureCount)
    {
        error_message = "All " + std::to_string(kSelectedFeatureCount)
            + " selected UMAP feature columns are constant; no embedding can be created.";
        return std::nullopt;
    }

    PreparedAtomEmbeddingInput prepared;
    prepared.feature_rows = std::move(feature_rows);
    prepared.configured_spot_indices = std::move(configured_spot_indices);
    prepared.elements = std::move(elements);
    prepared.features = std::move(features);
    prepared.constant_features = std::move(constant_features);
    prepared.effective_neighbors = std::min(
        requested_neighbors,
        static_cast<int>(prepared.feature_rows.size() - 1));
    prepared.availability = std::move(availability);
    prepared.excluded_rows = excluded_rows;
    return prepared;
}

void PopulateBinFeatureMedians(
    const std::vector<AtomEmbeddingFeatureRow> & rows,
    UmapBinning & binning)
{
    std::vector<double> values;
    for (auto & [index, bin] : binning.bins)
    {
        values.reserve(bin.points.size());
        for (std::size_t feature = 0; feature < bin.feature_medians.size(); ++feature)
        {
            values.clear();
            for (const auto point : bin.points)
            {
                const double value{ rows[point].features[feature] };
                if (std::isfinite(value)) values.push_back(value);
            }
            bin.feature_medians[feature] = values.empty() ? std::nullopt : std::optional{ MedianOfValues(values) };
        }
    }
}

} // namespace rhbm_gem::core::embedding

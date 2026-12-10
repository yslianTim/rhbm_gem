#include "core/classifier/ClassificationModelTrainer.hpp"
#include "core/classifier/ClassificationFeatures.hpp"
#include "core/classifier/ClassificationProvenance.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <boost/json.hpp>

#include <algorithm>
#include <cmath>
#include <exception>
#include <iterator>
#include <set>
#include <tuple>

namespace rhbm_gem::core::classifier {
namespace json = boost::json;

ClassificationTrainingReport ClassificationModelTrainer::AddDataset(std::string source_id,
    const ModelObject & model, std::span<const int> serials, std::string_view map_processing)
{
    if (source_id.empty() || m_sources.contains(source_id))
        throw std::invalid_argument("Training source IDs must be nonempty and unique: " + source_id);

    const auto prepared = PrepareClassificationFeatures(model, serials);
    ClassificationTrainingReport report{.requested_count = prepared.targets.size()};
    std::vector<Reference> references;
    std::set<std::string> selected_chains;
    json::array selected_serials;
    for (const auto & target : prepared.targets)
    {
        if (!serials.empty()) selected_serials.emplace_back(target.serial);
        const auto & atom = *model.FindAtomPtr(target.serial);
        selected_chains.insert(atom.GetChainID());
        const auto label = ClassificationLabel(atom.GetElement());
        if (!label)
            ++report.excluded["outside-cno"];
        else if (!target.geometry)
            ++report.excluded["geometry-unavailable"];
        else if (!target.own_signal)
            ++report.excluded["signal-" + target.signal_unavailable_reason];
        else
            references.push_back({{source_id, target.serial, *label},
                DecodeElementFeatures(*target.geometry, *target.own_signal)});
    }
    report.qualified_count = references.size();

    const auto reconstruction = ReadClassificationSource(model, prepared.joint_run_id);
    for (const auto & [existing_id, provenance] : m_sources)
    {
        if (!SameClassificationReconstruction(reconstruction, ReadClassificationSource(provenance))) continue;
        const auto duplicate = std::ranges::find_if(m_references, [&](const auto & row) {
            return row.identity.accession == existing_id &&
                std::ranges::binary_search(references, row.identity.serial, {}, [](const auto & ref) { return ref.identity.serial; });
        });
        if (duplicate != m_references.end())
            throw std::invalid_argument("Duplicate training atom " + std::to_string(duplicate->identity.serial) +
                " from the same reconstruction as source " + existing_id + ".");
    }

    json::object source{
        {"source_id", source_id}, {"model_key", model.GetKeyTag()}, {"pdb_id", model.GetPdbID()},
        {"emdb_id", model.GetEmdID()}, {"target_scope", serials.empty() ? "stored-non-hydrogen-output" : "explicit-output-serials"},
        {"requested_count", report.requested_count}, {"qualified_count", report.qualified_count},
        {"excluded", json::value_from(report.excluded)}, {"joint_run_id", prepared.joint_run_id},
        {"selected_chains", json::value_from(selected_chains)}, {"map_processing", map_processing},
        {"median_width_angstrom", json::value_from(prepared.median_width)},
        {"median_integrated_magnitude", json::value_from(prepared.median_magnitude)}};
    if (!serials.empty()) source["target_serials"] = std::move(selected_serials);
    if (const auto & joint = model.GetAnalysisView().GetJointResult())
    {
        source["model_sha256"] = json::value_from(joint->metadata.model_sha256);
        source["map_sha256"] = json::value_from(joint->metadata.map_sha256);
        source["simulation"] = joint->metadata.simulation;
    }
    if (const auto resolution = model.GetResolution(); std::isfinite(resolution) && resolution > 0.)
        source["resolution_angstrom"] = resolution;
    else report.warnings.emplace_back("The snapshot has no recorded resolution.");
    if (map_processing != "unsharpened")
        report.warnings.push_back("Declared map processing is " + std::string(map_processing) + ".");

    m_sources.emplace(std::move(source_id), std::move(source));
    m_references.insert(m_references.end(), std::make_move_iterator(references.begin()),
        std::make_move_iterator(references.end()));
    return report;
}

ClassificationTrainingReport ClassificationModelTrainer::AddCalibrationDataset(std::string source_id,
    const ModelObject & model, std::span<const int> serials, std::string_view map_processing, std::string family)
{
    if (source_id.empty() || m_calibration.contains(source_id))
        throw std::invalid_argument("Calibration source IDs must be nonempty and unique: " + source_id);
    auto prepared = PrepareClassificationFeatures(model, serials);
    const auto identity = ReadClassificationSource(model, prepared.joint_run_id);
    if (identity.joint_run_id.empty() && (identity.model_sha256.empty() || identity.map_sha256.empty()))
        throw std::invalid_argument("Calibration snapshot requires a reconstruction identity.");
    for (const auto & [id, source] : m_calibration)
        if (SameClassificationReconstruction(identity, ReadClassificationSource(source.provenance)))
            throw std::invalid_argument("Calibration snapshot duplicates reconstruction " + id + ".");
    ClassificationTrainingReport report{.requested_count = prepared.targets.size()};
    std::vector<CalibrationObservation> observations;
    std::set<std::string> chains;
    for (auto & target : prepared.targets)
    {
        const auto & atom = *model.FindAtomPtr(target.serial);
        chains.insert(atom.GetChainID());
        const auto label = ClassificationLabel(atom.GetElement());
        if (!label) ++report.excluded["outside-cno"];
        else if (!target.geometry) ++report.excluded["geometry-unavailable"];
        else if (!target.own_signal) ++report.excluded["signal-unavailable"];
        else observations.push_back({*label, std::move(target)});
    }
    report.qualified_count = observations.size();
    json::object provenance{{"source_id", source_id}, {"model_key", model.GetKeyTag()},
        {"pdb_id", identity.pdb_id}, {"emdb_id", model.GetEmdID()}, {"joint_run_id", identity.joint_run_id},
        {"model_sha256", identity.model_sha256}, {"map_sha256", identity.map_sha256}, {"map_processing", map_processing},
        {"selected_chains", json::value_from(chains)}, {"target_serials", json::value_from(serials)},
        {"requested_count", report.requested_count}, {"qualified_count", report.qualified_count}};
    if (!family.empty())
    {
        provenance["family"] = family;
        provenance["excluded"] = json::value_from(report.excluded);
        provenance["median_width_angstrom"] = json::value_from(prepared.median_width);
        provenance["median_integrated_magnitude"] = json::value_from(prepared.median_magnitude);
    }
    m_calibration.emplace(std::move(source_id), CalibrationSource{std::move(provenance), std::move(observations), std::move(family)});
    return report;
}

FittedClassificationModel ClassificationModelTrainer::Fit(std::string model_version, double alpha, int jobs,
    json::object & distributions)
{
    if (model_version.empty() || jobs < 1)
        throw std::invalid_argument("Training requires a model version and a positive worker count.");
    static_cast<void>(EmpiricalQuantileRank(alpha, 1));
    if (m_calibration.empty()) throw std::invalid_argument("Training requires an Integrated calibration source.");
    const bool family_balanced = m_calibration.size() > 1 || !m_calibration.begin()->second.family.empty();
    if (family_balanced && alpha != kFamilyBalancedAlpha)
        throw std::invalid_argument("Family-balanced calibration requires alpha 0.05.");
    std::vector<std::string> families;
    for (const auto & [id, source] : m_calibration)
    {
        const auto calibration_identity = ReadClassificationSource(source.provenance);
        for (const auto & [reference_id, reference] : m_sources)
            if (SameClassificationReconstruction(calibration_identity, ReadClassificationSource(reference)))
                throw std::invalid_argument("Integrated calibration source " + id +
                    " overlaps reference reconstruction " + reference_id + ".");
        families.push_back(source.family);
    }
    const auto denominators = family_balanced ? FamilyWeightDenominators(families) : std::vector<std::size_t>{};
    std::ranges::sort(m_references, [](const auto & left, const auto & right) {
        return std::tie(left.identity.accession, left.identity.serial) <
            std::tie(right.identity.accession, right.identity.serial);
    });
    FittedClassificationModel model;
    model.m_version = std::move(model_version);
    model.m_identities.reserve(m_references.size());
    for (const auto & reference : m_references) model.m_identities.push_back(reference.identity);
    model.m_class_counts = FittedClassificationModel::ValidateIdentities(model.m_identities, false);
    model.m_integrated_alpha = alpha;
    model.m_family_balanced = family_balanced;

    auto & integrated = model.m_integrated;
    integrated.dimensions = FeatureVector{}.size();
    integrated.references.resize(m_references.size());
    for (std::size_t i = 0; i < integrated.priors.size(); ++i)
        integrated.priors[i] = static_cast<double>(model.m_class_counts[i]) / static_cast<double>(m_references.size());

    std::array<std::exception_ptr, FeatureVector{}.size()> errors;
#ifdef USE_OPENMP
    #pragma omp parallel for num_threads(std::min(jobs, static_cast<int>(errors.size()))) schedule(static)
#endif
    for (std::size_t i = 0; i < integrated.dimensions; ++i)
    {
        try
        {
            std::vector<double> column, scratch;
            column.reserve(m_references.size());
            for (const auto & reference : m_references)
                column.push_back(reference.decoded_features[i]);
            scratch = column;
            integrated.mad[i] = features::FitFrozenMadColumn(scratch);
            integrated.metric_scales[i] = 1.;
            for (std::size_t row = 0; row < column.size(); ++row)
                integrated.references[row][i] = features::TransformFrozenMadValue(column[row], integrated.mad[i]);
        }
        catch (...) { errors[i] = std::current_exception(); }
    }
    for (const auto & error : errors)
        if (error) std::rethrow_exception(error);

    model.ValidateGeometryActivity();

    std::vector<std::size_t> labels;
    labels.reserve(model.m_identities.size());
    for (const auto & id : model.m_identities) labels.push_back(id.label);
    json::array provenance;
    std::vector<CalibrationClassScores> scores_by_source;
    distributions.clear();
    for (const auto & [id, source] : m_calibration)
    {
        const auto & observations = source.observations;
        std::vector<double> scores(observations.size());
        std::vector<std::exception_ptr> calibration_errors(observations.size());
#ifdef USE_OPENMP
        #pragma omp parallel for num_threads(jobs) schedule(static)
#endif
        for (std::size_t i = 0; i < observations.size(); ++i)
        {
            try
            {
                const auto & row = observations[i];
                const auto coordinates = integrated.Transform(*row.features.geometry, *row.features.own_signal);
                scores[i] = ScoreIntegratedRejection(coordinates, integrated.references, labels)[row.label];
            }
            catch (...) { calibration_errors[i] = std::current_exception(); }
        }
        auto & samples = scores_by_source.emplace_back();
        for (std::size_t i = 0; i < observations.size(); ++i)
        {
            if (calibration_errors[i]) std::rethrow_exception(calibration_errors[i]);
            samples[observations[i].label].push_back(scores[i]);
        }
        auto entry = source.provenance;
        if (family_balanced)
        {
            ClassSupport support{};
            json::object source_scores;
            for (std::size_t label = 0; label < samples.size(); ++label)
            {
                support[label] = samples[label].size();
                if (!support[label])
                    throw std::invalid_argument("Calibration source " + id + " lacks support for " +
                        std::string(kClassificationClasses[label]) + ".");
                std::ranges::sort(samples[label]);
                source_scores[kClassificationClasses[label]] = json::value_from(samples[label]);
            }
            entry["class_support"] = json::value_from(support);
            entry["weight_denominator"] = denominators[provenance.size()];
            distributions[id] = std::move(source_scores);
        }
        provenance.emplace_back(std::move(entry));
    }
    model.m_integrated_calibration = family_balanced ? FitFamilyBalancedRejectionCalibration(scores_by_source, denominators) :
        FitRejectionCalibration(std::move(scores_by_source.front()), alpha);
    model.m_calibration_provenance["integrated"] = std::move(provenance);

    json::array sources;
    for (const auto & [id, source] : m_sources) sources.emplace_back(source);
    model.m_provenance = {{"training_sources", std::move(sources)}, {"class_counts", json::value_from(model.m_class_counts)}};
    return model;
}

} // namespace rhbm_gem::core::classifier

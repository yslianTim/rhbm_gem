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
    const ModelObject & model, std::span<const int> serials, std::string_view map_processing, std::string_view family)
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
    if (reconstruction.joint_run_id.empty() || reconstruction.model_sha256.empty() || reconstruction.map_sha256.empty())
        throw std::invalid_argument("Training snapshot requires a Joint run and Model/Map fingerprints.");
    for (const auto & [existing_id, provenance] : m_sources)
    {
        const auto previous = ReadClassificationSource(provenance);
        if (reconstruction.joint_run_id == previous.joint_run_id || reconstruction.map_sha256 == previous.map_sha256)
            throw std::invalid_argument("Duplicate training reconstruction from source " + existing_id + ".");
    }

    json::object source{
        {"source_id", source_id}, {"family", family}, {"model_key", model.GetKeyTag()}, {"pdb_id", model.GetPdbID()},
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

FittedClassificationModel ClassificationModelTrainer::Fit(std::string model_version, int jobs,
    json::object & distributions)
{
    if (model_version.empty() || jobs < 1)
        throw std::invalid_argument("Training requires a model version and a positive worker count.");
    if (m_sources.size() < 2)
        throw std::invalid_argument("LORO calibration requires at least two training reconstructions.");
    std::vector<std::string> families;
    for (const auto & [id, source] : m_sources) families.emplace_back(source.at("family").as_string());
    const auto denominators = FamilyWeightDenominators(families);
    std::ranges::sort(m_references, [](const auto & left, const auto & right) {
        return std::tie(left.identity.accession, left.identity.serial) <
            std::tie(right.identity.accession, right.identity.serial);
    });
    FittedClassificationModel model;
    model.m_version = std::move(model_version);
    model.m_identities.reserve(m_references.size());
    for (const auto & reference : m_references) model.m_identities.push_back(reference.identity);
    model.m_class_counts = FittedClassificationModel::ValidateIdentities(model.m_identities);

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

    // Identities and sources share the same accession order. Partition the frozen
    // coordinates once so that an entire reconstruction can be skipped per query.
    std::vector<ReconstructionReferences> partitions(m_sources.size());
    json::array sources;
    std::size_t row = 0;
    for (const auto & [id, source] : m_sources)
    {
        const auto index = sources.size();
        auto & classes = partitions[index];
        while (row < model.m_identities.size() && model.m_identities[row].accession == id)
        {
            classes[model.m_identities[row].label].push_back(integrated.references[row]);
            ++row;
        }
        ClassSupport support{};
        for (std::size_t label = 0; label < classes.size(); ++label)
        {
            support[label] = classes[label].size();
            if (!support[label])
                throw std::invalid_argument("Training source " + id + " lacks support for " +
                    std::string(kClassificationClasses[label]) + ".");
        }
        auto entry = source;
        entry["class_support"] = json::value_from(support);
        entry["weight_denominator"] = denominators[index];
        sources.emplace_back(std::move(entry));
    }

    distributions.clear();
    std::vector<CalibrationClassScores> scores_by_source(partitions.size());
    for (std::size_t held_out = 0; held_out < partitions.size(); ++held_out)
    {
        json::object source_scores;
        for (std::size_t label = 0; label < kClassificationClasses.size(); ++label)
        {
            const auto & queries = partitions[held_out][label];
            auto & scores = scores_by_source[held_out][label];
            scores.resize(queries.size());
            std::vector<std::exception_ptr> scoring_errors(queries.size());
#ifdef USE_OPENMP
            #pragma omp parallel for num_threads(jobs) schedule(static)
#endif
            for (std::size_t i = 0; i < queries.size(); ++i)
            {
                try { scores[i] = ScoreTrainingNonconformity(queries[i], partitions, held_out, label); }
                catch (...) { scoring_errors[i] = std::current_exception(); }
            }
            for (const auto & error : scoring_errors)
                if (error) std::rethrow_exception(error);
            std::ranges::sort(scores);
            source_scores[kClassificationClasses[label]] = json::value_from(scores);
        }
        distributions[sources[held_out].as_object().at("source_id").as_string()] = std::move(source_scores);
    }
    model.m_integrated_calibration = FitFamilyBalancedRejectionCalibration(scores_by_source, denominators);
    model.m_provenance = {{"training_sources", std::move(sources)}, {"class_counts", json::value_from(model.m_class_counts)}};
    return model;
}

} // namespace rhbm_gem::core::classifier

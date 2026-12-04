#include "core/classifier/ClassificationModelTrainer.hpp"
#include "core/classifier/ClassificationFeatures.hpp"
#include "core/classifier/ClassificationProvenance.hpp"
#include "core/features/JointSignalFeatures.hpp"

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
    {
        source["resolution_angstrom"] = resolution;
        if (resolution >= 2.)
            report.warnings.emplace_back("The stored resolution is outside the bundled model's historical range below 2.0 angstrom.");
    }
    else report.warnings.emplace_back("The snapshot has no recorded resolution.");
    if (map_processing != "unsharpened")
        report.warnings.push_back("Declared map processing is " + std::string(map_processing) + ".");

    m_sources.emplace(std::move(source_id), std::move(source));
    m_references.insert(m_references.end(), std::make_move_iterator(references.begin()),
        std::make_move_iterator(references.end()));
    return report;
}

ClassificationTrainingReport ClassificationModelTrainer::AddCalibrationDataset(RejectionView view, std::string source_id,
    const ModelObject & model, std::span<const int> serials, std::string_view map_processing)
{
    const auto index = static_cast<std::size_t>(view);
    auto & sources = m_calibration_sources.at(index);
    if (source_id.empty() || sources.contains(source_id))
        throw std::invalid_argument("Calibration source IDs must be nonempty and unique per view.");
    auto prepared = PrepareClassificationFeatures(model, serials);
    const auto identity = ReadClassificationSource(model, prepared.joint_run_id);
    if (identity.joint_run_id.empty() && (identity.model_sha256.empty() || identity.map_sha256.empty()))
        throw std::invalid_argument("Calibration snapshot requires a reconstruction identity.");
    for (const auto & [name, source] : sources)
        if (SameClassificationReconstruction(identity, ReadClassificationSource(source)))
            throw std::invalid_argument("Calibration view already contains reconstruction " + name + ".");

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
        else if (view == RejectionView::Integrated && !target.own_signal) ++report.excluded["signal-unavailable"];
        else observations.push_back({*label, std::move(target)});
    }
    report.qualified_count = observations.size();
    sources.emplace(source_id, json::object{{"source_id", source_id}, {"model_key", model.GetKeyTag()},
        {"pdb_id", identity.pdb_id}, {"emdb_id", model.GetEmdID()}, {"joint_run_id", identity.joint_run_id},
        {"model_sha256", identity.model_sha256}, {"map_sha256", identity.map_sha256}, {"map_processing", map_processing},
        {"selected_chains", json::value_from(chains)}, {"target_serials", json::value_from(serials)},
        {"requested_count", report.requested_count}, {"qualified_count", report.qualified_count}});
    auto & calibration = m_calibration[index];
    calibration.insert(calibration.end(), std::make_move_iterator(observations.begin()), std::make_move_iterator(observations.end()));
    return report;
}

FittedClassificationModel ClassificationModelTrainer::Fit(std::string model_version, int jobs)
{
    if (model_version.empty() || jobs < 1)
        throw std::invalid_argument("Training requires a model version and a positive worker count.");
    for (const auto & view : m_calibration_sources)
    {
        if (view.empty()) throw std::invalid_argument("Training requires separate Integrated and Geometry calibration data.");
        for (const auto & [calibration_id, calibration] : view)
            for (const auto & [reference_id, reference] : m_sources)
                if (SameClassificationReconstruction(ReadClassificationSource(calibration), ReadClassificationSource(reference)))
                    throw std::invalid_argument("Calibration source " + calibration_id +
                        " overlaps reference reconstruction " + reference_id + ".");
    }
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
    std::vector<double> magnitudes;
    magnitudes.reserve(m_references.size());
    for (const auto & reference : m_references) magnitudes.push_back(reference.decoded_features[2]);
    integrated.asinh_anchors[2] = features::NonnegativeSignalMedian(std::move(magnitudes));

    std::array<std::exception_ptr, FeatureVector{}.size()> errors;
#ifdef USE_OPENMP
    #pragma omp parallel for num_threads(std::min(jobs, static_cast<int>(errors.size()))) schedule(static)
#endif
    for (std::size_t i = 0; i < integrated.dimensions; ++i)
    {
        try
        {
            const auto anchor = integrated.asinh_anchors[i];
            std::vector<double> column, scratch;
            column.reserve(m_references.size());
            for (const auto & reference : m_references)
                column.push_back(TransformNonlinearValue(reference.decoded_features[i], anchor));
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
    for (const auto view : {RejectionView::Integrated, RejectionView::Geometry})
    {
        const auto index = static_cast<std::size_t>(view);
        const auto & observations = m_calibration[index];
        const bool joint = view == RejectionView::Integrated;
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
                const auto & target = row.features;
                const auto signal = joint ? std::span<const double>(*target.own_signal) : std::span<const double>{};
                const auto coordinates = integrated.Transform(*target.geometry, signal);
                const auto result = ScoreOpenSet(coordinates, integrated.references, labels, joint, !joint);
                scores[i] = (joint ? result.integrated : result.geometry)[row.label];
            }
            catch (...) { calibration_errors[i] = std::current_exception(); }
        }
        std::array<std::vector<double>, kClassificationClasses.size()> samples;
        for (std::size_t i = 0; i < observations.size(); ++i)
        {
            if (calibration_errors[i]) std::rethrow_exception(calibration_errors[i]);
            samples[observations[i].label].push_back(scores[i]);
        }
        (joint ? model.m_integrated_calibration : model.m_geometry_calibration) = FitRejectionCalibration(std::move(samples), view);
        json::array calibration_sources;
        for (const auto & [id, source] : m_calibration_sources[index]) calibration_sources.emplace_back(source);
        model.m_calibration_provenance[joint ? "integrated" : "geometry"] = std::move(calibration_sources);
    }

    json::array sources;
    for (const auto & [id, source] : m_sources) sources.emplace_back(source);
    model.m_provenance = {{"training_sources", std::move(sources)}, {"class_counts", json::value_from(model.m_class_counts)}};
    return model;
}

} // namespace rhbm_gem::core::classifier

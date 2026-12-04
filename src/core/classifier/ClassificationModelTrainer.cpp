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
            ++report.excluded["outside-cnos"];
        else if (!target.geometry)
            ++report.excluded["geometry-unavailable"];
        else if (!target.own_signal)
            ++report.excluded["signal-" + target.signal_unavailable_reason];
        else
            references.push_back({{source_id, target.serial, *label},
                DecodeClassificationFeatures(*target.geometry, *target.own_signal)});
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

FittedClassificationModel ClassificationModelTrainer::Fit(std::string model_version, int jobs)
{
    if (model_version.empty() || jobs < 1)
        throw std::invalid_argument("Training requires a model version and a positive worker count.");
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
            integrated.metric_scales[i] = i < 2 ? 1. : std::sqrt(kClassificationSignalWeight);
            for (std::size_t row = 0; row < column.size(); ++row)
                integrated.references[row][i] = features::TransformFrozenMadValue(column[row], integrated.mad[i]);
        }
        catch (...) { errors[i] = std::current_exception(); }
    }
    for (const auto & error : errors)
        if (error) std::rethrow_exception(error);

    auto & geometry = model.m_qualified_geometry;
    geometry.dimensions = 2;
    geometry.priors = integrated.priors;
    std::copy_n(integrated.mad.begin(), geometry.dimensions, geometry.mad.begin());
    std::copy_n(integrated.metric_scales.begin(), geometry.dimensions, geometry.metric_scales.begin());
    geometry.references.reserve(m_references.size());
    for (const auto & row : integrated.references) geometry.references.push_back({row[0], row[1]});
    model.m_full_geometry = geometry;
    model.ValidateGeometryActivity();

    json::array sources;
    for (const auto & [id, source] : m_sources) sources.emplace_back(source);
    model.m_provenance = {{"training_sources", std::move(sources)}, {"class_counts", json::value_from(model.m_class_counts)}};
    return model;
}

} // namespace rhbm_gem::core::classifier

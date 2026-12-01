#include "core/classifier/ClassificationEvaluation.hpp"
#include "GeometryStudy.hpp"
#include "DerivedSignalStudy.hpp"
#include "KnnNeighborhoodStudy.hpp"
#include "core/estimator/joint_component/JointComponentEstimator.hpp"
#include "data/io/detail/JointResultJson.hpp"
#include "data/io/detail/PersistenceSchema.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/io/ModelMapFileIO.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/hrl/GaussianEstimationTypes.hpp>

#include <boost/json.hpp>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <bit>
#include <charconv>
#include <chrono>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <map>
#include <numeric>
#include <sstream>
#include <set>
#include <type_traits>

#ifdef USE_OPENMP
#include <omp.h>
#endif

namespace {
using namespace rhbm_gem;
using namespace rhbm_gem::core::classifier;
namespace json = boost::json;
namespace fs = std::filesystem;
using TraceSamples = std::set<std::pair<std::string, std::string>>;

class Csv
{
public:
    explicit Csv(const fs::path & file)
    {
        m_stream.exceptions(std::ios::failbit | std::ios::badbit);
        m_stream.open(file);
        m_stream.imbue(std::locale::classic());
        m_stream << std::setprecision(std::numeric_limits<long double>::max_digits10);
    }

    template<class T>
    void Field(const std::optional<T> & value)
    {
        if (value) Field(*value);
        else Field("");
    }

    template<class T>
    void Field(const T & value)
    {
        if (!m_first) m_stream << ',';
        m_first = false;
        if constexpr (std::is_convertible_v<T, std::string_view>)
        {
            const std::string_view text = value;
            if (text.find_first_of(",\"\r\n") == std::string_view::npos) m_stream << text;
            else
            {
                m_stream << '"';
                for (const auto c : text)
                {
                    if (c == '"') m_stream << '"';
                    m_stream << c;
                }
                m_stream << '"';
            }
        }
        else if constexpr (std::is_floating_point_v<T>)
        {
            if (std::isfinite(value)) m_stream << value;
        }
        else m_stream << value;
    }

    template<class... T>
    void Fields(const T &... values) { (Field(values), ...); }
    void End() { m_stream << '\n'; m_first = true; }
    template<class... T>
    void Row(const T &... values) { Fields(values...); End(); }
    void Close() { m_stream.close(); }

private:
    std::ofstream m_stream;
    bool m_first = true;
};

std::string Decimal(long double value)
{
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text << std::setprecision(std::numeric_limits<long double>::max_digits10) << value;
    return text.str();
}

std::string_view Label(Element element)
{
    return ChemicalDataHelper::GetLabel(element <= Element::THORIUM ? element : Element::UNK);
}

std::string_view Boundary(rhbm_gem::core::joint_component::WidthBoundaryStatus status)
{
    using Status = rhbm_gem::core::joint_component::WidthBoundaryStatus;
    switch (status)
    {
    case Status::Interior: return "interior";
    case Status::LowerBound: return "lower";
    case Status::UpperBound: return "upper";
    case Status::Unavailable: return "unavailable";
    }
    return "unavailable";
}

auto SampleIdentity(const ClassificationSample & sample)
{
    return std::to_string(sample.source_index) + "/" + std::to_string(sample.local_features.serial_id);
}

void QualityHeader(Csv & csv)
{
    csv.Fields("role", "joint_qualification", "local_convergence", "point_parameter_validity",
        "reconstruction_snapshot", "width_boundary", "local_conditioning", "point_quality", "joint_reason");
}

void Quality(Csv & csv, const ClassificationQuality & q)
{
    using joint_result_io::StatusText;
    csv.Fields("output-target", StatusText(q.joint_qualification), StatusText(q.local_convergence),
        StatusText(q.parameter_validity), StatusText(q.reconstruction), Boundary(q.width_boundary),
        q.local_conditioning, q.point_quality, q.joint_reason);
}

void WriteInventory(const fs::path & output, const ClassificationDataset & dataset,
    std::span<const Element> classes)
{
    Csv inventory(output / "classification_dataset.csv"), exclusions(output / "classification_exclusions.csv");
    inventory.Fields("sample", "source_index", "source_identity", "model_key", "serial", "joint_run",
        "true_element", "known_nonhydrogen_label", "target_element", "complete_case", "eligible", "missing_mask");
    QualityHeader(inventory);
    for (const auto feature : kLocalFittingFeatureNames) inventory.Field(feature);
    inventory.End();
    exclusions.Row("sample", "source_index", "scope", "reason");
    std::vector<std::string> source_ids;
    for (const auto & source : dataset.sources) source_ids.push_back(source.Identity());
    for (std::size_t i = 0; i < dataset.samples.size(); ++i)
    {
        const auto & sample = dataset.samples[i];
        const auto & source = dataset.sources[sample.source_index];
        const auto id = SampleIdentity(sample);
        const bool target = ClassIndex(classes, sample.element).has_value();
        inventory.Fields(id, sample.source_index, source_ids[sample.source_index], source.model_key,
            sample.local_features.serial_id, sample.joint_run_id,
            Label(sample.element), sample.HasLabel(), target, sample.HasCompleteFeatures(),
            target && EligibleFeatures(dataset, i), sample.missing.to_string());
        Quality(inventory, sample.quality);
        for (const auto feature : sample.local_features.features) inventory.Field(feature);
        inventory.End();
        if (sample.HasLabel() && !target) exclusions.Row(id, sample.source_index, "class-set", "outside-class-set");
        for (const auto & reason : source.exclusions) exclusions.Row(id, sample.source_index, "source", reason);
        for (const auto & reason : sample.exclusions) exclusions.Row(id, sample.source_index, "sample", reason);
    }
    inventory.Close();
    exclusions.Close();
}

std::map<std::string, std::size_t> WritePredictions(const fs::path & output, const ClassificationDataset & dataset,
    const ClassificationEvaluation & evaluation)
{
    Csv csv(output / "classification_predictions.csv");
    csv.Fields("group", "outer_fold", "method", "prior", "k", "alpha", "lambda", "sample", "source_index",
        "serial", "joint_run", "true_element", "predicted_element", "status", "tie", "maximum_probability");
    QualityHeader(csv);
    for (const auto element : evaluation.classes) csv.Field("p_" + std::string(Label(element)));
    for (const auto element : evaluation.classes) csv.Field("log_p_" + std::string(Label(element)));
    csv.End();
    std::map<std::string, std::size_t> failures;
    for (const auto & result : evaluation.results)
    {
        const auto & indices = evaluation.folds[result.group].outer.test;
        for (std::size_t j = 0; j < indices.size(); ++j)
        {
            const auto index = indices[j];
            const auto & sample = dataset.samples[index];
            const auto & prediction = result.predictions[j];
            const auto method = ClassifierName(result.method);
            const auto prior = PriorName(result.method, result.prior);
            const bool target = ClassIndex(evaluation.classes, sample.element).has_value();
            const bool feature_eligible = EligibleFeatures(dataset, index);
            const auto status = !target ? std::string_view{"outside-class-set"} :
                !feature_eligible ? std::string_view{"feature-or-source-ineligible"} :
                prediction.predicted_class ? std::string_view{"predicted"} : std::string_view{prediction.failure};
            const bool success = target && feature_eligible && prediction.predicted_class.has_value();
            if (!success && target && feature_eligible)
                ++failures[std::string(method) + "/" + std::string(prior) + "/" + std::string(status)];
            csv.Fields(evaluation.groups[result.group].id, result.group, method, prior,
                result.k ? std::optional{result.k} : std::nullopt, result.alpha, result.lambda,
                SampleIdentity(sample), sample.source_index, sample.local_features.serial_id, sample.joint_run_id,
                Label(sample.element), success ? Label(evaluation.classes[*prediction.predicted_class]) : "",
                status, success && prediction.tie, success ? std::optional{*std::ranges::max_element(prediction.probabilities)} : std::nullopt);
            Quality(csv, sample.quality);
            for (std::size_t e = 0; e < evaluation.classes.size(); ++e)
                csv.Field(success ? std::optional{prediction.probabilities[e]} : std::nullopt);
            for (std::size_t e = 0; e < evaluation.classes.size(); ++e)
                csv.Field(success && !prediction.log_probabilities.empty() ? std::optional{prediction.log_probabilities[e]} : std::nullopt);
            csv.End();
        }
    }
    csv.Close();
    return failures;
}

void MetricHeader(Csv & csv)
{
    csv.Fields("inventory", "target", "complete", "eligible", "predicted", "failed",
        "accuracy", "balanced_accuracy", "macro_f1", "log_loss", "log_loss_status", "brier",
        "zero_true_probability", "all_output_coverage", "target_element_coverage", "complete_case_coverage",
        "successful_prediction_coverage", "end_to_end_accuracy", "end_to_end_balanced_accuracy");
}

void MetricRow(Csv & csv, const ClassificationMetrics & m)
{
    csv.Row(m.inventory, m.target, m.complete, m.eligible, m.predicted, m.failed, m.accuracy, m.balanced_accuracy,
        m.macro_f1, m.log_loss, m.infinite_log_loss ? "infinite" : m.log_loss ? "finite" : "unavailable",
        m.brier, m.zero_true_probability, m.all_output_coverage, m.target_element_coverage,
        m.complete_case_coverage, m.successful_prediction_coverage, m.end_to_end_accuracy, m.end_to_end_balanced_accuracy);
}

void WriteMetrics(const fs::path & output, const ClassificationDataset & dataset, const ClassificationEvaluation & evaluation)
{
    Csv pooled(output / "classification_metrics.csv"), group(output / "classification_group_metrics.csv"),
        elements(output / "classification_element_metrics.csv"), confusion(output / "classification_confusion_matrices.csv"),
        summary(output / "classification_group_summary.csv"), tuning(output / "classification_hyperparameter_results.csv");
    pooled.Fields("method", "prior"); MetricHeader(pooled); pooled.End();
    group.Fields("group", "method", "prior", "k", "alpha", "lambda", "tuning", "fold_failure"); MetricHeader(group); group.End();
    elements.Row("group", "method", "prior", "element", "training", "support", "complete", "eligible",
        "predicted", "assigned", "recall", "precision", "f1", "coverage", "end_to_end_recall");
    confusion.Row("group", "method", "prior", "true_element", "predicted_element", "count");
    summary.Row("method", "prior", "metric", "finite_groups", "unavailable_or_infinite_groups", "mean", "median", "population_sd");
    tuning.Row("outer", "inner", "method", "prior", "k", "alpha", "lambda", "balanced_accuracy", "failure");
    using Variant = std::pair<Classifier, std::optional<PriorPolicy>>;
    std::map<Variant, std::vector<const FoldEvaluation *>> variants;
    const auto element_rows = [&](std::string_view group_name, std::string_view name, std::string_view prior,
        const ClassificationMetrics & metrics, std::span<const std::size_t> train)
    {
        for (std::size_t i = 0; i < metrics.elements.size(); ++i)
        {
            const auto element = Label(evaluation.classes[i]);
            const auto & e = metrics.elements[i];
            elements.Row(group_name, name, prior, element, train.empty() ? std::nullopt : std::optional{train[i]},
                e.support, e.complete, e.eligible, e.predicted, e.assigned, e.recall, e.precision,
                e.f1, e.coverage, e.end_to_end_recall);
            for (std::size_t j = 0; j < metrics.elements.size(); ++j)
                confusion.Row(group_name, name, prior, element, Label(evaluation.classes[j]), metrics.confusion[i][j]);
        }
    };
    for (const auto & result : evaluation.results)
    {
        const auto name = ClassifierName(result.method);
        const auto prior = PriorName(result.method, result.prior);
        const auto & group_name = evaluation.groups[result.group].id;
        group.Fields(group_name, name, prior, result.k ? std::optional{result.k} : std::nullopt,
            result.alpha, result.lambda, result.tuning_status, result.failure);
        MetricRow(group, result.metrics);
        element_rows(group_name, name, prior, result.metrics, result.training_counts);
        variants[{result.method, result.prior}].push_back(&result);
    }
    for (const auto & [variant, results] : variants)
    {
        const auto name = ClassifierName(variant.first);
        const auto prior = PriorName(variant.first, variant.second);
        std::vector<MetricObservation> rows;
        for (const auto * result : results)
        {
            const auto & indices = evaluation.folds[result->group].outer.test;
            const auto group_rows = EvaluationObservations(dataset, evaluation.classes, indices, result->predictions);
            rows.insert(rows.end(), group_rows.begin(), group_rows.end());
        }
        const auto metrics = ComputeClassificationMetrics(rows, evaluation.classes.size());
        pooled.Fields(name, prior); MetricRow(pooled, metrics);
        element_rows("", name, prior, metrics, {});
        const auto summarize = [&](std::string_view metric, const auto & getter)
        {
            std::vector<std::optional<double>> values;
            for (const auto * result : results) values.push_back(getter(result->metrics));
            const auto stats = SummarizeGroups(values);
            summary.Row(name, prior, metric, stats.valid, stats.unavailable, stats.mean, stats.median, stats.standard_deviation);
        };
        summarize("accuracy", [](const auto & m) { return m.accuracy; });
        summarize("balanced_accuracy", [](const auto & m) { return m.balanced_accuracy; });
        summarize("macro_f1", [](const auto & m) { return m.macro_f1; });
        summarize("brier", [](const auto & m) { return m.brier; });
        summarize("log_loss", [](const auto & m) { return m.log_loss ? std::optional{static_cast<double>(*m.log_loss)} : std::nullopt; });
        summarize("all_output_coverage", [](const auto & m) { return m.all_output_coverage; });
        summarize("successful_prediction_coverage", [](const auto & m) { return m.successful_prediction_coverage; });
        summarize("end_to_end_balanced_accuracy", [](const auto & m) { return m.end_to_end_balanced_accuracy; });
    }
    for (const auto & candidate : evaluation.candidates)
        tuning.Row(evaluation.groups[candidate.outer].id, evaluation.groups[candidate.inner].id,
            ClassifierName(candidate.method), PriorName(candidate.method, candidate.prior),
            candidate.k ? std::optional{candidate.k} : std::nullopt,
            candidate.alpha, candidate.lambda, candidate.balanced_accuracy, candidate.failure);
    pooled.Close(); group.Close(); elements.Close(); confusion.Close(); summary.Close(); tuning.Close();
}

json::value Metadata(const ClassificationSource & source)
{
    if (!source.metadata) return nullptr;
    const auto & m = *source.metadata;
    json::object out{{"model_path", m.model_path}, {"map_path", m.map_path},
        {"model_sha256", json::value_from(m.model_sha256)}, {"map_sha256", json::value_from(m.map_sha256)},
        {"simulation", m.simulation}, {"grid_size", json::value_from(m.grid_size)},
        {"grid_spacing", json::value_from(m.grid_spacing)}, {"origin", json::value_from(m.origin)},
        {"normalization", nullptr}, {"software", nullptr}, {"solver", nullptr}};
    if (m.map_normalization)
    {
        const auto & n = *m.map_normalization;
        out["normalization"] = json::object{{"requested", n.requested}, {"applied", n.applied}, {"divisor", n.divisor}};
    }
    if (m.software)
    {
        const auto & s = *m.software;
        out["software"] = json::object{{"version", s.version}, {"source_sha256", s.source_sha256},
            {"configuration_sha256", s.configuration_sha256}, {"build_sha256", s.build_sha256}};
    }
    if (m.solver)
    {
        const auto & s = *m.solver;
        out["solver"] = json::object{{"search_method", s.search_method}, {"contract", json::value_from(s.contract_version)},
            {"sparse_backend", json::value_from(s.sparse_backend)}, {"bcd_core_atoms", json::value_from(s.bcd_core_atoms)},
            {"bcd_policy_version", json::value_from(s.bcd_policy_version)}, {"bcd_order", json::value_from(s.bcd_order)},
            {"bcd_local_search", json::value_from(s.bcd_local_search)}, {"bcd_maximum_sweeps", json::value_from(s.bcd_maximum_sweeps)}};
    }
    return out;
}

void WriteJson(const fs::path & file, const json::value & value)
{
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(file);
    out << json::serialize(value) << '\n';
    out.close();
}

void CompareSupport(const fs::path & original, const fs::path & permuted,
    const std::string & key, const fs::path & output)
{
    const DataRepository before(original, DataRepository::Access::ReadOnly);
    const DataRepository after(permuted, DataRepository::Access::ReadOnly);
    const auto left = before.LoadModel(key);
    const auto right = after.LoadModel(key);
    const auto & metadata = left->GetAnalysisView().GetJointResult()->metadata;
    const auto & changed = right->GetAnalysisView().GetJointResult()->metadata;
    if (metadata.map_sha256 != changed.map_sha256 || !metadata.map_normalization)
        throw std::invalid_argument("Support comparison requires the same map and saved normalization.");
    auto map = ReadMap(metadata.map_path);
    if (!map) throw std::runtime_error("Could not load the recorded map.");
    const auto normalization = metadata.map_normalization->requested ? map->MapValueArrayNormalization() : std::nullopt;
    if (normalization.has_value() != metadata.map_normalization->applied ||
        normalization.value_or(1) != metadata.map_normalization->divisor)
        throw std::runtime_error("Map normalization differs from the saved fitting run.");
    const auto a = core::BuildJointProblem(*map, *left);
    const auto b = core::BuildJointProblem(*map, *right);
    const auto same = [](double x, double y) {
        return std::bit_cast<std::uint64_t>(x) == std::bit_cast<std::uint64_t>(y);
    };
    const auto compare = [&](const core::JointProblemInput & first, const core::JointProblemInput & second) {
        const auto supports_equal = std::ranges::equal(first.support, second.support, [&](const auto & x, const auto & y) {
            return std::ranges::equal(x, y, [&](const auto & u, const auto & v) {
                return u.row == v.row && same(u.squared_distance, v.squared_distance);
            });
        });
        const auto incidences = std::accumulate(first.support.begin(), first.support.end(), std::size_t{},
            [](std::size_t total, const auto & entries) { return total + entries.size(); });
        return json::object{{"support_incidence_and_distances_equal", supports_equal}, {"incidences", incidences},
            {"observations_equal", std::ranges::equal(first.observations, second.observations, same)},
            {"rows", first.row_ids.size()}, {"row_identities_equal", first.row_ids == second.row_ids},
            {"contributors", first.atom_ids.size()}, {"contributor_identities_equal", first.atom_ids == second.atom_ids},
            {"selection_equal", first.selection_domain == second.selection_domain}};
    };
    WriteJson(output, json::object{{"original_domain", compare(a.OriginalInput(), b.OriginalInput())},
        {"fitting_domain", compare(a.Input(), b.Input())},
        {"row_mapping_equal", a.FittingToOriginalRows() == b.FittingToOriginalRows()},
        {"contributor_mapping_equal", a.FittingToOriginalContributors() == b.FittingToOriginalContributors()}});
}

json::array ScalerState(const FeatureScaler & scaler, std::span<const std::string_view> research_names = {})
{
    json::array state;
    if (!scaler.dimensions) return state;
    const auto names = research_names.empty() ? std::span<const std::string_view>{kLocalFittingFeatureNames} : research_names;
    for (std::size_t i = 0; i < names.size(); ++i)
    {
        const auto & c = scaler.columns[i];
        state.push_back(json::object{{"feature", names[i]}, {"active", c.active},
            {"positive_deviation_fallback", c.zero_mad_fallback}, {"exponent", c.exponent},
            {"lower", Decimal(c.lower)}, {"upper", Decimal(c.upper)},
            {"half_gap", Decimal(c.half_gap)}, {"normalized_denominator", Decimal(c.denominator)}});
    }
    return state;
}

void WriteMetadata(const fs::path & output, const ClassificationDataset & dataset,
    const ClassificationEvaluation & evaluation, const std::map<std::string, std::size_t> & failures,
    std::string_view revision, int jobs, int effective_jobs)
{
    json::array sources, classes, features, groups, folds;
    for (const auto & source : dataset.sources)
        sources.push_back(json::object{{"database", source.database.generic_string()}, {"source_identity", source.Identity()},
            {"model_key", source.model_key}, {"validation_group", source.validation_group}, {"map_family", source.map_family},
            {"joint_parameterization", source.joint_parameterization}, {"reconstruction", json::value_from(source.reconstruction_contract)},
            {"exclusions", json::value_from(source.exclusions)}, {"joint_metadata", Metadata(source)}});
    for (const auto element : evaluation.classes) classes.emplace_back(Label(element));
    for (const auto feature : kLocalFittingFeatureNames) features.emplace_back(feature);
    for (const auto & group : evaluation.groups)
        groups.push_back(json::object{{"id", group.id}, {"sources", json::value_from(group.sources)}, {"inventory", group.samples.size()}});
    const auto fold_json = [&](const GroupedFold & fold, std::optional<std::size_t> outer)
    {
        json::array training;
        for (std::size_t g = 0; g < evaluation.groups.size(); ++g)
            if (g != fold.held_out_group && g != outer) training.emplace_back(evaluation.groups[g].id);
        return json::object{{"held_out", evaluation.groups[fold.held_out_group].id}, {"training_groups", std::move(training)},
            {"training_inventory", fold.training.size()}, {"test_inventory", fold.test.size()}};
    };
    for (const auto & fold : evaluation.folds)
    {
        json::array inner, selections;
        for (const auto & part : fold.inner) inner.push_back(fold_json(part, fold.outer.held_out_group));
        for (const auto & model : evaluation.results)
        {
            if (model.group != fold.outer.held_out_group) continue;
            json::array conditioning;
            for (const auto & factor : model.covariance)
                conditioning.push_back(json::object{{"log_determinant", factor.log_determinant},
                    {"reciprocal_condition", factor.reciprocal_condition}});
            selections.push_back(json::object{{"method", ClassifierName(model.method)}, {"prior", PriorName(model.method, model.prior)},
                {"k", model.k ? json::value(model.k) : json::value(nullptr)}, {"alpha", json::value_from(model.alpha)}, {"lambda", json::value_from(model.lambda)},
                {"status", model.tuning_status}, {"failure", model.failure}, {"active_dimensions", model.scaler.dimensions},
                {"training_classes", json::value_from(model.training_counts)}, {"scaler", ScalerState(model.scaler)}, {"conditioning", std::move(conditioning)}});
        }
        folds.push_back(json::object{{"outer", fold_json(fold.outer, std::nullopt)}, {"inner", std::move(inner)}, {"selections", std::move(selections)}});
    }
    if (!evaluation.preprocessing.empty())
    {
        const auto representation = evaluation.preprocessing.front().scaler.representation;
        const auto indices = FeatureIndices(representation);
        const auto policy = evaluation.preprocessing.front().transformation.policy;
        json::array selected, state, magnitudes;
        for (const auto index : indices) selected.emplace_back(index);
        for (const auto & part : evaluation.preprocessing)
        {
            json::array constant, nonlinear;
            for (const auto index : indices)
            {
                constant.emplace_back(part.scaler.dimensions ?
                    json::value(!part.scaler.columns[index].active) : json::value(nullptr));
                const auto & column = part.transformation.columns[index];
                nonlinear.push_back(json::object{{"index", index}, {"function", NonlinearFunctionName(column.function)},
                    {"scale", json::value_from(column.scale)}, {"all_zero", column.all_zero},
                    {"training_constant", column.training_constant}});
            }
            state.push_back(json::object{{"outer", evaluation.groups[part.outer].id},
                {"inner", part.inner ? json::value(evaluation.groups[*part.inner].id) : json::value(nullptr)},
                {"training_rows", part.training_rows}, {"effective_dimensions", part.scaler.dimensions},
                {"constant_mask_in_selected_order", std::move(constant)}, {"scaler", ScalerState(part.scaler)},
                {"nonlinear_columns", std::move(nonlinear)},
                {"failure", part.failure}});
        }
        for (std::size_t idx = 0; idx < evaluation.diagnostics.size(); ++idx)
        {
            const auto & audit = evaluation.diagnostics[idx];
            const auto maximum = [](std::span<const FeatureVector> rows) -> std::optional<double> {
                if (rows.empty()) return std::nullopt;
                double result{};
                for (const auto & values : rows)
                    for (auto value : values) result = std::max(result, std::abs(value));
                return result;
            };
            std::vector<FeatureVector> test;
            for (const auto & query : audit.queries)
                if (query.features && ClassIndex(evaluation.classes, dataset.samples[query.sample_index].element))
                    test.push_back(*query.features);
            magnitudes.push_back(json::object{{"group", evaluation.groups[idx].id},
                {"training", json::value_from(maximum(audit.training.features))},
                {"test", json::value_from(maximum(test))}});
        }
        WriteJson(output / "classification_experiment_metadata.json", json::object{
            {"representation", RepresentationName(representation)}, {"selected_original_feature_indices", std::move(selected)},
            {"transformation", TransformationName(policy)}, {"preprocessing", std::move(state)},
            {"transformation_scale_policy", "training median of nonzero absolute values; all-zero columns excluded"},
            {"timings_seconds", json::object{{"transformation_fitting", evaluation.timings.transformation_fit_seconds},
                {"transformation_application", evaluation.timings.transformation_application_seconds}}},
            {"maximum_absolute_standardized_feature", std::move(magnitudes)},
            {"manifest_sha256", dataset.manifest_sha256}, {"sources", sources}, {"groups", groups},
            {"class_set", classes}, {"git_revision", revision}, {"threads", effective_jobs},
            {"prediction_failure_counts", json::value_from(failures)},
            {"selection_policy", "equal-weight complete inner-group balanced accuracy, predeclared candidate grids and tie order"},
            {"evaluation_status", "predeclared fixed policy; comparisons across policies are exploratory"}});
    }
    WriteJson(output / "classification_folds.json", json::object{{"groups", std::move(groups)}, {"folds", std::move(folds)}});
    const auto & timing = evaluation.timings;
    WriteJson(output / "classification_dataset.metadata.json", json::object{
        {"git_commit", revision}, {"manifest_sha256", dataset.manifest_sha256}, {"sqlite_schema", persistence_schema::SQLite},
        {"feature_contract", kClassificationFeatureContract}, {"feature_order", std::move(features)},
        {"peeling_contract", PostFitPeelingContract}, {"peeling_ratio_definition", PeelingRatioDefinition},
        {"contributor_reconstruction_contract", ContributorReconstructionContractVersion},
        {"contributor_donor_policy", ContributorReconstructionDonorPolicy},
        {"sources", std::move(sources)}, {"class_set", std::move(classes)},
        {"group_policy", "transitive declared group, map family, model SHA-256, map SHA-256; leave one group out"},
        {"missing_policy", "all ten finite F6 values; preserve Output inventory; no imputation"},
        {"scaling_policy", "training-only normalized MAD with positive-deviation fallback and inactive constant columns"},
        {"mad_normal_consistency_factor", kMadNormalConsistencyFactor},
        {"knn_candidates", json::value_from(kKnnCandidates)}, {"knn_fallback", kKnnFallback},
        {"alphas", json::value_from(kDiscriminantAlphas)}, {"lambdas", json::value_from(kDiscriminantLambdas)},
        {"discriminant_fallbacks", json::object{{"regularized-lda", json::array{0., .1}}, {"regularized-qda", json::array{1., .1}}, {"rda", json::array{.5, .1}}}},
        {"selection_policy", "equal-weight mean of inner group balanced accuracy on every eligible validation row; ties prefer larger k, lower alpha, then larger lambda"},
        {"prior_policies", json::array{"training-frequency", "training-neighborhood", "uniform", "empirical"}},
        {"threads_requested", jobs}, {"threads_effective", effective_jobs}, {"prediction_failure_counts", json::value_from(failures)},
        {"coverage_definitions", json::object{
            {"all_output_coverage", "successful / Output inventory"}, {"target_element_coverage", "target element / Output inventory"},
            {"complete_case_coverage", "complete F6 / target element"}, {"successful_prediction_coverage", "successful / classifier eligible"}}},
        {"limitations", json::array{"fixed modeled coordinates carry chemical priors", "group independence depends on manifest provenance",
            "closed-set predictions", "uncalibrated probabilities", "validation on the provided fitted sources"}},
        {"timings_seconds", json::object{{"sqlite_loading", dataset.loading_seconds}, {"reconstruction", dataset.reconstruction_seconds},
            {"scaling", timing.scaling_seconds}, {"transformation_fitting", timing.transformation_fit_seconds},
            {"transformation_application", timing.transformation_application_seconds}, {"knn_fit", timing.knn_fit_seconds}, {"knn_prediction", timing.knn_prediction_seconds},
            {"discriminant_statistics", timing.class_statistics_seconds}, {"discriminant_factorization", timing.discriminant_fit_seconds},
            {"discriminant_prediction", timing.discriminant_prediction_seconds}, {"nested_total", timing.total_seconds}}}
    });
}

struct Spectrum
{
    json::array eigenvalues;
    std::optional<std::size_t> rank;
};

Spectrum AnalyzeCovariance(const Eigen::MatrixXd & matrix)
{
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(matrix, Eigen::EigenvaluesOnly);
    if (solver.info() != Eigen::Success || !solver.eigenvalues().allFinite()) return {};
    const auto threshold = solver.eigenvalues().cwiseAbs().maxCoeff() *
        static_cast<double>(matrix.rows()) * std::numeric_limits<double>::epsilon();
    json::array values;
    for (const auto value : solver.eigenvalues()) values.emplace_back(value);
    return {std::move(values), static_cast<std::size_t>((solver.eigenvalues().array() > threshold).count())};
}

json::array MatrixRows(const Eigen::MatrixXd & matrix)
{
    json::array rows;
    for (Eigen::Index i = 0; i < matrix.rows(); ++i)
    {
        json::array values;
        for (Eigen::Index j = 0; j < matrix.cols(); ++j) values.emplace_back(matrix(i, j));
        rows.push_back(std::move(values));
    }
    return rows;
}

std::optional<long double> NegativeLogProbability(const ClassificationPrediction & prediction, std::size_t label)
{
    if (!prediction.predicted_class) return std::nullopt;
    if (!prediction.log_probabilities.empty()) return -prediction.log_probabilities[label];
    return -std::log(static_cast<long double>(prediction.probabilities[label]));
}

void WriteDiagnostics(const fs::path & output, const ClassificationDataset & dataset,
    const ClassificationEvaluation & evaluation, const TraceSamples & trace_samples)
{
    Csv tuning(output / "classification_knn_candidates.csv"), neighbors(output / "classification_neighbor_diagnostics.csv"),
        covariance(output / "classification_covariance_diagnostics.csv"),
        extreme(output / "classification_extreme_feature_diagnostics.csv"),
        scores(output / "classification_discriminant_trace.csv");
    tuning.Fields("outer", "inner", "k", "balanced_accuracy", "macro_f1", "failure");
    for (const auto label : evaluation.classes) tuning.Field("recall_" + std::string(Label(label)));
    tuning.End();
    for (const auto & c : evaluation.candidates)
    {
        if (c.method != Classifier::Knn) continue;
        tuning.Fields(evaluation.groups[c.outer].id, evaluation.groups[c.inner].id, c.k,
            c.balanced_accuracy, c.macro_f1, c.failure);
        for (std::size_t i = 0; i < evaluation.classes.size(); ++i)
            tuning.Field(i < c.recall.size() ? c.recall[i] : std::nullopt);
        tuning.End();
    }
    neighbors.Fields("group", "sample", "model_key", "joint_run", "truth", "nearest_sample", "nearest_group",
        "nearest_source", "nearest_element", "first_distance", "k", "k_distance", "same_distance",
        "different_distance", "local_label_agreement", "top_k_source_counts", "top_k_group_counts", "failure");
    for (const auto name : kLocalFittingFeatureNames) neighbors.Field(name);
    neighbors.End();
    covariance.Row("group", "method", "prior", "class", "count", "alpha", "lambda", "rcond", "log_determinant",
        "class_rank", "pooled_rank", "regularized_rank", "class_eigenvalues", "pooled_eigenvalues",
        "regularized_eigenvalues", "class_mean", "class_covariance", "pooled_covariance", "regularized_covariance",
        "mahalanobis_count", "mahalanobis_median_squared", "mahalanobis_q95_squared", "mahalanobis_maximum_squared");
    extreme.Row("group", "sample", "source_identity", "joint_run", "method", "prior", "feature", "raw", "function", "scale", "transformed", "standardized",
        "selected", "active", "training_median", "training_mad", "positive_deviation_fallback", "scaler_deviation", "training_fraction_at_or_below",
        "width_boundary", "local_conditioning", "point_quality", "reconstruction");
    scores.Row("group", "sample", "model_key", "joint_run", "method", "prior", "actual", "predicted", "class",
        "mahalanobis_squared", "log_determinant", "score", "log_posterior", "negative_log_probability",
        "triangular_whitened_coordinates");
    std::vector<std::string_view> sample_groups(dataset.samples.size());
    for (const auto & group : evaluation.groups)
        for (auto index : group.samples) sample_groups[index] = group.id;
    std::vector<std::array<std::vector<double>, kLocalFittingFeatureCount>> training_distributions(evaluation.diagnostics.size());
    for (std::size_t group = 0; group < evaluation.diagnostics.size(); ++group)
    {
        const auto & training = evaluation.diagnostics[group].training;
        for (std::size_t j = 0; j < training.scaler.dimensions; ++j)
        {
            auto & column = training_distributions[group][j];
            for (const auto & row : training.features) column.push_back(row[j]);
            std::ranges::sort(column);
        }
    }
    for (const auto & result : evaluation.results)
    {
        const auto & audit = evaluation.diagnostics[result.group];
        const auto & group = evaluation.groups[result.group].id;
        const auto & training = audit.training;
        const auto method = ClassifierName(result.method);
        const auto prior = PriorName(result.method, result.prior);
        if (result.method == Classifier::Knn)
        {
            for (std::size_t i = 0; i < audit.neighbors.size(); ++i)
            {
                const auto & query = audit.queries[i];
                const auto & found = audit.neighbors[i];
                const auto & sample = dataset.samples[query.sample_index];
                if (!ClassIndex(evaluation.classes, sample.element)) continue;
                const auto & source = dataset.sources[sample.source_index];
                neighbors.Fields(group, SampleIdentity(sample), source.model_key, sample.joint_run_id, Label(sample.element));
                if (found.rows.size() < result.k)
                {
                    neighbors.Fields("", "", "", "", "", result.k, "", "", "", "", "", "", found.failure);
                    for (std::size_t j = 0; j < kLocalFittingFeatureCount; ++j) neighbors.Field("");
                    neighbors.End();
                    continue;
                }
                const auto & first = found.rows.front();
                const auto & match = dataset.samples[first.sample_index];
                const auto train_index = std::ranges::lower_bound(training.sample_indices, first.sample_index) - training.sample_indices.begin();
                const auto & near = training.features.at(static_cast<std::size_t>(train_index));
                json::object counts, groups;
                std::size_t agreement{};
                for (const auto & n : std::span(found.rows).first(result.k))
                {
                    const auto & neighbor = dataset.samples[n.sample_index];
                    const auto accumulate = [](json::object & keys, std::string_view key) {
                        if (auto * value = keys.if_contains(key)) ++value->as_uint64();
                        else keys[key] = std::uint64_t{1};
                    };
                    accumulate(counts, dataset.sources[neighbor.source_index].model_key);
                    accumulate(groups, sample_groups[n.sample_index]);
                    agreement += neighbor.element == sample.element;
                }
                const auto distance = [](const auto & n) { return n ? std::optional{std::sqrt(n->squared_distance)} : std::nullopt; };
                neighbors.Fields(SampleIdentity(match), sample_groups[first.sample_index],
                    dataset.sources[match.source_index].model_key, Label(match.element), std::sqrt(first.squared_distance),
                    result.k, std::sqrt(found.rows[result.k - 1].squared_distance), distance(found.nearest_same),
                    distance(found.nearest_different), static_cast<double>(agreement) / static_cast<double>(result.k),
                    json::serialize(counts), json::serialize(groups), "");
                std::size_t dimension{};
                for (const auto & column : training.scaler.columns)
                {
                    if (!column.active) { neighbors.Field(""); continue; }
                    const double gap = (*query.features)[dimension] - near[dimension];
                    neighbors.Field(gap * gap);
                    ++dimension;
                }
                neighbors.End();
            }
        }
        if (!result.alpha || !result.failure.empty()) continue;
        const auto & model = audit.models.at({*result.alpha, *result.lambda});
        const auto & pooled = audit.statistics.pooled_covariance;
        const auto pooled_spectrum = AnalyzeCovariance(pooled);
        std::vector<std::pair<long double, std::size_t>> losses;
        std::vector<bool> traced(audit.queries.size());
        for (std::size_t i = 0; i < audit.queries.size(); ++i)
        {
            const auto & sample = dataset.samples[audit.queries[i].sample_index];
            if (sample.local_features.serial_id == 2770 && dataset.sources[sample.source_index].model_key == "9evx_unsharpened" &&
                sample.joint_run_id == "d9e88db8-1d27-44ca-97bd-c2e66cf6883d")
                traced[i] = true;
            if (!trace_samples.empty() && trace_samples.contains({SampleIdentity(sample), sample.joint_run_id}))
                traced[i] = true;
            if (const auto truth = ClassIndex(evaluation.classes, sample.element))
                if (const auto loss = NegativeLogProbability(result.predictions[i], *truth); loss && std::isfinite(*loss))
                    losses.emplace_back(*loss, i);
        }
        const auto end = losses.begin() + static_cast<std::ptrdiff_t>(std::min<std::size_t>(10, losses.size()));
        std::partial_sort(losses.begin(), end, losses.end(), std::greater{});
        for (auto it = losses.begin(); it != end; ++it) traced[it->second] = true;
        for (std::size_t i = 0; i < audit.queries.size(); ++i)
        {
            if (!traced[i] || !audit.queries[i].features) continue;
            const auto & query = audit.queries[i];
            const auto & sample = dataset.samples[query.sample_index];
            const auto & source = dataset.sources[sample.source_index];
            std::size_t dimension{};
            for (std::size_t j = 0; j < kLocalFittingFeatureCount; ++j)
            {
                const auto raw = sample.local_features.features[j];
                const auto & column = training.scaler.columns[j];
                const auto indices = FeatureIndices(training.scaler.representation);
                const bool selected = std::ranges::find(indices, j) != indices.end();
                const auto & nonlinear = training.transformation.columns[j];
                std::optional<double> transformed, standardized, fraction;
                if (selected)
                {
                    try { transformed = TransformNonlinearValue(raw, nonlinear); }
                    catch (const FeatureTransformationError &) { /* An inactive coordinate can have an invalid test value. */ }
                }
                if (column.active)
                {
                    standardized = (*query.features)[dimension];
                    const auto & distribution = training_distributions[result.group][dimension];
                    const auto below = std::ranges::upper_bound(distribution, *standardized) - distribution.begin();
                    fraction = static_cast<double>(below) / static_cast<double>(distribution.size());
                    ++dimension;
                }
                const auto deviation = std::scalbn(column.denominator / kMadNormalConsistencyFactor, column.exponent);
                extreme.Row(group, SampleIdentity(sample), source.Identity(), sample.joint_run_id, method, prior,
                    kLocalFittingFeatureNames[j], raw, selected ? NonlinearFunctionName(nonlinear.function) : "",
                    nonlinear.scale, transformed, standardized, selected, column.active,
                    selected ? std::optional{std::scalbn(std::midpoint(column.lower, column.upper), column.exponent)} : std::nullopt,
                    selected ? std::optional{column.zero_mad_fallback ? 0.L : deviation} : std::nullopt,
                    column.zero_mad_fallback, selected ? std::optional{deviation} : std::nullopt,
                    fraction, Boundary(sample.quality.width_boundary),
                    sample.quality.local_conditioning, sample.quality.point_quality,
                    joint_result_io::StatusText(sample.quality.reconstruction));
            }
        }
        for (std::size_t j = 0; j < evaluation.classes.size(); ++j)
        {
            const auto & stat = audit.statistics.classes[j];
            const auto & factor = model.CholeskyFactor(j);
            const auto & health = result.covariance[result.covariance.size() == 1 ? 0 : j];
            const Eigen::MatrixXd regularized = factor * factor.transpose();
            const auto regularized_spectrum = AnalyzeCovariance(regularized);
            const bool has_class_covariance = stat.count > 1;
            const Eigen::MatrixXd class_matrix = has_class_covariance ?
                Eigen::MatrixXd(stat.scatter / static_cast<double>(stat.count - 1)) : Eigen::MatrixXd{};
            const auto class_spectrum = has_class_covariance ? AnalyzeCovariance(class_matrix) : Spectrum{};
            const json::array mean = MatrixRows(stat.mean);
            std::vector<long double> distances;
            for (std::size_t i = 0; i < audit.queries.size(); ++i)
            {
                const auto & prediction = result.predictions[i];
                if (!prediction.predicted_class) continue;
                const auto & query = audit.queries[i];
                const auto & sample = dataset.samples[query.sample_index];
                const auto truth = ClassIndex(evaluation.classes, sample.element);
                if (!truth) continue;
                Eigen::VectorXd whitened = Eigen::Map<const Eigen::VectorXd>(query.features->data(), stat.mean.size()) - stat.mean;
                factor.triangularView<Eigen::Lower>().solveInPlace(whitened);
                long double squared{};
                for (const auto value : whitened) squared += static_cast<long double>(value) * value;
                distances.push_back(squared);
                if (!traced[i]) continue;
                const auto score = -.5L * (squared + health.log_determinant) +
                    (*result.prior == PriorPolicy::Empirical ?
                        std::log(static_cast<long double>(stat.count) / static_cast<long double>(audit.statistics.count)) : 0.L);
                scores.Row(group, SampleIdentity(sample), dataset.sources[sample.source_index].model_key, sample.joint_run_id,
                    method, prior, Label(sample.element), Label(evaluation.classes[*prediction.predicted_class]),
                    Label(evaluation.classes[j]), squared, health.log_determinant, score,
                    prediction.log_probabilities[j], -prediction.log_probabilities[*truth],
                    json::serialize(MatrixRows(whitened)));
            }
            std::ranges::sort(distances);
            const auto quantile = [&](double fraction) -> std::optional<long double> {
                if (distances.empty()) return std::nullopt;
                return distances[static_cast<std::size_t>(fraction * static_cast<double>(distances.size() - 1))];
            };
            covariance.Row(group, method, prior, Label(evaluation.classes[j]), stat.count, result.alpha, result.lambda,
                health.reciprocal_condition, health.log_determinant, class_spectrum.rank, pooled_spectrum.rank,
                regularized_spectrum.rank, json::serialize(class_spectrum.eigenvalues),
                json::serialize(pooled_spectrum.eigenvalues), json::serialize(regularized_spectrum.eigenvalues),
                json::serialize(mean), json::serialize(MatrixRows(class_matrix)), json::serialize(MatrixRows(pooled)),
                json::serialize(MatrixRows(regularized)), distances.size(), quantile(.5), quantile(.95), quantile(1));
        }
    }
    tuning.Close(); neighbors.Close(); covariance.Close(); extreme.Close(); scores.Close();
}

std::vector<Element> ParseClasses(std::string_view text)
{
    std::vector<Element> classes;
    for (;;)
    {
        const auto separator = text.find(',');
        classes.push_back(ChemicalDataHelper::GetElementFromString(std::string(text.substr(0, separator))));
        if (separator == std::string_view::npos) return CanonicalClasses(std::move(classes));
        text.remove_prefix(separator + 1);
    }
}

void RunEvaluation(const fs::path & output, const ClassificationDataset & dataset,
    const std::vector<Element> & classes, std::string_view revision, int jobs, int effective_jobs,
    bool diagnostics, FeatureRepresentation representation = FeatureRepresentation::F6,
    const ClassificationDesign * design = nullptr, TransformationPolicy policy = TransformationPolicy::T0,
    const TraceSamples & traces = {})
{
    const auto evaluation = EvaluateClassification(dataset, classes, effective_jobs, diagnostics, representation, design, policy);
    fs::create_directories(output);
    WriteInventory(output, dataset, evaluation.classes);
    const auto failures = WritePredictions(output, dataset, evaluation);
    WriteMetrics(output, dataset, evaluation);
    if (!evaluation.diagnostics.empty()) WriteDiagnostics(output, dataset, evaluation, traces);
    WriteMetadata(output, dataset, evaluation, failures, revision, jobs, effective_jobs);
    std::cout << output.generic_string() << ": " << dataset.samples.size() << " Output Targets, "
              << evaluation.groups.size() << " held-out groups, " << effective_jobs << " prediction threads"
              << std::endl;
}

void RunStudy(const fs::path & output, const ClassificationDataset & dataset,
    std::string_view class_sets, std::string_view revision, int jobs, int effective_jobs,
    bool nonlinear, const TraceSamples & traces)
{
    ClassificationDesign design;
    design.groups = BuildIndependentGroups(dataset);
    design.folds = BuildGroupedFolds(design.groups);
    for (;;)
    {
        const auto separator = class_sets.find('+');
        const auto classes = ParseClasses(class_sets.substr(0, separator));
        std::string directory;
        for (const auto element : classes) directory += Label(element);
        std::ranges::transform(directory, directory.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        for (const auto rep : kFeatureRepresentations)
        {
            const auto path = output / directory / RepresentationName(rep);
            if (!nonlinear)
                RunEvaluation(path, dataset, classes, revision, jobs, effective_jobs, true, rep, &design,
                    TransformationPolicy::T0, traces);
            else if (rep != FeatureRepresentation::F1 && rep != FeatureRepresentation::F2)
                for (const auto policy : std::span(kTransformationPolicies).subspan<1>())
                    RunEvaluation(path / TransformationName(policy), dataset, classes, revision, jobs, effective_jobs,
                        true, rep, &design, policy, traces);
        }
        if (separator == std::string_view::npos) break;
        class_sets.remove_prefix(separator + 1);
    }
}

using study::GeometryRows;
using study::GeometrySource;

ClassificationDataset GeometryDataset(const ClassificationDataset & common,
    std::span<const GeometryRows> rows, unsigned representation)
{
    auto dataset = common;
    for (auto & sample : dataset.samples)
    {
        if (!sample.HasCompleteFeatures()) continue;
        const auto & source = rows[sample.source_index];
        const auto row = source.find(sample.local_features.serial_id);
        const auto missing = std::numeric_limits<double>::quiet_NaN();
        const auto values = row == source.end() ? std::array{missing, missing} :
            study::GeometryFeatures(row->second.geometry, representation);
        for (std::size_t i = 0; i < values.size(); ++i)
        {
            sample.local_features.features[i] = values[i];
            sample.missing.set(i, !std::isfinite(values[i]));
        }
    }
    return dataset;
}

std::vector<KnnNeighbors> GeometrySearch(const KnnClassifier & model, const ClassificationDataset & data,
    const GroupedFold & fold, const FoldTraining & training, std::size_t k, int jobs)
{
    const auto queries = PrepareFoldQueries(data, fold.test, training.scaler);
    std::vector<KnnNeighbors> neighbors(queries.size());
#ifndef USE_OPENMP
    (void)jobs;
#else
    #pragma omp parallel for num_threads(jobs) schedule(static)
#endif
    for (std::size_t i = 0; i < queries.size(); ++i)
        neighbors[i] = queries[i].features ? model.Nearest(*queries[i].features, k) :
            KnnNeighbors{{}, queries[i].failure};
    return neighbors;
}

std::vector<ClassificationPrediction> GeometryVotes(const KnnClassifier & model,
    std::span<const KnnNeighbors> neighbors, std::size_t k)
{
    std::vector<ClassificationPrediction> predictions;
    predictions.reserve(neighbors.size());
    for (const auto & result : neighbors) predictions.push_back(model.Vote(result, k));
    return predictions;
}

void RunGeometryStudy(const fs::path & output, const ClassificationDataset & common,
    std::span<const GeometrySource> sources, std::string_view revision, int jobs, int effective_jobs)
{
    using Clock = std::chrono::steady_clock;
    double extraction_seconds{};
    const auto extract = [&](double sigma, unsigned seed, unsigned role) {
        const auto start = Clock::now();
        std::vector<GeometryRows> rows;
        for (std::size_t i = 0; i < sources.size(); ++i)
            rows.push_back(study::ComputeGeometry(sources[i], sigma, seed, static_cast<unsigned>(i), role));
        extraction_seconds += std::chrono::duration<double>(Clock::now() - start).count();
        return rows;
    };
    const auto clean = extract(0., 0, 0);
    const auto groups = BuildIndependentGroups(common);
    const ClassificationDesign design{groups, BuildGroupedFolds(groups)};
    std::vector<std::string> group_by_source(sources.size());
    for (const auto & group : groups)
        for (const auto i : group.sources) group_by_source[i] = group.id;
    std::map<std::pair<std::size_t, int>, std::size_t> sample_by_site;
    for (std::size_t i = 0; i < common.samples.size(); ++i)
    {
        const auto & sample = common.samples[i];
        const auto & fitted = sample.local_features;
        sample_by_site.emplace(std::pair{sample.source_index, fitted.serial_id}, i);
        if (!EligibleFeatures(common, i)) continue;
        const auto & g = clean[sample.source_index].at(fitted.serial_id).geometry;
        if (std::bit_cast<std::uint64_t>(g.sum) != std::bit_cast<std::uint64_t>(fitted.features[0]) ||
            std::bit_cast<std::uint64_t>(g.distance) != std::bit_cast<std::uint64_t>(fitted.features[1]))
            throw std::runtime_error("G6/F1 mismatch at " + SampleIdentity(sample));
    }
    Csv inventory(output / "geometry_inventory_coverage.csv");
    inventory.Row("source","group","selected_nonhydrogen","valid_geometry","geometry_only_eligible",
        "f6_eligible","additional_geometry_only","resolution");
    Csv sites(output / "geometry_sites.csv");
    sites.Row("source","group","serial","element","residue","atom_name","structure_category","f6_eligible",
        "geometry_eligible","S","d","n","S/n","S/d","nearest");
    for (std::size_t i = 0; i < sources.size(); ++i)
    {
        std::size_t geometry_eligible{}, common_eligible{}, additional{};
        for (const auto & [serial, site] : sources[i].selected)
        {
            const auto found = clean[i].find(serial);
            const auto sample = sample_by_site.find({i, serial});
            const auto f6 = sample != sample_by_site.end() && EligibleFeatures(common, sample->second);
            const auto eligible = serial > 0 && site.element > Element::HYDROGEN &&
                site.element <= Element::THORIUM && found != clean[i].end() &&
                std::isfinite(found->second.geometry.distance);
            common_eligible += f6;
            geometry_eligible += eligible;
            additional += eligible && !f6;
            const auto & key = common.sources[i].model_key;
            sites.Fields(key, group_by_source[i], serial, Label(site.element), site.residue, site.name,
                static_cast<int>(site.structure), f6, eligible);
            if (found != clean[i].end())
            {
                const auto & g = found->second.geometry;
                sites.Fields(g.sum, g.distance, g.count, study::GeometryFeatures(g, 4)[0],
                    study::GeometryFeatures(g, 5)[0], g.nearest ? std::optional{g.nearest} : std::nullopt);
            }
            else sites.Fields("", "", "", "", "", "");
            sites.End();
        }
        inventory.Row(common.sources[i].model_key, group_by_source[i], sources[i].selected.size(),
            clean[i].size(), geometry_eligible, common_eligible, additional, sources[i].resolution);
    }
    sites.Close(); inventory.Close();
    constexpr std::array<std::string_view, 2> cohorts{"cno", "cnos"};
    const std::array classes{ParseClasses("C,N,O"), ParseClasses("C,N,O,S")};
    using CleanKey = std::tuple<std::size_t, unsigned, std::size_t>;
    std::map<CleanKey, std::pair<std::size_t, ClassificationMetrics>> baseline;
    Csv agreement(output / "geometry_neighbor_agreement.csv");
    agreement.Row("cohort","source","group","sample","truth","predicted","k","truth_vote_fraction","neighbor_agreement");
    for (unsigned representation = 1; representation <= 7; ++representation)
    {
        const auto data = GeometryDataset(common, clean, representation);
        for (std::size_t cohort = 0; cohort < cohorts.size(); ++cohort)
        {
            const auto evaluation = EvaluateClassification(data, classes[cohort], effective_jobs, representation == 6,
                FeatureRepresentation::F1, &design);
            const auto folder = output / "decomposition" / cohorts[cohort] / ("G" + std::to_string(representation));
            fs::create_directories(folder);
            WriteMetrics(folder, data, evaluation);
            const auto failures = WritePredictions(folder, data, evaluation);
            WriteMetadata(folder, data, evaluation, failures, revision, jobs, effective_jobs);
            for (const auto & result : evaluation.results)
            {
                if (result.method != Classifier::Knn) continue;
                if (representation >= 6) baseline[{cohort, representation, result.group}] = {result.k, result.metrics};
                if (representation != 6) continue;
                const auto & fold = design.folds.at(result.group).outer;
                for (std::size_t i = 0; i < fold.test.size(); ++i)
                {
                    const auto & sample = data.samples[fold.test[i]];
                    const auto truth = ClassIndex(classes[cohort], sample.element);
                    const auto & pred = result.predictions[i];
                    if (!truth || !pred.predicted_class) continue;
                    agreement.Row(cohorts[cohort], data.sources[sample.source_index].model_key, groups[result.group].id,
                        SampleIdentity(sample), Label(sample.element), Label(classes[cohort][*pred.predicted_class]), result.k,
                        pred.probabilities[*truth], pred.probabilities[*pred.predicted_class]);
                }
            }
        }
    }
    agreement.Close();
    constexpr std::array scales{0., .01, .025, .05, .10, .20};
    constexpr std::array<unsigned, 3> seeds{20261201, 20261202, 20261203};
    Csv shifts(output / "geometry_perturbation_shifts.csv");
    shifts.Row("source","group","sigma","seed","role","compared","nearest_identity_changes","count_changes",
        "membership_changes","mean_absolute_S_shift","mean_absolute_d_shift");
    Csv perturb(output / "geometry_perturbation_group_results.csv");
    perturb.Row("cohort","representation","design","sigma","seed","group","k","tuning","targets","predicted",
        "balanced_accuracy","paired_delta_ba","end_to_end_ba","macro_f1","recall_C","recall_N","recall_O","recall_S",
        "correct_C","correct_N","correct_O","correct_S","support_C","support_N","support_O","support_S",
        "predicted_C","predicted_N","predicted_O","predicted_S","assigned_C","assigned_N","assigned_O","assigned_S");
    Csv tuning(output / "geometry_perturbation_candidates.csv");
    tuning.Row("cohort","representation","sigma","seed","outer_group","inner_group","k","ba","predicted","eligible");
    const auto write = [&](std::size_t cohort, unsigned rep, std::string_view mode, double sigma, unsigned seed,
        std::size_t group, std::size_t k, std::string_view tuning, const ClassificationMetrics & m) {
        const auto clean_ba = baseline.at({cohort, rep, group}).second.balanced_accuracy;
        perturb.Fields(cohorts[cohort], rep, mode, sigma, seed, groups[group].id, k, tuning, m.target, m.predicted,
            m.balanced_accuracy, clean_ba && m.balanced_accuracy ? std::optional{*m.balanced_accuracy - *clean_ba} : std::nullopt,
            m.end_to_end_balanced_accuracy, m.macro_f1);
        for (const auto member : {&ElementMetrics::recall})
        {
            for (const auto & e : m.elements) perturb.Field(e.*member);
            if (cohort == 0) perturb.Field("");
        }
        for (const auto member : {&ElementMetrics::true_positive, &ElementMetrics::support,
                &ElementMetrics::predicted, &ElementMetrics::assigned})
        {
            for (const auto & e : m.elements) perturb.Field(e.*member);
            if (cohort == 0) perturb.Field("");
        }
        perturb.End();
    };
    for (const auto & [key, result] : baseline)
    {
        const auto [cohort, rep, group] = key;
        for (const auto mode : {"D1","D2"})
            write(cohort, rep, mode, 0., 0, group, result.first, "clean-inner", result.second);
    }
    for (const auto sigma : std::span(scales).subspan<1>())
    {
        for (const auto seed : seeds)
        {
            const auto train_rows = extract(sigma, seed, 1), validation_rows = extract(sigma, seed, 2),
                test_rows = extract(sigma, seed, 3);
            unsigned role{};
            for (const auto & set : {std::cref(train_rows), std::cref(validation_rows), std::cref(test_rows)})
            {
                ++role;
                for (std::size_t i = 0; i < sources.size(); ++i)
                {
                    std::size_t nearest{}, count{}, membership{}, compared{};
                    double s_shift{}, d_shift{};
                    for (const auto & [id, a] : clean[i])
                    {
                        const auto sample = sample_by_site.find({i,id});
                        if (sample == sample_by_site.end() || !EligibleFeatures(common, sample->second)) continue;
                        const auto & b = set.get()[i].at(id);
                        nearest += a.geometry.nearest != b.geometry.nearest;
                        count += a.geometry.count != b.geometry.count;
                        membership += a.members != b.members;
                        s_shift += std::abs(a.geometry.sum - b.geometry.sum);
                        d_shift += std::abs(a.geometry.distance - b.geometry.distance);
                        ++compared;
                    }
                    shifts.Row(common.sources[i].model_key, group_by_source[i], sigma, seed, role, compared,
                        nearest, count, membership, s_shift / static_cast<double>(compared), d_shift / static_cast<double>(compared));
                }
            }
            for (const auto rep : {6u, 7u})
            {
                const auto clean_data = GeometryDataset(common, clean, rep);
                const auto train = GeometryDataset(common, train_rows, rep);
                const auto validation = GeometryDataset(common, validation_rows, rep);
                const auto test = GeometryDataset(common, test_rows, rep);
                for (std::size_t cohort = 0; cohort < classes.size(); ++cohort)
                    for (const auto & fold : design.folds)
                    {
                        const auto & c = classes[cohort];
                        const auto group = fold.outer.held_out_group;
                        const auto evaluate = [&](const auto & training_data, const auto & query_data, const auto & partition,
                            std::span<const std::size_t> ks) {
                            const auto training = PrepareFoldTraining(training_data, partition.training, c, FeatureRepresentation::F1);
                            std::vector<ClassificationMetrics> metrics;
                            std::optional<KnnClassifier> model;
                            std::vector<KnnNeighbors> neighbors;
                            if (training.failure.empty())
                            {
                                model = KnnClassifier::Fit(training.features, training.labels, training.sample_indices,
                                    training.scaler.dimensions, c.size());
                                neighbors = GeometrySearch(*model, query_data, partition, training,
                                    std::min(training.features.size(), ks.front()), effective_jobs);
                            }
                            for (const auto k : ks)
                            {
                                const auto predictions = model ? GeometryVotes(*model, neighbors, k) :
                                    std::vector<ClassificationPrediction>(partition.test.size());
                                metrics.push_back(ComputeClassificationMetrics(
                                    EvaluationObservations(query_data, c, partition.test, predictions), c.size()));
                            }
                            return metrics;
                        };
                        const auto k1 = baseline.at({cohort, rep, group}).first;
                        write(cohort, rep, "D1", sigma, seed, group, k1, "clean-inner",
                            evaluate(clean_data, test, fold.outer, std::span(&k1,1)).front());
                        std::vector<std::vector<std::optional<double>>> scores(kKnnCandidates.size());
                        for (const auto & inner : fold.inner)
                        {
                            const auto metrics = evaluate(train, validation, inner, kKnnCandidates);
                            for (std::size_t j = 0; j < scores.size(); ++j)
                            {
                                const auto & m = metrics[j];
                                scores[j].push_back(m.predicted && m.eligible == m.predicted ? m.balanced_accuracy : std::nullopt);
                                tuning.Row(cohorts[cohort], rep, sigma, seed, groups[group].id,
                                    groups[inner.held_out_group].id, kKnnCandidates[j], scores[j].back(), m.predicted, m.eligible);
                            }
                        }
                        const auto best = SelectGroupedCandidate(scores, fold.inner.size());
                        const auto available = std::ranges::count_if(fold.outer.training, [&](std::size_t i) {
                            return EligibleFeatures(train, i) && ClassIndex(c, train.samples[i].element);
                        });
                        const auto k2 = best ? kKnnCandidates[*best] :
                            std::min(kKnnFallback, static_cast<std::size_t>(available));
                        write(cohort, rep, "D2", sigma, seed, group, k2, best ? "perturbed-inner" : "fallback-no-valid-candidate",
                            evaluate(train, test, fold.outer, std::span(&k2,1)).front());
                    }
            }
            std::cout << "Geometry perturbation " << sigma << " seed " << seed << std::endl;
        }
    }
    shifts.Close(); perturb.Close(); tuning.Close();
    WriteJson(output / "geometry_study_metadata.json", json::object{
        {"revision",revision},{"manifest_sha256",common.manifest_sha256},{"setup","exploratory"},
        {"parity","bitwise G6/F1 for all eligible Output Targets"}, {"geometry_extraction_seconds",extraction_seconds},
        {"loading_seconds",common.loading_seconds},{"reconstruction_seconds",common.reconstruction_seconds},
        {"jobs",effective_jobs},{"sigmas",json::value_from(scales)},{"seeds",json::value_from(seeds)},
        {"roles",json::object{{"1","training"},{"2","validation"},{"3","test"}}},
        {"representations",json::array{"d","S","n","S/n","S/d","S,d","n,d"}}});
}

struct WeightedCandidate
{
    study::BlockWeights weights;
    std::size_t k;
};

void RunWeightedStudy(const fs::path & output, const ClassificationDataset & data,
    std::string_view revision, int jobs, std::span<const study::DerivedSignalRecord> records = {},
    std::span<const study::SignalColumn> layout = {})
{
    using Clock = std::chrono::steady_clock;
    using study::BlockWeights;
    const auto groups = BuildIndependentGroups(data);
    const auto folds = BuildGroupedFolds(groups);
    const auto without_peeling = study::WithoutPeeling(data);
    const auto research_signal = layout.empty() ? std::nullopt :
        std::optional{study::WithSignalBlock(data, records, layout, false)};
    const auto research_all = layout.empty() ? std::nullopt :
        std::optional{study::WithSignalBlock(data, records, layout, true)};
    const auto weights = study::BlockGrid();
    std::vector<WeightedCandidate> candidates;
    for (const auto weight : weights)
        for (const auto k : kKnnCandidates) candidates.push_back({weight,k});
    Csv inner_file(output / "weighted_knn_candidates.csv"), selections(output / "weighted_knn_selected_parameters.csv"),
        predictions(output / "weighted_knn_predictions.csv"), group_results(output / "weighted_knn_group_results.csv");
    std::optional<Csv> signal_distances;
    if (research_all)
    {
        signal_distances.emplace(output / "relative_signal_weighted_distance.csv");
        signal_distances->Row("cohort","policy","group","sample","signal_distance_squared");
    }
    std::ofstream preprocessing(output / "weighted_knn_preprocessing.jsonl");
    preprocessing.exceptions(std::ios::failbit | std::ios::badbit);
    inner_file.Row("cohort","transformation","outer_group","inner_group","peeling","own_signal","k","ba","failure");
    selections.Row("cohort","policy","transformation","group","peeling","own_signal","k","inner_ba","status");
    predictions.Row("cohort","policy","group","sample","truth","predicted","k","tie","p_C","p_N","p_O","p_S",
        "nearest_id","nearest_distance_squared","failure");
    group_results.Row("cohort","policy","transformation","group","peeling","own_signal","k","target","predicted",
        "ba","end_to_end_ba","macro_f1","accuracy","recall_C","recall_N","recall_O","recall_S",
        "correct_C","correct_N","correct_O","correct_S","support_C","support_N","support_O","support_S",
        "predicted_C","predicted_N","predicted_O","predicted_S","assigned_C","assigned_N","assigned_O","assigned_S");
    double scaling_seconds{}, search_seconds{};
    const auto elapsed = [](auto start) { return std::chrono::duration<double>(Clock::now() - start).count(); };
    for (const auto cohort : {"cno","cnos"})
    {
        const auto classes = ParseClasses(std::string_view(cohort) == "cno" ? "C,N,O" : "C,N,O,S");
        for (const auto policy : {TransformationPolicy::T0, TransformationPolicy::T2})
        {
            if (research_all && policy != TransformationPolicy::T2) continue;
            const auto transformation = research_all ? "R1" : TransformationName(policy);
            for (const auto & nested : folds)
            {
                const auto & outer = nested.outer;
                const auto & group = groups[outer.held_out_group].id;
                const auto prepare = [&](const GroupedFold & fold, std::string_view inner) {
                    const auto start = Clock::now();
                    auto prepared = study::PrepareBlockFolds(data, without_peeling, fold, classes, policy,
                        research_signal ? &*research_signal : nullptr, research_all ? &*research_all : nullptr);
                    scaling_seconds += elapsed(start);
                    for (std::size_t mask = 0; mask < prepared.size(); ++mask)
                    {
                        const auto & training = prepared[mask].training;
                        json::array nonlinear;
                        for (const auto i : ScalerFeatureIndices(training.scaler))
                        {
                            const auto & column = training.transformation.columns[i];
                            nonlinear.push_back(json::object{{"index",i},{"operation",NonlinearFunctionName(column.function)},
                                {"scale",json::value_from(column.scale)}});
                        }
                        const auto names = research_all && mask >= 2 ?
                            std::span<const std::string_view>{research_all->research->names} : std::span<const std::string_view>{};
                        preprocessing << json::serialize(json::object{{"cohort",cohort},{"transformation",transformation},
                            {"outer",group},{"inner",inner},{"positive_blocks_mask",mask},{"training_rows",training.sample_indices.size()},
                            {"scaler",ScalerState(training.scaler,names)},{"nonlinear",std::move(nonlinear)},{"failure",training.failure}}) << '\n';
                    }
                    return prepared;
                };
                std::vector<std::vector<std::optional<double>>> scores(candidates.size());
                for (const auto & inner : nested.inner)
                {
                    const auto prepared = prepare(inner, groups[inner.held_out_group].id);
                    std::size_t candidate{};
                    for (const auto weight : weights)
                    {
                        const auto & fold = prepared[study::BlockMask(weight)];
                        const auto metric = study::PackedMetric(fold.training.scaler, weight);
                        const auto model = study::FitBlockKnn(fold.training, metric);
                        const auto search = Clock::now();
                        const auto nearest = model ? study::SearchBlockKnn(*model, metric, fold.queries,
                            std::min(kKnnCandidates.front(), fold.training.features.size()), jobs) : std::vector<KnnNeighbors>{};
                        search_seconds += elapsed(search);
                        for (const auto k : kKnnCandidates)
                        {
                            std::string failure = fold.training.failure;
                            std::optional<double> ba;
                            if (failure.empty() && !model) failure = "no-active-distances";
                            if (failure.empty() && k > fold.training.features.size()) failure = "k-exceeds-training-size";
                            if (failure.empty())
                            {
                                const auto votes = GeometryVotes(*model, nearest, k);
                                const auto observations = EvaluationObservations(data, classes, inner.test, votes);
                                const auto m = ComputeClassificationMetrics(observations, classes.size());
                                if (research_all && m.predicted > 0) ba = m.end_to_end_balanced_accuracy;
                                else if (m.eligible && m.eligible == m.predicted && m.balanced_accuracy) ba = m.balanced_accuracy;
                                else failure = "incomplete-inner-predictions";
                            }
                            scores[candidate++].push_back(ba);
                            inner_file.Row(cohort,transformation,group,groups[inner.held_out_group].id,weight.peeling,
                                weight.own_signal,k,ba,failure);
                        }
                    }
                }
                const auto prepared = prepare(outer, "");
                using Choice = std::pair<std::string_view, std::optional<BlockWeights>>;
                const std::vector<Choice> fixed = policy == TransformationPolicy::T0 ?
                    std::vector<Choice>{{"A0",BlockWeights{0,0}},{"A1",BlockWeights{1,0}},
                        {"A2",BlockWeights{1,1}},{"A4",std::nullopt}} :
                    std::vector<Choice>{{"A3",BlockWeights{1,1}},{"A5",std::nullopt}};
                for (const auto & [id, restricted] : fixed)
                {
                    auto comparable = scores;
                    if (restricted)
                        for (std::size_t i = 0; i < candidates.size(); ++i)
                            if (candidates[i].weights != *restricted) comparable[i].clear();
                    const auto best = SelectGroupedCandidate(comparable, nested.inner.size());
                    const auto selected = best ? candidates[*best] : WeightedCandidate{restricted.value_or(BlockWeights{}),0};
                    const auto & fold = prepared[study::BlockMask(selected.weights)];
                    const auto metric = study::PackedMetric(fold.training.scaler, selected.weights);
                    const auto model = study::FitBlockKnn(fold.training, metric);
                    const auto k = best ? selected.k : std::min(kKnnFallback, fold.training.features.size());
                    const auto ba = best ? std::optional{std::accumulate(scores[*best].begin(), scores[*best].end(), 0.L,
                        [](long double total, const auto & value) { return total + *value; }) /
                        static_cast<long double>(nested.inner.size())} : std::nullopt;
                    selections.Row(cohort,id,transformation,group,selected.weights.peeling,selected.weights.own_signal,k,ba,
                        best ? "selected-by-inner-groups" : nested.inner.empty() ?
                        "fallback-insufficient-independent-groups" : "fallback-no-valid-inner-candidate");
                    const auto search = Clock::now();
                    const auto nearest = model ? study::SearchBlockKnn(*model, metric, fold.queries, k, jobs) : std::vector<KnnNeighbors>{};
                    search_seconds += elapsed(search);
                    auto votes = model ? GeometryVotes(*model, nearest, k) : std::vector<ClassificationPrediction>(outer.test.size());
                    if (!model)
                        for (auto & vote : votes) vote.failure = fold.training.failure.empty() ? "no-active-distances" : fold.training.failure;
                    const auto m = ComputeClassificationMetrics(EvaluationObservations(data, classes, outer.test, votes), classes.size());
                    group_results.Fields(cohort,id,transformation,group,selected.weights.peeling,selected.weights.own_signal,k,
                        m.target,m.predicted,m.balanced_accuracy,m.end_to_end_balanced_accuracy,m.macro_f1,m.accuracy);
                    for (const auto & element : m.elements) group_results.Field(element.recall);
                    if (classes.size() == 3) group_results.Field("");
                    for (const auto member : {&ElementMetrics::true_positive,&ElementMetrics::support,
                            &ElementMetrics::predicted,&ElementMetrics::assigned})
                    {
                        for (const auto & element : m.elements) group_results.Field(element.*member);
                        if (classes.size() == 3) group_results.Field("");
                    }
                    group_results.End();
                    for (std::size_t i = 0; i < outer.test.size(); ++i)
                    {
                        const auto & row = data.samples[outer.test[i]];
                        if (!ClassIndex(classes,row.element)) continue;
                        const auto & vote = votes[i];
                        predictions.Fields(cohort,id,group,SampleIdentity(row),Label(row.element),
                            vote.predicted_class ? Label(classes[*vote.predicted_class]) : "",k,vote.tie);
                        for (std::size_t e = 0; e < 4; ++e)
                            predictions.Field(e < vote.probabilities.size() ? std::optional{vote.probabilities[e]} : std::nullopt);
                        if (model && !nearest[i].rows.empty())
                        {
                            const auto & best_neighbor = nearest[i].rows.front();
                            predictions.Fields(SampleIdentity(data.samples[nearest[i].rows.front().sample_index]),
                                nearest[i].rows.front().squared_distance);
                            if (signal_distances)
                            {
                                const auto pos = std::ranges::lower_bound(fold.training.sample_indices, best_neighbor.sample_index);
                                const auto training_row = static_cast<std::size_t>(pos - fold.training.sample_indices.begin());
                                signal_distances->Row(cohort,id,group,SampleIdentity(row),
                                    study::SignalDistanceContribution(fold,i,training_row,selected.weights.own_signal));
                            }
                        }
                        else predictions.Fields("","");
                        predictions.Field(vote.failure); predictions.End();
                    }
                }
                std::cout << "Weighted KNN " << cohort << ' ' << transformation << ' ' << group << std::endl;
            }
        }
    }
    inner_file.Close(); selections.Close(); predictions.Close(); group_results.Close(); preprocessing.close();
    if (signal_distances) signal_distances->Close();
    json::array sources, memberships;
    for (const auto & source : data.sources)
        sources.push_back(json::object{{"key",source.model_key},{"group",source.validation_group},{"inputs",Metadata(source)}});
    for (const auto & group : groups)
        memberships.push_back(json::object{{"id",group.id},{"sources",json::value_from(group.sources)},{"targets",group.samples.size()}});
    WriteJson(output / "weighted_knn_metadata.json", json::object{{"revision",revision},{"jobs",jobs},
        {"manifest_sha256",data.manifest_sha256},{"evaluation_status","exploratory"},{"sources",std::move(sources)},
        {"groups",std::move(memberships)},{"weights",json::value_from(study::kBlockWeights)},{"k",json::value_from(kKnnCandidates)},
        {"distance","geometry + w_p*peeling + w_s*Own Signal squared distances; positive weights scale deltas by sqrt(w)"},
        {"selection","complete inner-group BA; ties by lower sum, lower own-signal, larger k"},
        {"loading_seconds",data.loading_seconds},{"reconstruction_seconds",data.reconstruction_seconds},
        {"preprocessing_seconds",scaling_seconds},{"neighbor_search_seconds",search_seconds}});
}

TraceSamples ReadTraceSamples(const fs::path & path)
{
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot read diagnostic trace IDs.");
    std::ostringstream text;
    text << file.rdbuf();
    const auto records = json::parse(text.str());
    TraceSamples samples;
    for (const auto & record : records.as_array())
    {
        const auto & row = record.as_object();
        samples.emplace(std::string(row.at("sample").as_string()), std::string(row.at("joint_run").as_string()));
    }
    return samples;
}

} // namespace

int main(int argc, char ** argv)
{
    if (argc < 6 || argc > 8)
    {
        std::cerr << "Usage: classification_evaluation MANIFEST OUTPUT_DIRECTORY C,N,O JOBS GIT_REVISION [--diagnostics|--inventory-only|--representation-study|--transformation-study|--geometry-study|--weighted-study|--relative-weighted-study] [TRACE_IDS_JSON]\n";
        return 2;
    }
    try
    {
        if (std::string_view(argv[1]) == "--compare-support" && argc == 6)
        {
            CompareSupport(argv[2], argv[3], argv[4], argv[5]);
            return 0;
        }
        int jobs{};
        const std::string_view workers = argv[4];
        const auto [end, error] = std::from_chars(workers.data(), workers.data() + workers.size(), jobs);
        if (error != std::errc{} || end != workers.data() + workers.size() || jobs < 1 || jobs > 4)
            throw std::invalid_argument("JOBS must be an integer from one to four.");
        const std::string_view revision = argv[5];
        if (revision.empty()) throw std::invalid_argument("GIT_REVISION must identify the analyzed build.");
        const std::string_view option = argc >= 7 ? argv[6] : "";
        if (!option.empty() && option != "--diagnostics" && option != "--inventory-only" &&
            option != "--representation-study" && option != "--transformation-study" && option != "--geometry-study" &&
            option != "--weighted-study" && option != "--relative-weighted-study")
            throw std::invalid_argument("Unknown evaluation option.");
        if (argc == 8 && (option.empty() || option == "--inventory-only"))
            throw std::invalid_argument("Trace IDs require a diagnostic evaluation.");
        const auto traces = argc == 8 ? ReadTraceSamples(argv[7]) : TraceSamples{};
        const fs::path output = argv[2];
        fs::create_directories(output);
        std::vector<GeometrySource> geometry;
        std::vector<study::JointSignalRun> joint_signals;
        const auto dataset = LoadClassificationDataset(argv[1], [&](const ModelObject & model, std::size_t) {
            if (option == "--geometry-study") geometry.push_back(study::CaptureGeometry(model));
            if (option == "--relative-weighted-study")
            {
                const auto & joint = model.GetAnalysisView().GetJointResult();
                joint_signals.push_back(joint ? study::ExtractJointSignal(*joint) : study::JointSignalRun{});
            }
        });
        std::optional<bool> simulation;
        for (const auto & source : dataset.sources)
        {
            if (!source.metadata || !source.exclusions.empty()) continue;
            if (simulation && *simulation != source.metadata->simulation)
                throw std::invalid_argument("Run real and simulated sources in separate manifests.");
            simulation = source.metadata->simulation;
        }
        if (option == "--inventory-only")
        {
            WriteInventory(output, dataset, ParseClasses(argv[3]));
            return 0;
        }
        int effective_jobs = 1;
#ifdef USE_OPENMP
        #pragma omp parallel num_threads(jobs)
        {
            #pragma omp single
            effective_jobs = omp_get_num_threads();
        }
#endif
        if (option == "--geometry-study")
            RunGeometryStudy(output, dataset, geometry, revision, jobs, effective_jobs);
        else if (option == "--weighted-study")
            RunWeightedStudy(output, dataset, revision, effective_jobs);
        else if (option == "--relative-weighted-study")
        {
            std::vector<study::DerivedSignalRecord> records;
            for (const auto & sample : dataset.samples)
                records.push_back(study::ExtractDerivedSignal(joint_signals.at(sample.source_index),
                    sample.local_features.serial_id));
            for (const auto index : {0u, 3u, 6u, 7u})
            {
                const auto path = output / ("X" + std::to_string(index));
                fs::create_directories(path);
                RunWeightedStudy(path, dataset, revision, effective_jobs, records, study::kSignalLayouts[index]);
            }
        }
        else if (option == "--representation-study" || option == "--transformation-study")
            RunStudy(output, dataset, argv[3], revision, jobs, effective_jobs, option == "--transformation-study", traces);
        else
            RunEvaluation(output, dataset, ParseClasses(argv[3]), revision, jobs, effective_jobs, option == "--diagnostics",
                FeatureRepresentation::F6, nullptr, TransformationPolicy::T0, traces);
    }
    catch (const std::exception & error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

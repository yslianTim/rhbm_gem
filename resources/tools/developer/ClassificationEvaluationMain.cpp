#include "core/classifier/ClassificationEvaluation.hpp"
#include "data/io/detail/JointResultJson.hpp"
#include "data/io/detail/PersistenceSchema.hpp"

#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/hrl/GaussianEstimationTypes.hpp>

#include <boost/json.hpp>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <map>
#include <sstream>
#include <type_traits>

#ifdef USE_OPENMP
#include <omp.h>
#endif

namespace {
using namespace rhbm_gem;
using namespace rhbm_gem::core::classifier;
namespace json = boost::json;
namespace fs = std::filesystem;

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
    const ClassificationEvaluation & evaluation)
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
        const bool target = ClassIndex(evaluation.classes, sample.element).has_value();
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
            json::array scaler, conditioning;
            if (model.scaler.dimensions)
                for (std::size_t i = 0; i < model.scaler.columns.size(); ++i)
                {
                    const auto & c = model.scaler.columns[i];
                    scaler.push_back(json::object{{"feature", kLocalFittingFeatureNames[i]}, {"active", c.active},
                        {"positive_deviation_fallback", c.zero_mad_fallback}, {"exponent", c.exponent},
                        {"lower", Decimal(c.lower)}, {"upper", Decimal(c.upper)},
                        {"half_gap", Decimal(c.half_gap)}, {"normalized_denominator", Decimal(c.denominator)}});
                }
            for (const auto & factor : model.covariance)
                conditioning.push_back(json::object{{"log_determinant", factor.log_determinant},
                    {"reciprocal_condition", factor.reciprocal_condition}});
            selections.push_back(json::object{{"method", ClassifierName(model.method)}, {"prior", PriorName(model.method, model.prior)},
                {"k", model.k ? json::value(model.k) : json::value(nullptr)}, {"alpha", json::value_from(model.alpha)}, {"lambda", json::value_from(model.lambda)},
                {"status", model.tuning_status}, {"failure", model.failure}, {"active_dimensions", model.scaler.dimensions},
                {"training_classes", json::value_from(model.training_counts)}, {"scaler", std::move(scaler)}, {"conditioning", std::move(conditioning)}});
        }
        folds.push_back(json::object{{"outer", fold_json(fold.outer, std::nullopt)}, {"inner", std::move(inner)}, {"selections", std::move(selections)}});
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
            {"scaling", timing.scaling_seconds}, {"knn_fit", timing.knn_fit_seconds}, {"knn_prediction", timing.knn_prediction_seconds},
            {"discriminant_statistics", timing.class_statistics_seconds}, {"discriminant_factorization", timing.discriminant_fit_seconds},
            {"discriminant_prediction", timing.discriminant_prediction_seconds}, {"nested_total", timing.total_seconds}}}
    });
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

} // namespace

int main(int argc, char ** argv)
{
    if (argc != 6)
    {
        std::cerr << "Usage: classification_evaluation MANIFEST OUTPUT_DIRECTORY C,N,O JOBS GIT_REVISION\n";
        return 2;
    }
    try
    {
        int jobs{};
        const std::string_view workers = argv[4];
        const auto [end, error] = std::from_chars(workers.data(), workers.data() + workers.size(), jobs);
        if (error != std::errc{} || end != workers.data() + workers.size() || jobs < 1 || jobs > 4)
            throw std::invalid_argument("JOBS must be an integer from one to four.");
        const std::string_view revision = argv[5];
        if (revision.empty()) throw std::invalid_argument("GIT_REVISION must identify the analyzed build.");
        auto classes = ParseClasses(argv[3]);
        const auto dataset = LoadClassificationDataset(argv[1]);
        std::optional<bool> simulation;
        for (const auto & source : dataset.sources)
        {
            if (!source.metadata || !source.exclusions.empty()) continue;
            if (simulation && *simulation != source.metadata->simulation)
                throw std::invalid_argument("Run real and simulated sources in separate manifests.");
            simulation = source.metadata->simulation;
        }
        int effective_jobs = 1;
#ifdef USE_OPENMP
        #pragma omp parallel num_threads(jobs)
        {
            #pragma omp single
            effective_jobs = omp_get_num_threads();
        }
#endif
        const auto evaluation = EvaluateClassification(dataset, std::move(classes), effective_jobs);
        const fs::path output = argv[2];
        fs::create_directories(output);
        WriteInventory(output, dataset, evaluation);
        const auto failures = WritePredictions(output, dataset, evaluation);
        WriteMetrics(output, dataset, evaluation);
        WriteMetadata(output, dataset, evaluation, failures, revision, jobs, effective_jobs);
        std::cout << dataset.samples.size() << " Output Targets, " << evaluation.groups.size()
                  << " held-out groups, " << effective_jobs << " prediction threads\n";
    }
    catch (const std::exception & error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

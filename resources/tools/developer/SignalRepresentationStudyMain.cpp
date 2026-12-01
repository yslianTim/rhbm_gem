#include "DerivedSignalStudy.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>

#include <boost/json.hpp>
#include <Eigen/Core>

#include <charconv>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>

namespace {

using namespace rhbm_gem;
using namespace rhbm_gem::core::classifier;
using namespace rhbm_gem::core::classifier::study;
namespace fs = std::filesystem;
namespace json = boost::json;
using Clock = std::chrono::steady_clock;

auto Output(const fs::path & path)
{
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open(path);
    out << std::setprecision(std::numeric_limits<long double>::max_digits10);
    return out;
}

template<class T>
void Value(std::ostream & out, std::optional<T> value)
{
    if (value && std::isfinite(*value)) out << *value;
}

auto Label(Element e) { return ChemicalDataHelper::GetLabel(e); }

struct RunScope
{
    JointSignalRun signal;
    std::set<std::string> chains;
    std::optional<double> normalization_divisor;
    double extraction_seconds{};
};

RunScope CaptureRun(const ModelObject & model)
{
    const auto start = Clock::now();
    RunScope scope;
    for (const auto * atom : model.GetSelectedAtoms()) scope.chains.insert(atom->GetChainID());
    const auto & joint = model.GetAnalysisView().GetJointResult();
    if (joint)
    {
        scope.signal = ExtractJointSignal(*joint);
        if (joint->metadata.map_normalization) scope.normalization_divisor = joint->metadata.map_normalization->divisor;
    }
    scope.extraction_seconds = std::chrono::duration<double>(Clock::now() - start).count();
    return scope;
}

std::vector<DerivedSignalRecord> WriteAudit(const fs::path & output, const ClassificationDataset & data,
    std::span<const RunScope> scopes)
{
    auto population = Output(output / "joint_width_median_population.csv");
    auto provenance = Output(output / "joint_width_median_provenance.jsonl");
    auto features = Output(output / "derived_signal_features.csv");
    population << "source,group,run,outputs,optimized_buffer,fixed_halo,valid_widths,missing_widths,"
        "lower,upper,q1,median,q3,calibration_q50,median_over_q50,output_median,interior_median,adequate_median,complete\n";
    features << "source,group,run,serial,element,A,tau,C,charge_to_amplitude,relative_width,charge_status,"
        "width_status,width_boundary,conditioning,joint_qualified,original_complete,signal_peeling,tail_peeling,H0,IG,IC\n";
    using Boundary = rhbm_gem::core::joint_component::WidthBoundaryStatus;
    const auto width_state = [](Boundary s) {
        return std::array{"interior", "lower", "upper", "unavailable"}.at(static_cast<std::size_t>(s));
    };
    for (std::size_t i = 0; i < scopes.size(); ++i)
    {
        const auto & source = data.sources[i];
        const auto & scope = scopes[i];
        const auto & run = scope.signal;
        std::vector<double> widths;
        std::size_t lower{}, upper{};
        for (const auto & [serial, p] : run.points)
        {
            widths.push_back(p.width);
            lower += p.boundary == Boundary::LowerBound;
            upper += p.boundary == Boundary::UpperBound;
        }
        std::ranges::sort(widths);
        const auto quantile = [&](double p) -> std::optional<double> {
            if (widths.empty()) return {};
            const double index = p * static_cast<double>(widths.size() - 1);
            const auto k = static_cast<std::size_t>(index);
            return std::lerp(widths[k], widths[std::min(k + 1, widths.size() - 1)], index - static_cast<double>(k));
        };
        population << source.model_key << ',' << source.validation_group << ',' << run.run_id << ',' << run.outputs
            << ',' << run.buffers << ',' << run.fixed_halos << ',' << widths.size() << ','
            << run.outputs + run.buffers - widths.size() << ',' << lower << ',' << upper;
        for (const auto v : {quantile(.25), run.median, quantile(.75), run.calibration_q50,
            run.median && run.calibration_q50 ? SignalRatio(*run.median, *run.calibration_q50).value : std::nullopt,
            run.output_median, run.interior_median, run.adequate_median})
        {
            population << ',';
            Value(population, v);
        }
        population << ',' << run.complete << '\n';
        provenance << json::serialize(json::object{{"source",source.model_key},{"run",run.run_id},
            {"scope","certified component state used by JointStage publication, with assembled fitting-to-original mapping"},
            {"selected_chains",json::value_from(scope.chains)},{"normalization_divisor",json::value_from(scope.normalization_divisor)},
            {"median_seconds",scope.extraction_seconds},{"single_width",widths.size() == 1},
            {"model_sha256",json::value_from(source.metadata ? source.metadata->model_sha256 : std::nullopt)},
            {"map_sha256",json::value_from(source.metadata ? source.metadata->map_sha256 : std::nullopt)}}) << '\n';
    }
    std::vector<DerivedSignalRecord> records;
    records.reserve(data.samples.size());
    for (const auto & sample : data.samples)
    {
        const auto & source = data.sources[sample.source_index];
        const auto & run = scopes[sample.source_index].signal;
        const auto serial = sample.local_features.serial_id;
        const auto & record = records.emplace_back(ExtractDerivedSignal(run, serial));
        if (record.point && (record.point->role != FittingRole::OutputTarget || run.run_id.empty() ||
            run.run_id != sample.joint_run_id))
            throw std::runtime_error("Accepted Output point has inconsistent Joint run identity: " + source.model_key);
        if (record.point)
            for (const auto &[i, v] : std::array{std::pair{4u, record.point->amplitude},
                std::pair{5u, record.point->width}, std::pair{6u, record.point->charge}})
                if (!sample.missing[i] && sample.local_features.features[i] != v)
                    throw std::runtime_error("Saved Joint point disagrees with the Output stage: " + source.model_key);
        features << source.model_key << ',' << source.validation_group << ',' << run.run_id << ','
            << serial << ',' << Label(sample.element);
        const auto point = record.point;
        for (const auto v : {point ? std::optional{point->amplitude} : std::nullopt,
            point ? std::optional{point->width} : std::nullopt, point ? std::optional{point->charge} : std::nullopt,
            record.charge_to_amplitude.value, record.relative_width.value})
        {
            features << ',';
            Value(features, v);
        }
        features << ',' << RatioStatusName(record.charge_to_amplitude.status)
            << ',' << RatioStatusName(record.relative_width.status) << ','
            << width_state(sample.quality.width_boundary) << ',' << sample.quality.local_conditioning << ','
            << (sample.quality.joint_qualification == JointCheckStatus::Passed) << ',' << sample.HasCompleteFeatures();
        for (const auto i : {2u, 3u, 7u, 8u, 9u})
        {
            features << ',';
            Value(features, std::optional{sample.local_features.features[i]});
        }
        features << '\n';
    }
    return records;
}

void Evaluate(std::ostream & results, std::ostream & predictions, std::ostream & diagnostics,
    const ClassificationDataset & data, std::string_view cohort, std::string_view name,
    bool robust, std::vector<Element> classes, FeatureRepresentation baseline, int jobs)
{
    const auto policy = robust && !data.research ? TransformationPolicy::T2 : TransformationPolicy::T0;
    const auto evaluation = EvaluateClassification(data, std::move(classes), jobs, true, baseline, nullptr, policy);
    const auto transform = name.starts_with("X") ? (robust ? "R1" : "R0") : TransformationName(policy);
    const auto tag = [&](std::ostream & out) -> std::ostream & { return out << cohort << ',' << name << ',' << transform; };
    for (const auto & fold : evaluation.results)
    {
        const auto & group = evaluation.groups[fold.group].id;
        const auto method = ClassifierName(fold.method);
        const auto prior = PriorName(fold.method, fold.prior);
        const auto & m = fold.metrics;
        tag(results) << ',' << group << ',' << method << ',' << prior << ',' << fold.k << ',';
        Value(results, fold.alpha); results << ','; Value(results, fold.lambda);
        results << ',' << m.target << ',' << m.complete << ',' << m.eligible << ',' << m.predicted << ',';
        Value(results, m.balanced_accuracy); results << ','; Value(results, m.end_to_end_balanced_accuracy);
        results << ','; Value(results, m.macro_f1); results << ','; Value(results, m.accuracy);
        results << ','; Value(results, m.brier); results << ',';
        if (m.infinite_log_loss) results << "inf"; else Value(results, m.log_loss);
        results << ',' << fold.tuning_status << ',' << std::quoted(fold.failure);
        for (const auto & e : m.elements)
        {
            results << ',' << e.support << ',' << e.predicted << ',' << e.true_positive << ',' << e.assigned << ',';
            Value(results, e.recall); results << ','; Value(results, e.precision); results << ','; Value(results, e.f1);
        }
        if (m.elements.size() == 3) results << ",,,,,,,";
        results << '\n';
        const auto & targets = evaluation.folds[fold.group].outer.test;
        for (std::size_t i = 0; i < targets.size(); ++i)
        {
            const auto & sample = data.samples[targets[i]];
            if (!ClassIndex(evaluation.classes, sample.element)) continue;
            const auto & prediction = fold.predictions[i];
            tag(predictions) << ',' << group << ',' << method << ',' << prior << ','
                << data.sources[sample.source_index].model_key << ',' << sample.local_features.serial_id << ','
                << Label(sample.element) << ',';
            if (prediction.predicted_class) predictions << Label(evaluation.classes[*prediction.predicted_class]);
            predictions << ',' << CompleteFeatures(data, targets[i]) << ',' << std::quoted(prediction.failure);
            for (std::size_t c = 0; c < 4; ++c)
            {
                predictions << ',';
                if (c < prediction.probabilities.size()) predictions << prediction.probabilities[c];
            }
            predictions << '\n';
        }
        json::array covariance;
        for (const auto & c : fold.covariance)
            covariance.push_back(json::object{{"reciprocal_condition",c.reciprocal_condition}});
        diagnostics << json::serialize(json::object{{"cohort",cohort},{"representation",name},
            {"transformation",transform},{"outer",group},{"method",method},{"prior",prior},
            {"covariance",std::move(covariance)}}) << '\n';
    }
    for (const auto & state : evaluation.preprocessing)
    {
        json::array columns;
        const auto indices = data.research ? std::span{kCanonicalFeatureIndices}.first(data.research->names.size()) :
            FeatureIndices(baseline);
        for (const auto i : indices)
        {
            const auto & col = state.scaler.columns[i];
            const auto & transform_col = state.transformation.columns[i];
            const auto denominator = std::scalbn(static_cast<double>(col.denominator), col.exponent);
            columns.push_back(json::object{{"feature",data.research ? data.research->names[i] : kLocalFittingFeatureNames[i]},
                {"active",col.active},{"exponent",col.exponent},{"median_lower_scaled",static_cast<double>(col.lower)},
                {"median_upper_scaled",static_cast<double>(col.upper)},{"denominator",denominator},
                {"zero_mad_fallback",col.zero_mad_fallback},{"operation",NonlinearFunctionName(transform_col.function)},
                {"transform_scale",json::value_from(transform_col.scale)}});
        }
        diagnostics << json::serialize(json::object{{"cohort",cohort},{"representation",name},{"transformation",transform},
            {"outer",evaluation.groups[state.outer].id},{"inner",state.inner ? json::value(evaluation.groups[*state.inner].id) : json::value{}},
            {"training_rows",state.training_rows},{"failure",state.failure},{"columns",std::move(columns)}}) << '\n';
    }
    std::cout << cohort << ' ' << name << ' ' << transform << ' ' << evaluation.timings.total_seconds << " s\n" << std::flush;
}

void RealStudy(const fs::path & manifest, const fs::path & output, int jobs, std::string_view revision, bool audit_only)
{
    std::vector<RunScope> scopes;
    auto data = LoadClassificationDataset(manifest, [&](const ModelObject & model, std::size_t) {
        scopes.push_back(CaptureRun(model));
    });
    const auto records = WriteAudit(output, data, scopes);
    auto metadata = Output(output / "classification_experiment_metadata.json");
    metadata << json::serialize(json::object{{"revision",revision},{"jobs",jobs},{"study_status","exploratory"},
        {"manifest_sha256",data.manifest_sha256},{"output_targets",data.samples.size()},
        {"sqlite_loading_seconds",data.loading_seconds},{"reconstruction_seconds",data.reconstruction_seconds}}) << '\n';
    if (audit_only) return;
    auto results = Output(output / "signal_representation_group_results.csv");
    auto predictions = Output(output / "signal_representation_predictions.csv");
    auto diagnostics = Output(output / "derived_signal_scaling_diagnostics.jsonl");
    results << "cohort,representation,transformation,group,method,prior,k,alpha,lambda,targets,complete,eligible,"
        "predicted,ba,end_to_end_ba,macro_f1,accuracy,brier,log_loss,tuning,failure";
    for (const auto e : {"C","N","O","S"})
        for (const auto m : {"support","predicted","correct","assigned","recall","precision","f1"}) results << ',' << e << '_' << m;
    results << '\n';
    predictions << "cohort,representation,transformation,group,method,prior,source,serial,element,prediction,"
        "complete,failure,p_C,p_N,p_O,p_S\n";
    std::vector classes{Element::CARBON, Element::NITROGEN, Element::OXYGEN, Element::SULFUR};
    for (bool robust : {false, true})
    {
        for (std::size_t i = 0; i < kSignalLayouts.size(); ++i)
        {
            if (i == 0) data.research.reset();
            else data.research = SignalFeatureRows(records, kSignalLayouts[i], robust);
            const auto name = "X" + std::to_string(i);
            Evaluate(results, predictions, diagnostics, data, "CNO", name, robust,
                {classes.begin(), classes.end() - 1}, FeatureRepresentation::F3, jobs);
            Evaluate(results, predictions, diagnostics, data, "CNOS", name, robust, classes, FeatureRepresentation::F3, jobs);
        }
        data.research.reset();
        for (const auto baseline : {FeatureRepresentation::F4, FeatureRepresentation::F5})
        {
            Evaluate(results, predictions, diagnostics, data, "CNO", RepresentationName(baseline), robust,
                {classes.begin(), classes.end() - 1}, baseline, jobs);
            Evaluate(results, predictions, diagnostics, data, "CNOS", RepresentationName(baseline), robust, classes, baseline, jobs);
        }
    }
}

struct SimulationCohort
{
    ClassificationDataset data;
    std::vector<RunScope> scopes;
    std::vector<DerivedSignalRecord> estimated, truth;
};

void LoadSimulation(const fs::path & directory, std::map<std::string, SimulationCohort> & cohorts)
{
    const auto database = directory / "signal.sqlite";
    const DataRepository repository(database, DataRepository::Access::ReadOnly);
    std::ifstream truth_csv(directory / "signal_simulation_truth.csv");
    std::ifstream fingerprints(directory / "signal_run_fingerprints.jsonl");
    std::ifstream recovery(directory / "signal_parameter_recovery.csv");
    if (!truth_csv || !fingerprints || !recovery) throw std::runtime_error("Missing saved simulation evidence.");
    std::map<std::pair<std::string, int>, Element> labels;
    std::map<std::string, std::map<int, AcceptedSignalPoint>> truth;
    const auto csv = [](const std::string & line) {
        std::vector<std::string> columns;
        std::istringstream values(line);
        for (std::string cell; std::getline(values, cell, ',');) columns.push_back(std::move(cell));
        return columns;
    };
    std::string line;
    std::getline(truth_csv, line);
    while (std::getline(truth_csv, line))
    {
        const auto row = csv(line);
        if (!labels.emplace(std::pair{row.at(3), std::stoi(row.at(4))},
            ChemicalDataHelper::GetElementFromString(row.at(5))).second)
            throw std::runtime_error("Duplicate simulation truth atom identity.");
    }
    std::getline(recovery, line);
    const auto header = csv(line);
    const auto field = [&](std::string_view name) {
        const auto it = std::ranges::find(header, name);
        if (it == header.end()) throw std::runtime_error("Missing simulation truth field: " + std::string(name));
        return static_cast<std::size_t>(it - header.begin());
    };
    const auto amplitude = field("true_A"), width = field("true_tau"), charge = field("true_C");
    while (std::getline(recovery, line))
    {
        const auto row = csv(line);
        if (row.at(amplitude).empty()) continue;
        if (!truth[row.at(1)].emplace(std::stoi(row.at(3)), AcceptedSignalPoint{std::stod(row.at(amplitude)),
            std::stod(row.at(width)), std::stod(row.at(charge)), FittingRole::OutputTarget,
            rhbm_gem::core::joint_component::WidthBoundaryStatus::Unavailable, {}}).second)
            throw std::runtime_error("Duplicate recovery truth atom identity.");
    }
    while (std::getline(fingerprints, line))
    {
        const auto saved = json::parse(line).as_object();
        const auto name = json::value_to<std::string>(saved.at("condition"));
        const auto key = json::value_to<std::string>(saved.at("key"));
        const auto model = repository.LoadModel(key);
        auto & cohort = cohorts[name];
        auto & data = cohort.data;
        ClassificationSource source;
        source.database = database;
        source.model_key = key;
        source.validation_group = source.map_family = json::value_to<std::string>(saved.at("group"));
        auto samples = BuildClassificationSamples(*model, source, data.sources.size());
        if (!source.metadata || json::value_from(source.metadata->model_sha256) != saved.at("model_sha256") ||
            json::value_from(source.metadata->map_sha256) != saved.at("map_sha256"))
            throw std::runtime_error("Simulation input fingerprints disagree: " + key);
        const auto & scope = cohort.scopes.emplace_back(CaptureRun(*model));
        JointSignalRun reference;
        if (truth.contains(key))
        {
            reference.points = truth.at(key);
            if (reference.points.size() != samples.size()) throw std::runtime_error("Incomplete generated truth population.");
            std::vector<double> widths;
            for (const auto & [id, p] : reference.points) widths.push_back(p.width);
            reference.median = AcceptedWidthMedian(std::move(widths));
        }
        for (auto & sample : samples)
        {
            const auto id = sample.local_features.serial_id;
            if (sample.element != Element::CARBON) throw std::runtime_error("Expected blinded simulation model.");
            sample.element = labels.at({key, id});
            cohort.truth.push_back(ExtractDerivedSignal(reference, id));
            cohort.estimated.push_back(ExtractDerivedSignal(scope.signal, id));
        }
        std::ranges::move(samples, std::back_inserter(data.samples));
        data.sources.push_back(std::move(source));
    }
}

std::vector<ClassificationPrediction> PredictKnn(const ClassificationDataset & test,
    std::span<const std::size_t> targets, const FoldTraining & training, std::size_t k, int jobs)
{
    std::vector<ClassificationPrediction> predictions(targets.size());
    if (!training.failure.empty() || !k || k > training.features.size())
    {
        for (auto & p : predictions) p.failure = training.failure.empty() ? "invalid-k" : training.failure;
        return predictions;
    }
    const auto queries = PrepareFoldQueries(test, targets, training.scaler, training.transformation);
    const auto model = KnnClassifier::Fit(training.features, training.labels, training.sample_indices,
        training.scaler.dimensions, training.class_counts.size());
#ifdef USE_OPENMP
    #pragma omp parallel for num_threads(jobs) schedule(static)
#else
    (void)jobs;
#endif
    for (std::size_t i = 0; i < queries.size(); ++i)
    {
        if (queries[i].features) predictions[i] = model.Predict(*queries[i].features, k);
        else predictions[i].failure = queries[i].failure;
    }
    return predictions;
}

void UseSignalLayout(SimulationCohort & cohort, unsigned layout, bool robust)
{
    cohort.data.research = SignalFeatureRows(cohort.estimated, kSignalLayouts.at(layout), robust);
}

void SimulationStudy(const fs::path & saved, const fs::path & output, int jobs, const fs::path & extra)
{
    std::map<std::string, SimulationCohort> cohorts;
    LoadSimulation(saved, cohorts);
    if (!extra.empty()) LoadSimulation(extra, cohorts);
    auto groups = Output(output / "signal_ratio_group_results.csv");
    auto predictions = Output(output / "signal_ratio_simulation_predictions.csv");
    auto diagnostics = Output(output / "signal_ratio_scaling_diagnostics.jsonl");
    auto recovery = Output(output / "signal_ratio_truth_estimated_comparison.csv");
    auto cross = Output(output / "signal_ratio_cross_condition_results.csv");
    groups << "cohort,representation,transformation,group,method,prior,k,alpha,lambda,targets,complete,eligible,"
        "predicted,ba,end_to_end_ba,macro_f1,accuracy,brier,log_loss,tuning,failure";
    for (const auto e : {"C","N","O","S"})
        for (const auto m : {"support","predicted","correct","assigned","recall","precision","f1"}) groups << ',' << e << '_' << m;
    groups << '\n';
    predictions << "cohort,representation,transformation,group,method,prior,source,serial,element,prediction,"
        "complete,failure,p_C,p_N,p_O,p_S\n";
    recovery << "condition,run_key,serial,truth_charge_to_amplitude,estimated_charge_to_amplitude,"
        "truth_relative_width,estimated_relative_width,truth_width,estimated_width\n";
    cross << "training_condition,test_condition,representation,transformation,group,k,target,predicted,ba,end_to_end_ba\n";
    const std::vector classes{Element::CARBON,Element::NITROGEN,Element::OXYGEN,Element::SULFUR};
    for (auto & [name, cohort] : cohorts)
    {
        const auto folder = output / name;
        fs::create_directories(folder);
        WriteAudit(folder, cohort.data, cohort.scopes);
        for (std::size_t i = 0; i < cohort.data.samples.size(); ++i)
        {
            const auto & item = cohort.data.samples[i];
            const auto & t = cohort.truth[i];
            const auto & e = cohort.estimated[i];
            const auto width = [](const auto & r) -> std::optional<double> {
                return r.point ? std::optional{r.point->width} : std::nullopt;
            };
            recovery << name << ',' << cohort.data.sources[item.source_index].model_key << ',' << item.local_features.serial_id;
            for (const auto v : {t.charge_to_amplitude.value,e.charge_to_amplitude.value,
                t.relative_width.value,e.relative_width.value,width(t),width(e)})
            {
                recovery << ',';
                Value(recovery, v);
            }
            recovery << '\n';
        }
        auto truth = cohort.data;
        truth.population = ClassificationDataset::Population::ReferenceFeatures;
        for (const bool robust : {false,true})
        {
            for (unsigned i = 0; i < kSignalLayouts.size(); ++i)
            {
                UseSignalLayout(cohort, i, robust);
                const auto rep = "X" + std::to_string(i);
                Evaluate(groups, predictions, diagnostics, cohort.data, name, rep, robust, classes, FeatureRepresentation::F3, jobs);
                if (cohort.truth.front().point)
                {
                    truth.research = SignalFeatureRows(cohort.truth, kSignalLayouts[i], robust);
                    Evaluate(groups, predictions, diagnostics, truth, name + "/truth", rep, robust, classes, FeatureRepresentation::F3, jobs);
                }
            }
            cohort.data.research.reset();
            for (const auto rep : {FeatureRepresentation::F4,FeatureRepresentation::F5})
                Evaluate(groups, predictions, diagnostics, cohort.data, name, RepresentationName(rep), robust, classes, rep, jobs);
        }
    }
    for (auto & [name, test] : cohorts)
    {
        const std::string baseline = name.starts_with("neutral-normalized") ? "neutral-normalized" :
            name.starts_with("neutral-") ? "U-neutral" : name.starts_with("width-") ? "E3-width" :
            name.starts_with("E6-normalized") ? "E6-normalized" : "M1";
        if (!cohorts.contains(baseline) || name == "M0" || name == "M2" || name == "U-core-tail") continue;
        auto & train = cohorts.at(baseline);
        for (const bool robust : {false,true})
        for (unsigned i = 0; i <= kSignalLayouts.size(); ++i)
        {
            const auto comparison = i == kSignalLayouts.size();
            const auto rep = comparison ? FeatureRepresentation::F5 : FeatureRepresentation::F3;
            const auto policy = comparison && robust ? TransformationPolicy::T2 : TransformationPolicy::T0;
            for (auto * item : {&train, &test})
            {
                if (comparison) item->data.research.reset(); else UseSignalLayout(*item, i, robust);
            }
            const auto select = EvaluateClassification(train.data, classes, jobs, false, rep, nullptr, policy);
            const auto held_out = BuildIndependentGroups(test.data);
            for (const auto & fold : select.results)
            {
                if (fold.method != Classifier::Knn) continue;
                const auto & group = select.groups[fold.group].id;
                const auto & targets = std::ranges::find(held_out, group, &IndependentGroup::id)->samples;
                const auto fit = PrepareFoldTraining(train.data, select.folds[fold.group].outer.training, classes, rep, policy);
                const auto values = PredictKnn(test.data, targets, fit, fold.k, jobs);
                const auto metrics = ComputeClassificationMetrics(EvaluationObservations(test.data, classes, targets, values), classes.size());
                cross << baseline << ',' << name << ',' << (comparison ? "F5" : "X" + std::to_string(i)) << ','
                    << (comparison ? TransformationName(policy) : robust ? "R1" : "R0") << ',' << group << ','
                    << fold.k << ',' << metrics.target << ',' << metrics.predicted << ',';
                Value(cross, metrics.balanced_accuracy); cross << ',';
                Value(cross, metrics.end_to_end_balanced_accuracy); cross << '\n';
            }
        }
    }
}

} // namespace

int main(int argc, char ** argv)
{
    try
    {
        if (argc < 5 || argc > 7)
            throw std::invalid_argument("Usage: classification_signal_representation INPUT OUTPUT JOBS REVISION "
                "[--audit-only | --simulation [EXTRA_SIMULATIONS]]");
        int jobs{};
        const std::string_view count(argv[3]);
        const auto [end, error] = std::from_chars(count.begin(), count.end(), jobs);
        if (error != std::errc{} || end != count.end() || jobs < 1 || jobs > 4)
            throw std::invalid_argument("JOBS must be between one and four.");
        Eigen::setNbThreads(1);
        fs::create_directories(argv[2]);
        const std::string_view mode = argc >= 6 ? argv[5] : "";
        if (mode == "--simulation")
            SimulationStudy(argv[1], argv[2], jobs, argc == 7 ? fs::path(argv[6]) : fs::path{});
        else if (argc == 5 || (argc == 6 && mode == "--audit-only"))
            RealStudy(argv[1], argv[2], jobs, argv[4], argc == 6);
        else throw std::invalid_argument("Invalid study mode.");
    }
    catch (const std::exception & error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

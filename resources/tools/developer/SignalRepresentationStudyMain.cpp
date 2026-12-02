#include "BoundedJointResponseStudy.hpp"
#include "DerivedSignalStudy.hpp"
#include "GeometrySignalStudy.hpp"
#include "GeometryStudy.hpp"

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
    bool robust, std::vector<Element> classes, FeatureRepresentation baseline, int jobs,
    const ClassificationDesign * design = nullptr)
{
    const auto policy = robust && (!data.research || name.starts_with("F")) ?
        TransformationPolicy::T2 : TransformationPolicy::T0;
    const auto evaluation = EvaluateClassification(data, std::move(classes), jobs, true, baseline, design, policy);
    const auto transform = name.starts_with("X") ? (robust ? "R1" : "R0") :
        name.starts_with("Y") || name.starts_with("N") ? (robust ? "R1-compatible" : "R0") : TransformationName(policy);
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
            json::object column{{"feature",data.research ? data.research->names[i] : kLocalFittingFeatureNames[i]},
                {"active",col.active},{"exponent",col.exponent},{"median_lower_scaled",static_cast<double>(col.lower)},
                {"median_upper_scaled",static_cast<double>(col.upper)},{"denominator",denominator},
                {"zero_mad_fallback",col.zero_mad_fallback},{"operation",NonlinearFunctionName(transform_col.function)},
                {"transform_scale",json::value_from(transform_col.scale)}};
            if (data.research && !data.research->perturbations.empty())
            {
                const auto units = [&](std::optional<long double> scaled) {
                    return scaled ? json::value(static_cast<double>(std::scalbn(*scaled, col.exponent))) : json::value{};
                };
                column["perturbation_scale"] = units(col.perturbation_scale);
                column["s0_denominator"] = units(col.denominator_before_floor.value_or(col.denominator));
                column["floor_activated"] = col.denominator_before_floor && col.denominator > *col.denominator_before_floor;
            }
            columns.push_back(std::move(column));
        }
        diagnostics << json::serialize(json::object{{"cohort",cohort},{"representation",name},{"transformation",transform},
            {"outer",evaluation.groups[state.outer].id},{"inner",state.inner ? json::value(evaluation.groups[*state.inner].id) : json::value{}},
            {"training_rows",state.training_rows},{"failure",state.failure},{"columns",std::move(columns)}}) << '\n';
    }
    std::cout << cohort << ' ' << name << ' ' << transform << ' ' << evaluation.timings.total_seconds << " s\n" << std::flush;
}

void CheckApoferritinSource(const ModelObject & model, const json::array & ledger, std::set<std::string> & seen)
{
    const auto pdb = model.GetPdbID();
    constexpr std::array allowed{"8RQB", "7A6A", "6Z6U", "7A6B", "6Z9E", "6Z9F", "7KOD", "7VD8"};
    if (std::ranges::find(allowed, pdb) == allowed.end() || !seen.insert(pdb).second)
        throw std::invalid_argument("Training Model is outside the fixed apoferritin allowlist or repeated: " + pdb);
    const auto entry = std::ranges::find_if(ledger, [&](const auto & row) {
        return row.as_object().at("pdb").as_string() == pdb;
    });
    if (entry == ledger.end()) throw std::invalid_argument("Missing apoferritin audit entry: " + pdb);
    const auto & row = entry->as_object();
    const auto & joint = model.GetAnalysisView().GetJointResult();
    const double resolution = model.GetResolution();
    std::set<std::string> chains;
    for (const auto * atom : model.GetSelectedAtoms()) chains.insert(atom->GetChainID());
    if (row.at("admission").as_string() != "in-scope" || !joint || joint->metadata.simulation ||
        !(resolution > 0. && resolution < 2.) || resolution != row.at("resolution_angstrom").to_number<double>() ||
        row.at("emdb").as_string() != model.GetEmdID() ||
        chains != json::value_to<std::set<std::string>>(row.at("chains")) ||
        joint->metadata.model_sha256 != json::value_to<std::string>(row.at("model_sha256")) ||
        joint->metadata.map_sha256 != json::value_to<std::string>(row.at("map_sha256")))
        throw std::invalid_argument("Model, Map, resolution or selection disagrees with audited apoferritin source: " + pdb);
}

void WriteApoferritinFolds(const fs::path & output, const ClassificationDataset & data,
    const ClassificationDesign & design)
{
    auto groups = json::array{};
    auto outer = json::array{};
    auto support = Output(output / "apoferritin_class_support.csv");
    support << "outer,inner,training_rows,available_C,available_N,available_O,available_S\n";
    const auto write_support = [&](const GroupedFold & fold, std::string_view outer_id, std::string_view inner_id)
    {
        std::array<std::size_t, 4> counts{};
        constexpr std::array classes{Element::CARBON, Element::NITROGEN, Element::OXYGEN, Element::SULFUR};
        for (const auto index : fold.training)
            if (const auto label = ClassIndex(classes, data.samples[index].element);
                label && EligibleFeatures(data, index)) ++counts[*label];
        support << outer_id << ',' << inner_id << ',' << fold.training.size();
        for (const auto count : counts) support << ',' << count;
        support << '\n';
    };
    for (const auto & group : design.groups)
    {
        json::array sources;
        for (const auto i : group.sources) sources.emplace_back(data.sources[i].model_key);
        groups.push_back(json::object{{"experimental_group",group.id},{"sources",std::move(sources)},
            {"targets",group.samples.size()}});
    }
    for (const auto & fold : design.folds)
    {
        const auto & id = design.groups[fold.outer.held_out_group].id;
        write_support(fold.outer, id, "");
        json::array inner;
        for (const auto & selection : fold.inner)
        {
            const auto & inner_id = design.groups[selection.held_out_group].id;
            inner.emplace_back(inner_id);
            write_support(selection, id, inner_id);
        }
        outer.push_back(json::object{{"held_out",id},{"inner_held_out",std::move(inner)}});
    }
    Output(output / "apoferritin_fold_manifest.json") << json::serialize(json::object{
        {"biological_family","apoferritin"},{"manifest_sha256",data.manifest_sha256},
        {"selection_metric","experimental-group-average-end-to-end-BA"},
        {"groups",std::move(groups)},{"outer_folds",std::move(outer)}}) << '\n';
}

auto WriteParameterAudit(const fs::path & output, const ClassificationDataset & data,
    std::span<const RunScope> scopes, std::span<const DerivedSignalRecord> records)
{
    auto medians = Output(output / "global_joint_signal_medians.csv");
    medians << "source,parent,run,output,buffer,fixed_halo,population,zero_A,invalid,median_A,median_tau,calibration_q50\n";
    std::vector<JointParameterScale> scales;
    for (std::size_t i = 0; i < scopes.size(); ++i)
    {
        const auto & run = scopes[i].signal;
        const auto & source = data.sources[i];
        const auto & scale = scales.emplace_back(ExtractJointParameterScale(run));
        medians << source.model_key << ',' << source.validation_group << ',' << run.run_id << ',' << run.outputs << ','
            << run.buffers << ',' << run.fixed_halos << ',' << run.points.size() << ',' << scale.zero_amplitude << ',' << scale.invalid;
        for (const auto value : {scale.amplitude, run.median, run.calibration_q50})
        {
            medians << ',';
            Value(medians, value);
        }
        medians << '\n';
    }

    auto audit = Output(output / "relative_signal_feature_availability.csv");
    audit << "source,parent,run,serial,element,R_A,R_tau,R_Cg,A_status,tau_status,C_status\n";
    std::vector<RelativeParameters> values;
    for (std::size_t i = 0; i < data.samples.size(); ++i)
    {
        const auto & sample = data.samples[i];
        const auto & source = data.sources[sample.source_index];
        const auto & run = scopes[sample.source_index].signal;
        const auto & row = values.emplace_back(RelativeJointParameters(run, scales[sample.source_index], records[i]));
        audit << source.model_key << ',' << source.validation_group << ',' << run.run_id << ','
            << sample.local_features.serial_id << ',' << Label(sample.element);
        for (const auto & part : {row.amplitude, row.width, row.charge})
        {
            audit << ',';
            Value(audit, part.value);
        }
        for (const auto & part : {row.amplitude, row.width, row.charge}) audit << ',' << RatioStatusName(part.status);
        audit << '\n';
    }
    return values;
}

using ResponseRows = std::vector<std::array<Ratio, 3>>;

ResponseRows WriteResponseAudit(const fs::path & output, const ClassificationDataset & data,
    std::span<const RunScope> scopes)
{
    auto medians = Output(output / "global_joint_response_medians.csv");
    medians << "source,run,population,zero_M,unavailable,median_M\n";
    std::vector<JointResponseScale> scales;
    for (std::size_t i = 0; i < scopes.size(); ++i)
    {
        const auto & run = scopes[i].signal;
        const auto & scale = scales.emplace_back(ExtractJointResponseScale(run));
        medians << data.sources[i].model_key << ',' << run.run_id << ',' << scale.responses.size() << ','
            << scale.zero_magnitude << ',' << scale.unavailable_magnitude << ',';
        Value(medians, scale.integrated_magnitude);
        medians << '\n';
    }
    auto audit = Output(output / "bounded_joint_response_features.csv");
    audit << "source,parent,run,serial,element,B_center,B_integral,R_M,M,center_status,integral_status,M_ratio_status\n";
    ResponseRows values;
    for (const auto & sample : data.samples)
    {
        const auto & source = data.sources[sample.source_index];
        const auto & run = scopes[sample.source_index].signal;
        const auto & scale = scales[sample.source_index];
        const auto serial = sample.local_features.serial_id;
        const auto found = scale.responses.find(serial);
        const auto response = found == scale.responses.end() ? BoundedJointResponse{} : found->second;
        const auto & row = values.emplace_back(std::array{response.center_fraction, response.integral_fraction,
            RelativeIntegratedMagnitude(response, scale)});
        audit << source.model_key << ',' << source.validation_group << ',' << run.run_id << ',' << serial
            << ',' << Label(sample.element);
        for (const auto & part : row)
        {
            audit << ',';
            Value(audit, part.value);
        }
        audit << ',';
        Value(audit, response.integrated_magnitude.value);
        for (const auto & part : row) audit << ',' << RatioStatusName(part.status);
        audit << '\n';
    }
    return values;
}

ClassificationDataset::ResearchFeatures ParameterRows(std::span<const RelativeParameters> values,
    std::span<const std::size_t> indices, bool robust, std::span<const std::array<Ratio, 3>> response = {})
{
    constexpr std::array<std::string_view, 6> names{"relative amplitude", "relative width", "global-scale normalized charge",
        "bounded center charge fraction", "bounded integral charge fraction", "relative integrated strength"};
    ClassificationDataset::ResearchFeatures result;
    for (const auto j : indices)
    {
        if (robust && (j == 0 || j == 2 || j == 5)) result.asinh_columns.set(result.names.size());
        result.names.push_back(names[j]);
    }
    for (std::size_t i = 0; i < values.size(); ++i)
    {
        const auto & row = values[i];
        const auto bounded = response.empty() ? std::array<Ratio, 3>{} : response[i];
        const std::array features{row.amplitude.value, row.width.value, row.charge.value,
            bounded[0].value, bounded[1].value, bounded[2].value};
        auto & stored = result.rows.emplace_back();
        if (!std::ranges::all_of(indices, [&](auto j) { return features[j].has_value(); })) continue;
        FeatureVector raw{};
        for (std::size_t j = 0; j < indices.size(); ++j) raw[j] = *features[indices[j]];
        stored = raw;
    }
    return result;
}

constexpr std::array<std::size_t, 3> kY2{0, 1, 2}, kY3{0, 1, 3}, kY4{0, 1, 4}, kY5{5, 1, 4};

ClassificationDataset::ResearchFeatures StudyRows(const ClassificationDataset & data,
    std::span<const DerivedSignalRecord> records, std::span<const RelativeParameters> relative,
    std::span<const std::array<Ratio, 3>> response, std::string_view name, bool robust)
{
    if (name == "Y2") return ParameterRows(relative, kY2, robust, response);
    if (name == "Y5") return ParameterRows(relative, kY5, robust, response);
    if (name == "Y1" || name == "X3")
        return SignalFeatureRows(records, kSignalLayouts[name == "Y1" ? 4 : 3], robust);
    const auto rep = name == "Y0" ? FeatureRepresentation::F3 :
        kFeatureRepresentations.at(static_cast<std::size_t>(name.at(1) - '1'));
    const auto columns = FeatureIndices(rep);
    ClassificationDataset::ResearchFeatures result;
    for (const auto i : columns)
    {
        if (robust && i >= 4) result.asinh_columns.set(result.names.size());
        result.names.push_back(kLocalFittingFeatureNames[i]);
    }
    for (const auto & sample : data.samples)
    {
        auto & entry = result.rows.emplace_back();
        if (!sample.HasCompleteFeatures()) continue;
        FeatureVector row{};
        for (std::size_t j = 0; j < columns.size(); ++j) row[j] = sample.local_features.features[columns[j]];
        entry = row;
    }
    return result;
}

void EvaluatePerturbationScaling(const fs::path & manifest, const fs::path & output,
    ClassificationDataset & data, std::span<const RunScope> scopes, std::span<const DerivedSignalRecord> records,
    const ClassificationDesign & design, std::ostream & results, std::ostream & predictions, std::ostream & diagnostics,
    const std::vector<Element> & classes, int jobs)
{
    std::ifstream input(manifest);
    const auto provenance = json::parse(input).as_object().at("perturbations").as_array();
    std::vector<RunScope> shifted_scopes;
    auto shifted = LoadClassificationDataset(manifest.parent_path() / "classification_dataset_manifest.json",
        [&](const ModelObject & model, std::size_t) {
        shifted_scopes.push_back(CaptureRun(model));
    });
    std::map<std::pair<std::string, int>, std::size_t> shifted_sites;
    for (std::size_t i = 0; i < shifted.sources.size(); ++i)
    {
        const auto & source = shifted.sources[i];
        const auto record = std::ranges::find_if(provenance, [&](const auto & row) {
            return row.as_object().at("key").as_string() == source.model_key;
        });
        if (record == provenance.end() || !source.metadata)
            throw std::invalid_argument("Missing training perturbation provenance");
        const auto & replay = record->as_object();
        const auto clean = std::ranges::find_if(data.sources, [&](const auto & entry) {
            return entry.metadata && entry.metadata->map_sha256 == source.metadata->map_sha256 &&
                entry.metadata->model_sha256 == json::value_to<std::string>(replay.at("original_model_sha256")) &&
                entry.validation_group == source.validation_group;
        });
        if (clean == data.sources.end() || replay.at("sigma").to_number<double>() != .025 ||
            replay.at("seed").to_number<int>() != 20261201 ||
            scopes[static_cast<std::size_t>(clean - data.sources.begin())].chains != shifted_scopes[i].chains)
            throw std::invalid_argument("Perturbation source does not match a training Model/Map and selected chains");
    }
    for (std::size_t i = 0; i < shifted.samples.size(); ++i)
    {
        const auto & sample = shifted.samples[i];
        const auto & hash = *shifted.sources[sample.source_index].metadata->map_sha256;
        if (!shifted_sites.emplace(std::pair{hash, sample.local_features.serial_id}, i).second)
            throw std::invalid_argument("Repeated paired perturbation target");
    }
    const auto folder = output / "reference-audit";
    fs::create_directories(folder);
    const auto shifted_records = WriteAudit(folder, shifted, shifted_scopes);
    const auto shifted_parameters = WriteParameterAudit(folder, shifted, shifted_scopes, shifted_records);
    const auto shifted_responses = WriteResponseAudit(folder, shifted, shifted_scopes);
    const auto relative = WriteParameterAudit(output, data, scopes, records);
    const auto response = WriteResponseAudit(output, data, scopes);
    for (const auto rep : {"Y0", "Y1", "Y2", "Y5", "F5", "X3"})
        for (const auto robust : {false, true})
        {
            data.research = StudyRows(data, records, relative, response, rep, robust);
            shifted.research = StudyRows(shifted, shifted_records, shifted_parameters, shifted_responses, rep, robust);
            auto & paired = data.research->perturbations;
            paired.resize(data.samples.size());
            for (std::size_t i = 0; i < data.samples.size(); ++i)
            {
                const auto & sample = data.samples[i];
                const auto & source = data.sources[sample.source_index];
                const auto found = shifted_sites.find({*source.metadata->map_sha256, sample.local_features.serial_id});
                if (found != shifted_sites.end() && EligibleFeatures(shifted, found->second))
                    paired[i] = shifted.research->rows[found->second];
            }
            Evaluate(results, predictions, diagnostics, data, "CNO", rep, robust,
                {classes.begin(), classes.end() - 1}, FeatureRepresentation::F3, jobs, &design);
            Evaluate(results, predictions, diagnostics, data, "CNOS", rep, robust,
                classes, FeatureRepresentation::F3, jobs, &design);
        }
}

void RealStudy(const fs::path & manifest, const fs::path & output, int jobs, std::string_view revision, bool audit_only,
    const fs::path & apoferritin_audit = {}, std::string_view study_mode = {},
    const fs::path & perturbations = {})
{
    const bool apoferritin = !apoferritin_audit.empty();
    json::array ledger;
    std::set<std::string> seen;
    std::vector<std::string> parents;
    if (apoferritin)
    {
        std::ifstream input(apoferritin_audit);
        ledger = json::parse(input).as_object().at("sources").as_array();
    }
    std::vector<RunScope> scopes;
    auto data = LoadClassificationDataset(manifest, [&](const ModelObject & model, std::size_t) {
        if (apoferritin)
        {
            CheckApoferritinSource(model, ledger, seen);
            for (const auto & entry : ledger)
                if (entry.as_object().at("pdb").as_string() == model.GetPdbID())
                    parents.emplace_back(entry.as_object().at("parent").as_string());
        }
        scopes.push_back(CaptureRun(model));
    });
    ClassificationDesign design;
    if (apoferritin)
    {
        for (std::size_t i = 0; i < data.sources.size(); ++i)
        {
            if (data.sources[i].validation_group != parents.at(i))
                throw std::invalid_argument("Experimental group disagrees with the audited parent");
        }
        design.groups = BuildIndependentGroups(data);
        design.folds = BuildGroupedFolds(design.groups);
        const auto qualified_groups = std::ranges::count_if(design.groups, [&](const auto & group) {
            return std::ranges::any_of(group.sources, [&](auto i) { return scopes[i].signal.complete; });
        });
        if (qualified_groups < 3)
            for (auto & fold : design.folds) fold.inner.clear();
        design.end_to_end_selection = true;
        WriteApoferritinFolds(output, data, design);
    }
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
    const auto * grouping = apoferritin ? &design : nullptr;
    std::vector classes{Element::CARBON, Element::NITROGEN, Element::OXYGEN, Element::SULFUR};
    if (!perturbations.empty())
    {
        EvaluatePerturbationScaling(perturbations, output, data, scopes, records, design,
            results, predictions, diagnostics, classes, jobs);
        return;
    }
    for (bool robust : {false, true})
    {
        if (study_mode == "--apoferritin-relative" || study_mode == "--apoferritin-bounded") break;
        for (std::size_t i = 0; i < kSignalLayouts.size(); ++i)
        {
            if (i == 0) data.research.reset();
            else data.research = SignalFeatureRows(records, kSignalLayouts[i], robust);
            const auto name = "X" + std::to_string(i);
            Evaluate(results, predictions, diagnostics, data, "CNO", name, robust,
                {classes.begin(), classes.end() - 1}, FeatureRepresentation::F3, jobs, grouping);
            Evaluate(results, predictions, diagnostics, data, "CNOS", name, robust, classes,
                FeatureRepresentation::F3, jobs, grouping);
        }
        data.research.reset();
        for (const auto baseline : kFeatureRepresentations)
        {
            if ((!apoferritin && baseline != FeatureRepresentation::F4 && baseline != FeatureRepresentation::F5) ||
                (apoferritin && robust && (baseline == FeatureRepresentation::F1 || baseline == FeatureRepresentation::F2)))
                continue;
            Evaluate(results, predictions, diagnostics, data, "CNO", RepresentationName(baseline), robust,
                {classes.begin(), classes.end() - 1}, baseline, jobs, grouping);
            Evaluate(results, predictions, diagnostics, data, "CNOS", RepresentationName(baseline), robust, classes,
                baseline, jobs, grouping);
        }
    }
    if (study_mode == "--apoferritin-relative" || study_mode == "--apoferritin-bounded")
    {
        const auto relative = WriteParameterAudit(output, data, scopes, records);
        const auto evaluate = [&](std::string_view name, bool robust) {
            Evaluate(results, predictions, diagnostics, data, "CNO", name, robust,
                {classes.begin(), classes.end() - 1}, FeatureRepresentation::F3, jobs, grouping);
            Evaluate(results, predictions, diagnostics, data, "CNOS", name, robust,
                classes, FeatureRepresentation::F3, jobs, grouping);
        };
        constexpr std::array<std::size_t, 1> n1{0}, n2{2}, n3{3}, n4{4}, n5{5};
        using Layout = std::pair<std::string_view, std::span<const std::size_t>>;
        if (study_mode == "--apoferritin-relative")
        {
            const std::array<Layout, 3> layouts{{{"Y2", kY2}, {"N1", n1}, {"N2", n2}}};
            for (const auto & [name, layout] : layouts)
                for (const auto robust : {false, true})
                {
                    data.research = ParameterRows(relative, layout, robust);
                    evaluate(name, robust);
                }
        }
        else
        {
            const auto response = WriteResponseAudit(output, data, scopes);
            const std::array<Layout, 6> layouts{{{"Y3", kY3}, {"Y4", kY4}, {"Y5", kY5},
                {"N3", n3}, {"N4", n4}, {"N5", n5}}};
            for (const auto robust : {false, true})
            {
                data.research.reset();
                evaluate("Y0", robust);
                data.research = SignalFeatureRows(records, kSignalLayouts[4], robust);
                evaluate("Y1", robust);
                for (const auto & [name, layout] : layouts)
                {
                    data.research = ParameterRows(relative, layout, robust, response);
                    evaluate(name, robust);
                }
            }
        }
    }
}

struct SimulationCohort
{
    ClassificationDataset data;
    std::vector<RunScope> scopes;
    std::vector<DerivedSignalRecord> estimated, truth, common_truth;
    ClassificationDataset::ResearchFeatures geometry;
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
        const auto geometry = ComputeGeometry(CaptureGeometry(*model));
        cohort.geometry.names = {kLocalFittingFeatureNames[0], kLocalFittingFeatureNames[1]};
        JointSignalRun reference;
        std::optional<double> common_median;
        if (truth.contains(key))
        {
            reference.points = truth.at(key);
            if (reference.points.size() != samples.size()) throw std::runtime_error("Incomplete generated truth population.");
            std::vector<double> widths;
            for (const auto & [id, p] : reference.points) widths.push_back(p.width);
            reference.median = AcceptedWidthMedian(std::move(widths));
            widths.clear();
            for (const auto & [id, p] : reference.points)
                if (scope.signal.points.contains(id)) widths.push_back(p.width);
            common_median = AcceptedWidthMedian(std::move(widths));
        }
        for (auto & sample : samples)
        {
            const auto id = sample.local_features.serial_id;
            if (sample.element != Element::CARBON) throw std::runtime_error("Expected blinded simulation model.");
            sample.element = labels.at({key, id});
            cohort.truth.push_back(ExtractDerivedSignal(reference, id));
            const auto & estimated = cohort.estimated.emplace_back(ExtractDerivedSignal(scope.signal, id));
            auto & common = cohort.common_truth.emplace_back(estimated.point ? cohort.truth.back() : DerivedSignalRecord{});
            if (common.point && common_median) common.relative_width = SignalRatio(common.point->width, *common_median);
            const auto & g = geometry.at(id).geometry;
            cohort.geometry.rows.push_back(std::isfinite(g.sum) && std::isfinite(g.distance) ?
                std::optional{FeatureVector{g.sum,g.distance}} : std::nullopt);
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

void ApoferritinSimulationStudy(const fs::path & saved, const fs::path & output, int jobs, const fs::path & extra,
    const fs::path & reference_path = {})
{
    std::map<std::string, SimulationCohort> cohorts;
    LoadSimulation(saved, cohorts);
    if (!extra.empty()) LoadSimulation(extra, cohorts);
    auto within = Output(output / "signal_representation_group_results.csv");
    auto predictions = Output(output / "signal_representation_predictions.csv");
    auto states = Output(output / "derived_signal_scaling_diagnostics.jsonl");
    auto cross = Output(output / "signal_ratio_cross_condition_results.csv");
    within << "cohort,representation,transformation,group,method,prior,k,alpha,lambda,targets,complete,eligible,"
        "predicted,ba,end_to_end_ba,macro_f1,accuracy,brier,log_loss,tuning,failure";
    for (const auto label : {"C","N","O","S"})
        for (const auto suffix : {"support","predicted","correct","assigned","recall","precision","f1"})
            within << ',' << label << '_' << suffix;
    within << '\n';
    predictions << "cohort,representation,transformation,group,method,prior,source,serial,element,prediction,"
        "complete,failure,p_C,p_N,p_O,p_S\n";
    cross << "training_condition,test_condition,representation,transformation,held_out,k,targets,predicted,end_to_end_ba\n";
    const std::vector classes{Element::CARBON, Element::NITROGEN, Element::OXYGEN, Element::SULFUR};
    const std::array<std::pair<std::string_view, std::span<const std::size_t>>, 4> layouts{{
        {"Y1", {}}, {"Y2", kY2}, {"Y3", kY3}, {"Y5", kY5}
    }};
    std::map<std::string, SimulationCohort> references;
    if (!reference_path.empty()) LoadSimulation(reference_path, references);
    std::map<std::string, std::vector<RelativeParameters>> parameters;
    std::map<std::string, ResponseRows> responses;
    for (const auto & [name, cohort] : cohorts)
    {
        const auto folder = output / name;
        fs::create_directories(folder);
        WriteAudit(folder, cohort.data, cohort.scopes);
        parameters.emplace(name, WriteParameterAudit(folder, cohort.data, cohort.scopes, cohort.estimated));
        responses.emplace(name, WriteResponseAudit(folder, cohort.data, cohort.scopes));
    }
    const auto reference_dir = output / "paired-reference";
    std::vector<RelativeParameters> ref_parameters;
    ResponseRows ref_responses;
    if (!references.empty())
    {
        fs::create_directories(reference_dir);
        const auto & moved = references.at("P-M1");
        ref_parameters = WriteParameterAudit(reference_dir, moved.data, moved.scopes, moved.estimated);
        ref_responses = WriteResponseAudit(reference_dir, moved.data, moved.scopes);
    }
    for (const auto & [rep, layout] : layouts)
    {
        for (auto & [name, cohort] : cohorts)
        {
            cohort.data.research = layout.empty() ? SignalFeatureRows(cohort.estimated, kSignalLayouts[4], true) :
                ParameterRows(parameters.at(name), layout, true, responses.at(name));
            if (!references.empty() && name == "M1")
            {
                auto & moved = references.at("P-M1");
                moved.data.research = layout.empty() ? SignalFeatureRows(moved.estimated, kSignalLayouts[4], true) :
                    ParameterRows(ref_parameters, layout, true, ref_responses);
                if (cohort.data.samples.size() != moved.data.samples.size())
                    throw std::invalid_argument("Synthetic reference changed the M1 target population");
                auto & aligned = cohort.data.research->perturbations;
                for (std::size_t i = 0; i < cohort.data.samples.size(); ++i)
                {
                    const auto & clean = cohort.data.samples[i];
                    const auto & shifted = moved.data.samples[i];
                    const auto & a = cohort.data.sources[clean.source_index];
                    const auto & b = moved.data.sources[shifted.source_index];
                    if (clean.local_features.serial_id != shifted.local_features.serial_id ||
                        a.metadata->map_sha256 != b.metadata->map_sha256 || a.validation_group != b.validation_group)
                        throw std::invalid_argument("Synthetic reference changed the M1 target identity");
                    aligned.push_back(EligibleFeatures(moved.data, i) ? moved.data.research->rows[i] : std::nullopt);
                }
            }
            Evaluate(within, predictions, states, cohort.data, name, rep, true, classes, FeatureRepresentation::F3, jobs);
        }
        for (const auto & [name, test] : cohorts)
        {
            const std::string baseline = name.starts_with("P-") ? name.substr(2) : name.starts_with("neutral-normalized") ?
                "neutral-normalized" : name.starts_with("neutral-") ? "U-neutral" : name.starts_with("width-") ? "E3-width" :
                name.starts_with("E6-normalized") ? "E6-normalized" : "M1";
            if (name == baseline || name == "M0" || name == "M2" || name == "U-core-tail" ||
                !cohorts.contains(baseline)) continue;
            const auto & train = cohorts.at(baseline).data;
            const auto selection = EvaluateClassification(train, classes, jobs);
            const auto groups = BuildIndependentGroups(test.data);
            for (const auto & fold : selection.results)
            {
                if (fold.method != Classifier::Knn) continue;
                const auto & group = selection.groups[fold.group].id;
                const auto held_out = std::ranges::find(groups, group, &IndependentGroup::id);
                if (held_out == groups.end()) throw std::runtime_error("Missing paired synthetic parent: " + group);
                const auto fit = PrepareFoldTraining(train, selection.folds[fold.group].outer.training, classes);
                const auto predicted = PredictKnn(test.data, held_out->samples, fit, fold.k, jobs);
                const auto observations = EvaluationObservations(test.data, classes, held_out->samples, predicted);
                const auto score = ComputeClassificationMetrics(observations, classes.size());
                cross << baseline << ',' << name << ',' << rep << ",R1-compatible," << group << ',' << fold.k
                    << ',' << score.target << ',' << score.predicted << ',';
                Value(cross, score.end_to_end_balanced_accuracy);
                cross << '\n';
            }
        }
    }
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
    const bool perturbation = cohorts.contains("P-M0");
    if (perturbation)
    {
        std::erase_if(cohorts, [](const auto & cohort) {
            using namespace std::string_view_literals;
            constexpr std::array keep{"M0"sv,"M1"sv,"M2"sv,"U-neutral"sv};
            return !cohort.first.starts_with("P-") && std::ranges::find(keep, cohort.first) == keep.end();
        });
        for (const auto & [name, shifted] : cohorts)
        {
            if (!name.starts_with("P-")) continue;
            const auto & clean = cohorts.at(name.substr(2));
            if (shifted.data.sources.size() != clean.data.sources.size())
                throw std::runtime_error("Perturbation changed the number of simulation runs.");
            for (std::size_t i = 0; i < clean.data.sources.size(); ++i)
                if (clean.data.sources[i].metadata->map_sha256 != shifted.data.sources[i].metadata->map_sha256)
                    throw std::runtime_error("The simulated Map is not fixed.");
        }
    }
    auto groups = Output(output / "signal_ratio_group_results.csv");
    auto predictions = Output(output / "signal_ratio_simulation_predictions.csv");
    auto diagnostics = Output(output / "signal_ratio_scaling_diagnostics.jsonl");
    auto recovery = Output(output / "signal_ratio_truth_estimated_comparison.csv");
    auto cross = Output(output / "signal_ratio_cross_condition_results.csv");
    std::optional<std::ofstream> blocks;
    if (perturbation)
    {
        blocks.emplace(Output(output / "geometry_degraded_classification_results.csv"));
        *blocks << "condition,training_policy,representation,group,method,k,kg,peeling,signal,target,complete,"
            "predicted,end_to_end_ba,signal_gain,corrected,introduced,N_recall,S_recall,selected,"
            "common_target,common_ba,common_geometry_ba,truth_candidate_available,candidate_targets\n";
    }
    groups << "cohort,representation,transformation,group,method,prior,k,alpha,lambda,targets,complete,eligible,"
        "predicted,ba,end_to_end_ba,macro_f1,accuracy,brier,log_loss,tuning,failure";
    for (const auto e : {"C","N","O","S"})
        for (const auto m : {"support","predicted","correct","assigned","recall","precision","f1"}) groups << ',' << e << '_' << m;
    groups << '\n';
    predictions << "cohort,representation,transformation,group,method,prior,source,serial,element,prediction,"
        "complete,failure,p_C,p_N,p_O,p_S\n";
    recovery << "condition,run_key,serial,truth_charge_to_amplitude,estimated_charge_to_amplitude,"
        "truth_relative_width,estimated_relative_width,truth_width,estimated_width,truth_relative_width_common_population\n";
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
                t.relative_width.value,e.relative_width.value,width(t),width(e),cohort.common_truth[i].relative_width.value})
            {
                recovery << ',';
                Value(recovery, v);
            }
            recovery << '\n';
        }
        auto truth = cohort.data;
        truth.population = ClassificationDataset::Population::ReferenceFeatures;
        if (perturbation)
        {
            auto geometry = truth;
            geometry.research = cohort.geometry;
            Evaluate(groups, predictions, diagnostics, geometry, name, "F1", false, classes, FeatureRepresentation::F1, jobs);
            Evaluate(groups, predictions, diagnostics, cohort.data, name, "F2", false, classes, FeatureRepresentation::F2, jobs);
        }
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
                    truth.research = SignalFeatureRows(cohort.common_truth, kSignalLayouts[i], robust);
                    Evaluate(groups, predictions, diagnostics, truth, name + "/truth-common", rep, robust, classes, FeatureRepresentation::F3, jobs);
                }
            }
            cohort.data.research.reset();
            for (const auto rep : {FeatureRepresentation::F4,FeatureRepresentation::F5})
                Evaluate(groups, predictions, diagnostics, cohort.data, name, RepresentationName(rep), robust, classes, rep, jobs);
        }
    }
    for (auto & [name, test] : cohorts)
    {
        if (perturbation && !name.starts_with("P-")) continue;
        const std::string baseline = name.starts_with("P-") ? name.substr(2) : name.starts_with("neutral-normalized") ? "neutral-normalized" :
            name.starts_with("neutral-") ? "U-neutral" : name.starts_with("width-") ? "E3-width" :
            name.starts_with("E6-normalized") ? "E6-normalized" : "M1";
        if (!cohorts.contains(baseline) || name == "M0" || name == "M2" || name == "U-core-tail") continue;
        auto & train = cohorts.at(baseline);
        if (blocks)
        {
            train.data.research.reset();
            test.data.research.reset();
            for (const auto index : {-1,1,2,3,6})
            {
                const std::string rep = index < 0 ? "F5" : "X" + std::to_string(index);
                const auto layout = index < 0 ? std::span<const SignalColumn>{} :
                    std::span<const SignalColumn>{kSignalLayouts[static_cast<std::size_t>(index)]};
                const GeometrySignalCohort clean(train.data, train.geometry, train.estimated, layout);
                const GeometrySignalCohort shifted(test.data, test.geometry, test.estimated, layout);
                EvaluateGeometrySignalBlocks(*blocks, clean, shifted, classes, name, "D1", rep, jobs);
                EvaluateGeometrySignalBlocks(*blocks, shifted, shifted, classes, name, "D2", rep, jobs);
            }
        }
        for (const bool robust : {false,true})
        for (unsigned i = 0; i <= kSignalLayouts.size() + (perturbation ? 1u : 0u); ++i)
        {
            const auto comparison = i == kSignalLayouts.size();
            const auto geometry = i > kSignalLayouts.size();
            if (geometry && robust) continue;
            const auto rep = geometry ? FeatureRepresentation::F1 : comparison ? FeatureRepresentation::F5 : FeatureRepresentation::F3;
            const auto policy = comparison && robust ? TransformationPolicy::T2 : TransformationPolicy::T0;
            for (auto * item : {&train, &test})
            {
                if (geometry)
                {
                    item->data.population = ClassificationDataset::Population::ReferenceFeatures;
                    item->data.research = item->geometry;
                }
                else if (comparison) item->data.research.reset();
                else UseSignalLayout(*item, i, robust);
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
                cross << baseline << ',' << name << ',' << (geometry ? "F1" : comparison ? "F5" : "X" + std::to_string(i)) << ','
                    << (geometry || comparison ? TransformationName(policy) : robust ? "R1" : "R0") << ',' << group << ','
                    << fold.k << ',' << metrics.target << ',' << metrics.predicted << ',';
                Value(cross, metrics.balanced_accuracy); cross << ',';
                Value(cross, metrics.end_to_end_balanced_accuracy); cross << '\n';
            }
            if (geometry) train.data.population = test.data.population = ClassificationDataset::Population::FittedOutputs;
        }
    }
}

SimulationCohort LoadGeometryCohort(const fs::path & manifest)
{
    SimulationCohort cohort;
    std::vector<GeometryRows> geometry;
    cohort.data = LoadClassificationDataset(manifest, [&](const ModelObject & model, std::size_t) {
        cohort.scopes.push_back(CaptureRun(model));
        geometry.push_back(ComputeGeometry(CaptureGeometry(model)));
    });
    std::ranges::sort(cohort.data.samples, {}, [&](const ClassificationSample & sample) {
        const auto & source = cohort.data.sources[sample.source_index];
        return std::tie(source.validation_group, source.map_family, sample.local_features.serial_id);
    });
    cohort.geometry.names = {kLocalFittingFeatureNames[0],kLocalFittingFeatureNames[1]};
    for (const auto & sample : cohort.data.samples)
    {
        const auto id = sample.local_features.serial_id;
        cohort.estimated.push_back(ExtractDerivedSignal(cohort.scopes[sample.source_index].signal, id));
        const auto & rows = geometry[sample.source_index];
        const auto found = rows.find(id);
        auto & values = cohort.geometry.rows.emplace_back();
        if (found != rows.end())
        {
            const auto & g = found->second.geometry;
            if (std::isfinite(g.sum) && std::isfinite(g.distance)) values = FeatureVector{g.sum,g.distance};
        }
    }
    return cohort;
}

void GeometryPairStudy(const fs::path & development, const fs::path & perturbed, const fs::path & output, int jobs)
{
    const auto clean = LoadGeometryCohort(development);
    const auto test = LoadGeometryCohort(perturbed);
    const auto identity = [](const SimulationCohort & cohort) {
        std::set<std::tuple<std::string,std::string,std::string,int,Element>> atoms;
        for (const auto & sample : cohort.data.samples)
        {
            const auto & source = cohort.data.sources[sample.source_index];
            atoms.emplace(source.validation_group, source.map_family, source.metadata->map_sha256.value_or(""),
                sample.local_features.serial_id, sample.element);
        }
        return atoms;
    };
    if (identity(clean) != identity(test))
        throw std::invalid_argument("Geometry pair changed the fixed Map, group or Output identity.");
    if (BuildIndependentGroups(clean.data).size() < 4 || BuildIndependentGroups(test.data).size() < 4)
        throw std::invalid_argument("Real geometry-degraded nested evaluation requires four independent structure groups.");
    auto blocks = Output(output / "geometry_degraded_classification_results.csv");
    blocks << "condition,training_policy,representation,group,method,k,kg,peeling,signal,target,complete,"
        "predicted,end_to_end_ba,signal_gain,corrected,introduced,N_recall,S_recall,selected,"
        "common_target,common_ba,common_geometry_ba,truth_candidate_available,candidate_targets\n";
    constexpr std::array elements{Element::CARBON,Element::NITROGEN,Element::OXYGEN,Element::SULFUR};
    for (const auto index : {-1,1,2,3,6})
    {
        const std::string rep = index < 0 ? "F5" : "X" + std::to_string(index);
        const auto layout = index < 0 ? std::span<const SignalColumn>{} :
            std::span<const SignalColumn>{kSignalLayouts[static_cast<std::size_t>(index)]};
        const GeometrySignalCohort original(clean.data, clean.geometry, clean.estimated, layout);
        const GeometrySignalCohort shifted(test.data, test.geometry, test.estimated, layout);
        for (const auto count : {3u,4u})
        {
            const auto classes = std::span(elements).first(count);
            const auto label = count == 3u ? "CNO" : "CNOS";
            EvaluateGeometrySignalBlocks(blocks, original, shifted, classes, label, "D1", rep, jobs);
            EvaluateGeometrySignalBlocks(blocks, shifted, shifted, classes, label, "D2", rep, jobs);
        }
    }
}

} // namespace

int main(int argc, char ** argv)
{
    try
    {
        if (argc < 5 || argc > 8)
            throw std::invalid_argument("Usage: classification_signal_representation INPUT OUTPUT JOBS REVISION "
                "[--audit-only | --simulation [EXTRA_SIMULATIONS] | --geometry-pair PERTURBED_MANIFEST | "
                "--apoferritin-baseline AUDITED_COHORT | --apoferritin-relative AUDITED_COHORT | "
                "--apoferritin-bounded AUDITED_COHORT | --apoferritin-simulation [EXTRA_SIMULATIONS] | "
                "--apoferritin-scaling AUDITED_COHORT PERTURBATIONS | "
                "--apoferritin-scaling-simulation EXTRA_SIMULATIONS PERTURBATIONS]");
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
        else if (mode == "--apoferritin-scaling-simulation" && argc == 8)
            ApoferritinSimulationStudy(argv[1], argv[2], jobs, argv[6], argv[7]);
        else if (mode == "--apoferritin-simulation" && argc <= 7)
            ApoferritinSimulationStudy(argv[1], argv[2], jobs, argc == 7 ? fs::path(argv[6]) : fs::path{});
        else if (mode == "--geometry-pair" && argc == 7) GeometryPairStudy(argv[1],argv[6],argv[2],jobs);
        else if (mode == "--apoferritin-scaling" && argc == 8)
            RealStudy(argv[1], argv[2], jobs, argv[4], false, argv[6], mode, argv[7]);
        else if ((mode == "--apoferritin-baseline" || mode == "--apoferritin-relative" ||
            mode == "--apoferritin-bounded") && argc == 7)
            RealStudy(argv[1], argv[2], jobs, argv[4], false, argv[6], mode);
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

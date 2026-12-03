#include "BalancedSignalStudy.hpp"
#include "BoundedJointResponseStudy.hpp"
#include "DerivedSignalStudy.hpp"
#include "ElementNeighborhoodStudy.hpp"
#include "FrozenSignalStudy.hpp"
#include "GeometrySignalStudy.hpp"
#include "GeometryStudy.hpp"
#include "GeometryStressStudy.hpp"
#include "MissingnessStudy.hpp"
#include "ObservedSignalStudy.hpp"
#include "core/command/detail/SimulationGeometry.hpp"
#include "utils/domain/FileFingerprint.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/io/ModelMapFileIO.hpp>
#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ChemicalComponentEntry.hpp>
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
#include <sstream>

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
    std::map<int, ObservedTail> observed_tails;
    json::object observation_provenance;
    double extraction_seconds{};
};

RunScope CaptureRun(const ModelObject & model, bool observations = false)
{
    const auto start = Clock::now();
    RunScope scope;
    for (const auto * atom : model.GetSelectedAtoms()) scope.chains.insert(atom->GetChainID());
    const auto & joint = model.GetAnalysisView().GetJointResult();
    if (joint)
    {
        scope.signal = ExtractJointSignal(*joint);
        if (joint->metadata.map_normalization) scope.normalization_divisor = joint->metadata.map_normalization->divisor;
        if (observations)
        {
            const auto & metadata = joint->metadata;
            scope.observation_provenance = {{"definition",kObservedSignalDefinition},{"run",scope.signal.run_id},
                {"model_sha256",json::value_from(metadata.model_sha256)},
                {"map_sha256",json::value_from(metadata.map_sha256)},{"grid",json::value_from(metadata.grid_size)},
                {"origin",json::value_from(metadata.origin)},{"spacing",json::value_from(metadata.grid_spacing)},
                {"normalization_divisor",json::value_from(scope.normalization_divisor)},
                {"peeling_contract",PostFitPeelingContract},{"joint_qualified",scope.signal.complete}};
            if (joint->contributor_reconstruction)
            {
                const auto & reconstruction = *joint->contributor_reconstruction;
                scope.observation_provenance["reconstruction_contract"] = reconstruction.contract;
                scope.observation_provenance["donor_policy"] = reconstruction.donor_policy;
                scope.observation_provenance["replacements"] = reconstruction.replacements.size();
                scope.observation_provenance["qualified_donors"] = reconstruction.qualified_donor_count;
            }
            for (const auto * atom : model.GetSelectedAtoms())
                if (atom->GetElement() != Element::HYDROGEN)
                    scope.observed_tails.emplace(atom->GetSerialID(), ExtractObservedTail(*joint, scope.signal, *atom));
        }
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
    std::vector<std::optional<double>> oracle_tail;
};

std::optional<double> OracleTailFraction(const AtomObject & atom, const std::map<int, AcceptedSignalPoint> & truth,
    const std::map<int, std::array<double, 3>> & positions)
{
    const auto local = AtomLocalPotentialView::For(atom);
    if (!local.IsAvailable() || !local.GetPostFitPeeling() || !local.GetJointStageEstimate().point) return {};
    auto samples = local.GetPostFitPeeling()->samples;
    using rhbm_gem::core::simulation::SupportSquare;
    for (auto & sample : samples)
    {
        // Use the same available original-grid support as the estimated peeling.
        if (!sample.response) continue;
        long double response = sample.observation.map_value;
        for (const auto & [serial, p] : truth)
        {
            if (serial == atom.GetSerialID()) continue;
            const auto distance = SupportSquare(sample.observation.position, positions.at(serial));
            const auto basis = core::joint_component::EvaluateKernel(distance, p.width, 2.5);
            response -= p.amplitude * basis.gaussian + p.charge * basis.charge;
        }
        sample.response = static_cast<double>(response);
    }
    return PairedTailFractions(samples, *local.GetJointStageEstimate().point).observed.value;
}

void LoadSimulation(const fs::path & directory, std::map<std::string, SimulationCohort> & cohorts, bool observations = false,
    std::string_view only_condition = {})
{
    const auto database = directory / "signal.sqlite";
    const DataRepository repository(database, DataRepository::Access::ReadOnly);
    std::ifstream truth_csv(directory / "signal_simulation_truth.csv");
    std::ifstream fingerprints(directory / "signal_run_fingerprints.jsonl");
    std::ifstream recovery(directory / "signal_parameter_recovery.csv");
    if (!truth_csv || !fingerprints || !recovery) throw std::runtime_error("Missing saved simulation evidence.");
    std::map<std::pair<std::string, int>, Element> labels;
    std::map<std::string, std::map<int, AcceptedSignalPoint>> truth;
    std::map<std::string, std::map<int, std::array<double, 3>>> positions;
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
        const auto serial = std::stoi(row.at(4));
        if (!labels.emplace(std::pair{row.at(3), serial},
            ChemicalDataHelper::GetElementFromString(row.at(5))).second)
            throw std::runtime_error("Duplicate simulation truth atom identity.");
        if (observations)
            positions[row.at(3)].emplace(serial, std::array{std::stod(row.at(7)), std::stod(row.at(8)), std::stod(row.at(9))});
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
        if (!only_condition.empty() && name != only_condition) continue;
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
        const auto & scope = cohort.scopes.emplace_back(CaptureRun(*model, observations));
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
            if (observations)
                cohort.oracle_tail.push_back(scope.signal.complete && !reference.points.empty() ?
                    OracleTailFraction(*model->FindAtomPtr(id), reference.points, positions.at(key)) : std::nullopt);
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

SimulationCohort LoadGeometryCohort(const fs::path & manifest, bool observations = false)
{
    SimulationCohort cohort;
    std::vector<GeometryRows> geometry;
    cohort.data = LoadClassificationDataset(manifest, [&](const ModelObject & model, std::size_t) {
        cohort.scopes.push_back(CaptureRun(model, observations));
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

struct TransferCohort
{
    ClassificationDataset data;
    std::vector<RunScope> scopes;
    std::vector<DerivedSignalRecord> records;
    std::vector<RelativeParameters> parameters;
    ResponseRows responses;
    ClassificationDataset::ResearchFeatures geometry;
    std::vector<std::string> tiers;
};

TransferCohort LoadTransferCohort(const fs::path & manifest, const fs::path & ledger_path, const fs::path & output,
    bool training, bool observations = false, bool verify_coordinate_replay = false)
{
    TransferCohort result;
    std::ifstream ledger_input(ledger_path);
    const auto ledger = json::parse(ledger_input).as_object();
    const auto & entries = ledger.at("sources").as_array();
    std::set<std::string> locked;
    for (const auto & entry : entries)
        if (!locked.insert(json::value_to<std::string>(entry.as_object().at("pdb"))).second)
            throw std::invalid_argument("Duplicate source in cohort audit");
    std::set<std::string> seen;
    std::vector<GeometryRows> geometry;
    std::vector<std::string> parents, source_ids;
    const auto capture = [&](const ModelObject & model, std::size_t) {
        const auto pdb = model.GetPdbID();
        const auto entry = std::ranges::find_if(entries, [&](const auto & row) {
            return row.as_object().at("pdb").as_string() == pdb;
        });
        if (entry == entries.end()) throw std::invalid_argument("Missing source audit: " + pdb);
        const auto & row = entry->as_object();
        auto scope = CaptureRun(model, observations);
        if (training)
        {
            CheckApoferritinSource(model, entries, seen);
            parents.push_back(json::value_to<std::string>(row.at("parent")));
        }
        else
        {
            const auto family = json::value_to<std::string>(row.at("family"));
            const auto & joint = model.GetAnalysisView().GetJointResult();
            if (family == "apoferritin" || !seen.insert(pdb).second ||
                row.at("admission").as_string() != "in-scope" ||
                row.at("emdb").as_string() != model.GetEmdID() || !(model.GetResolution() > 0. && model.GetResolution() < 2.) ||
                row.at("resolution_angstrom").to_number<double>() != model.GetResolution() ||
                scope.chains != json::value_to<std::set<std::string>>(row.at("chains")) ||
                !joint || joint->metadata.model_sha256 != json::value_to<std::string>(row.at("model_sha256")) ||
                joint->metadata.map_sha256 != json::value_to<std::string>(row.at("map_sha256")))
                throw std::invalid_argument("External Model/Map and scope disagree with the admission inventory: " + pdb);
            if (verify_coordinate_replay)
            {
                const auto & replay = row.at("replay").as_object();
                const auto & saved = row.at("joint").as_object().at("joint_run");
                if ((saved.is_null() ? !scope.signal.run_id.empty() : saved.as_string() != scope.signal.run_id) ||
                    (replay.contains("run") && replay.at("run") != saved))
                    throw std::invalid_argument("External replay Joint run identity changed: " + pdb);
                const auto path = fs::path(joint->metadata.model_path);
                if (!fs::is_regular_file(path) || FileSha256(path) != replay.at("model_sha256").as_string())
                    throw std::invalid_argument("Persisted external replay Model missing or changed: " + pdb);
            }
            parents.push_back(family);
            result.tiers.push_back(json::value_to<std::string>(row.at("tier")));
        }
        source_ids.push_back(pdb);
        result.scopes.push_back(std::move(scope));
        geometry.push_back(ComputeGeometry(CaptureGeometry(model)));
    };
    bool model_only{};
    if (!training)
    {
        const auto digest = FileSha256(manifest);
        std::ifstream input(manifest);
        const auto dataset = json::parse(input).as_object();
        model_only = dataset.size() == 2 && dataset.at("dataset_version").to_number<int>() == 1 &&
            dataset.at("sources").as_array().empty();
        if (model_only)
        {
            if (digest != FileSha256(manifest)) throw std::invalid_argument("External manifest changed while being read");
            result.data.manifest_sha256 = digest;
        }
    }
    if (!model_only) result.data = LoadClassificationDataset(manifest, capture);
    for (std::size_t i = 0; i < result.data.sources.size(); ++i)
        if (result.data.sources[i].validation_group != parents[i])
            throw std::invalid_argument("Source group disagrees with the audited cohort");
    fs::create_directories(output);
    if (!training)
    {
        auto inventory = Output(output / "external_model_only_targets.csv");
        inventory << "source,serial,element,chain,category\n";
        for (const auto & entry : entries)
        {
            const auto & row = entry.as_object();
            const auto pdb = json::value_to<std::string>(row.at("pdb"));
            const auto * missing = row.if_contains("run_unavailable_reason");
            const bool allowed = row.contains("model_only_geometry_allowed") && row.at("model_only_geometry_allowed").as_bool();
            const bool inventory_only = verify_coordinate_replay && row.at("admission").as_string() == "unavailable" &&
                !row.contains("replay");
            const bool model_only_geometry = row.at("admission").as_string() == "in-scope" && missing &&
                (allowed || missing->as_string().starts_with("Missing persisted Model or Joint result"));
            if (seen.contains(pdb) || (!inventory_only && !model_only_geometry)) continue;
            const auto root = fs::path(json::value_to<std::string>(ledger.at("data_directory")));
            const auto path = root / json::value_to<std::string>(row.at("model"));
            if (!fs::is_regular_file(path)) continue;
            const auto model_hash = json::value_to<std::string>(row.at("model_sha256"));
            if (FileSha256(path) != model_hash)
                throw std::invalid_argument("Model-only external inventory changed fingerprint: " + pdb);
            auto model = ReadModel(path);
            const auto chains = json::value_to<std::set<std::string>>(row.at("chains"));
            model->SelectAtoms([&](const AtomObject & atom) {
                return atom.GetElement() != Element::HYDROGEN && chains.contains(atom.GetChainID());
            });
            const auto family = json::value_to<std::string>(row.at("family"));
            auto scope = CaptureRun(*model);
            if (model->GetPdbID() != pdb || model->GetEmdID() != row.at("emdb").as_string() ||
                model->GetResolution() != row.at("resolution_angstrom").to_number<double>() ||
                !(model->GetResolution() > 0. && model->GetResolution() < 2.) ||
                family == "apoferritin" || scope.chains != chains || chains.empty())
                throw std::invalid_argument("Could not verify the Model-only external scope: " + pdb);
            ClassificationSource source;
            source.database = fs::canonical(path);
            source.model_key = path.stem().string();
            source.validation_group = family;
            source.map_family = json::value_to<std::string>(row.at("emdb"));
            // Input fingerprints supply cohort isolation even when fitting saved no Joint snapshot.
            source.metadata.emplace();
            source.metadata->model_path = path.string();
            source.metadata->model_sha256 = model_hash;
            source.metadata->map_sha256 = json::value_to<std::string>(row.at("map_sha256"));
            for (const auto * atom : model->GetSelectedAtoms())
            {
                const auto * component = model->FindChemicalComponentEntry(atom->GetComponentKey());
                auto type = component ? component->GetComponentType() : "";
                std::ranges::transform(type, type.begin(), [](unsigned char c) { return std::tolower(c); });
                const auto category = atom->GetComponentID() == "HOH" ? "water" :
                    type.find("peptide linking") != std::string::npos ? "protein-polymer" : "ligand-or-other";
                inventory << source.model_key << ',' << atom->GetSerialID() << ',' << Label(atom->GetElement())
                    << ',' << atom->GetChainID() << ',' << category << '\n';
            }
            auto targets = BuildClassificationSamples(*model, source, result.data.sources.size());
            if (targets.empty()) continue;
            std::ranges::move(targets, std::back_inserter(result.data.samples));
            result.data.sources.push_back(std::move(source));
            result.scopes.push_back(std::move(scope));
            result.tiers.push_back(json::value_to<std::string>(row.at("tier")));
            source_ids.push_back(pdb);
            if (inventory_only) geometry.emplace_back();
            else geometry.push_back(ComputeGeometry(CaptureGeometry(*model)));
        }
    }
    if (!training)
    {
        std::vector<std::size_t> targets(source_ids.size());
        for (const auto & sample : result.data.samples) ++targets.at(sample.source_index);
        auto reconciliation = Output(output / "external_inventory_reconciliation.jsonl");
        for (const auto & entry : entries)
        {
            const auto & row = entry.as_object();
            const auto pdb = json::value_to<std::string>(row.at("pdb"));
            const auto found = std::ranges::find(source_ids, pdb);
            const auto index = static_cast<std::size_t>(found - source_ids.begin());
            const bool evaluated = index < targets.size() && targets[index] != 0;
            const auto admission = row.at("admission").as_string();
            json::object outcome{{"pdb",pdb},{"tier",row.at("tier")},{"family",row.at("family")},
                {"admission",admission},{"status",evaluated && admission == "in-scope" ? "Evaluated" :
                    admission == "out-of-scope" ? "Out-of-scope" : "Unavailable"},
                {"audit_sha256",FileSha256(ledger_path)}};
            if (evaluated)
            {
                outcome["model_key"] = result.data.sources[index].model_key;
                outcome["targets"] = targets[index];
                outcome["signal_qualified"] = result.scopes[index].signal.complete;
                outcome["model_only"] = !seen.contains(pdb);
            }
            else if (admission != "out-of-scope")
                outcome["target_inventory_reason"] = "No verified selected Output inventory";
            for (const auto field : {"joint", "run_unavailable_reason", "fitting_diagnostics", "fitting_evidence"})
                if (const auto * value = row.if_contains(field)) outcome[field] = *value;
            reconciliation << json::serialize(outcome) << '\n';
        }
    }
    result.geometry.names = {kLocalFittingFeatureNames[0], kLocalFittingFeatureNames[1]};
    for (const auto & sample : result.data.samples)
    {
        const auto & rows = geometry[sample.source_index];
        const auto found = rows.find(sample.local_features.serial_id);
        auto & features = result.geometry.rows.emplace_back();
        if (found != rows.end())
        {
            const auto & g = found->second.geometry;
            if (std::isfinite(g.sum) && std::isfinite(g.distance)) features = FeatureVector{g.sum, g.distance};
        }
    }
    result.records = WriteAudit(output, result.data, result.scopes);
    result.parameters = WriteParameterAudit(output, result.data, result.scopes, result.records);
    result.responses = WriteResponseAudit(output, result.data, result.scopes);
    return result;
}

ClassificationDataset::ResearchFeatures ObservedRows(const ClassificationDataset &, std::span<const RunScope>,
    const ClassificationDataset::ResearchFeatures &, std::string_view);

bool IsObservedRepresentation(std::string_view rep)
{
    return rep == "YC" || rep == "Y6" || rep == "Y7";
}

ClassificationDataset TransferLayout(const TransferCohort & cohort, std::string_view rep, bool robust)
{
    auto result = cohort.data;
    if (rep == "F1")
    {
        result.research = cohort.geometry;
        result.population = ClassificationDataset::Population::ReferenceFeatures;
    }
    else if (IsObservedRepresentation(rep))
        result.research = ObservedRows(cohort.data, cohort.scopes,
            StudyRows(result, cohort.records, cohort.parameters, cohort.responses, "Y5", robust), rep);
    else
        result.research = StudyRows(result, cohort.records, cohort.parameters, cohort.responses, rep, robust);
    return result;
}

const ObservedTail & TailFor(std::span<const RunScope> scopes, const ClassificationSample & sample)
{
    const auto & tails = scopes[sample.source_index].observed_tails;
    const auto found = tails.find(sample.local_features.serial_id);
    static const ObservedTail missing = [] { ObservedTail row; row.failure = "original-grid-unavailable"; return row; }();
    return found == tails.end() ? missing : found->second;
}

ClassificationDataset::ResearchFeatures ObservedRows(const ClassificationDataset & data, std::span<const RunScope> scopes,
    const ClassificationDataset::ResearchFeatures & y5, std::string_view representation)
{
    if (representation == "Y5") return y5;
    ClassificationDataset::ResearchFeatures rows;
    const auto scalar = representation == "N6" || representation == "N7";
    if (!scalar)
    {
        rows.names = y5.names;
        rows.asinh_columns = y5.asinh_columns;
    }
    rows.names.emplace_back(representation == "YC" ? "matched fitted tail magnitude fraction" :
        representation == "Y6" || representation == "N6" ? "observed peeled tail magnitude fraction" :
        "observed-fitted tail magnitude fraction difference");
    for (std::size_t i = 0; i < data.samples.size(); ++i)
    {
        const auto & tail = TailFor(scopes, data.samples[i]);
        const auto value = representation == "YC" ? tail.fitted.value :
            representation == "Y6" || representation == "N6" ? tail.observed.value : tail.difference.value;
        auto & row = rows.rows.emplace_back();
        if (!value || (!scalar && !y5.rows[i])) continue;
        row = scalar ? FeatureVector{} : *y5.rows[i];
        (*row)[rows.names.size() - 1] = *value;
    }
    return rows;
}

void WriteObservedAudit(std::ostream & audit, std::ostream & provenance, std::string_view condition,
    const ClassificationDataset & data, std::span<const RunScope> scopes)
{
    for (std::size_t i = 0; i < scopes.size(); ++i)
    {
        auto source = scopes[i].observation_provenance;
        source["condition"] = condition;
        source["source"] = data.sources[i].model_key;
        source["observation_origin"] = "persisted production original-grid-v3 post-fit peeling";
        source["support"] = "[0,1] and (1,2] angstrom, paired finite available observations, equal voxel volume";
        source["extraction_seconds"] = scopes[i].extraction_seconds;
        provenance << json::serialize(source) << '\n';
    }
    for (const auto & sample : data.samples)
    {
        const auto & source = data.sources[sample.source_index];
        const auto & scope = scopes[sample.source_index];
        const auto & tail = TailFor(scopes, sample);
        audit << condition << ',' << source.validation_group << ',' << source.model_key << ',' << scope.signal.run_id
            << ',' << sample.local_features.serial_id << ',' << Label(sample.element);
        for (const auto & v : {tail.observed, tail.fitted, tail.difference})
        {
            audit << ',';
            Value(audit, v.value);
            audit << ',' << RatioStatusName(v.status);
        }
        double volume{};
        if (source.metadata)
            volume = std::accumulate(source.metadata->grid_spacing.begin(), source.metadata->grid_spacing.end(), 1.,
                std::multiplies<>{});
        for (std::size_t r = 0; r < 2; ++r)
        {
            audit << ',' << tail.candidates[r] << ',' << tail.available[r] << ',' << volume * static_cast<double>(tail.available[r])
                << ',' << tail.observed_magnitude[r] << ',' << tail.fitted_magnitude[r] << ',';
            if (tail.candidates[r]) audit << static_cast<double>(tail.available[r]) / static_cast<double>(tail.candidates[r]);
        }
        audit << ',' << tail.missing_contributors << ',' << tail.bounded_by_grid << ',' << std::quoted(tail.failure) << '\n';
    }
}

void EvaluateObservedMatrix(std::ostream & results, std::ostream & paired, std::string_view condition,
    const ClassificationDataset & base, const ClassificationDataset::ResearchFeatures & y5,
    std::span<const RunScope> scopes, bool simulation, int jobs)
{
    constexpr std::array elements{Element::CARBON, Element::NITROGEN, Element::OXYGEN, Element::SULFUR};
    for (const auto common : {false, true})
    {
        auto groups = BuildIndependentGroups(base);
        if (common)
            for (auto & group : groups)
                std::erase_if(group.samples, [&](auto i) {
                    return !y5.rows[i] || !TailFor(scopes, base.samples[i]).difference.value;
                });
        const auto folds = BuildGroupedFolds(groups);
        for (const auto count : {3u,4u})
        {
            if (simulation && count != 4) continue;
            const auto classes = std::span(elements).first(count);
            const auto task = count == 3 ? "CNO" : "CNOS";
            using Key = std::tuple<std::size_t, double, std::string_view>;
            std::map<Key, std::vector<ClassificationPrediction>> outcomes;
            for (std::string_view rep : {"Y5", "YC", "Y6", "Y7", "N6", "N7"})
            {
                auto layout = base;
                layout.research = ObservedRows(base, scopes, y5, rep);
                for (const auto & nested : folds)
                {
                    const auto & fold = nested.outer;
                    const auto group = fold.held_out_group;
                    const auto fit = PrepareFoldTraining(layout, fold.training, classes);
                    const auto metric = PackedMetric(fit.scaler, {1.,1.});
                    const auto model = FitBlockKnn(fit, metric);
                    constexpr std::size_t k = 15;
                    const auto queries = model ? PrepareFoldQueries(layout, fold.test, fit.scaler, fit.transformation) :
                        std::vector<FoldQuery>{};
                    const auto neighbors = model ? SearchBlockKnn(*model, metric, queries, k, jobs) : std::vector<KnnNeighbors>{};
                    const auto prior = FitVoteMeasure(layout, fit, false);
                    for (const auto alpha : {0., 1.})
                    {
                        if (simulation && alpha != 0.) continue;
                        auto & predictions = outcomes[{group, alpha, rep}];
                        predictions.resize(fold.test.size());
                        if (model)
                            for (std::size_t i = 0; i < predictions.size(); ++i)
                                predictions[i] = AdjustedDecision(BalanceVotes(*model, neighbors[i], k, prior, false, alpha));
                        const auto score = ComputeClassificationMetrics(
                            EvaluationObservations(layout, classes, fold.test, predictions), count);
                        results << condition << ',' << task << ',' << (common ? "common-qualified" : "end-to-end")
                            << ',' << rep << ',' << groups[group].id << ',' << alpha << ',' << k << ','
                            << score.target << ',' << score.predicted << ',';
                        Value(results, score.end_to_end_balanced_accuracy);
                        for (const auto & e : score.elements)
                        {
                            results << ',' << e.support << ',' << e.true_positive << ',' << e.assigned << ',';
                            Value(results, e.end_to_end_recall); results << ',';
                            Value(results, e.precision);
                        }
                        if (count == 3) results << ",,,,,";
                        results << '\n';
                    }
                }
            }
            for (const auto & [key, values] : outcomes)
            {
                const auto [group, alpha, rep] = key;
                if (rep == "Y5") continue;
                const auto & targets = folds[group].outer.test;
                for (const auto reference : {"Y5", "YC"})
                {
                    if (rep == reference) continue;
                    const auto & baseline = outcomes.at({group, alpha, reference});
                    std::array<CorrectionCounts, 4> changed;
                    for (std::size_t i = 0; i < targets.size(); ++i)
                        if (const auto truth = ClassIndex(classes, base.samples[targets[i]].element))
                            changed[*truth].Add(*truth, baseline[i].predicted_class, values[i].predicted_class);
                    for (std::size_t i = 0; i < count; ++i)
                    {
                        const auto & row = changed[i];
                        paired << condition << ',' << task << ',' << (common ? "common-qualified" : "end-to-end")
                            << ',' << groups[group].id << ',' << alpha << ',' << reference << ',' << rep << ','
                            << Label(classes[i]) << ',' << row.target << ',' << row.corrected << ',' << row.introduced
                            << ',' << row.both_correct << ',' << row.both_incorrect << ',' << row.failures << '\n';
                    }
                }
            }
        }
    }
}

json::object ReadFrozenPolicy(const fs::path & path);
void CheckFrozenTraining(const json::object & frozen, const TransferCohort & train);

void StudyObservedSignal(const fs::path & input, const fs::path & output, int jobs,
    const fs::path & audit_path = {}, const fs::path & frozen_path = {})
{
    auto audit = Output(output / "observed_tail_fraction_features.csv");
    auto provenance = Output(output / "observed_signal_provenance.jsonl");
    auto results = Output(output / (audit_path.empty() ? "observed_signal_simulation_results.csv" :
        "observed_signal_representation_results.csv"));
    auto paired = Output(output / "observed_signal_paired_differences.csv");
    audit << "condition,group,source,run,serial,element,T_obs,obs_status,T_fit,fit_status,delta,delta_status";
    for (const auto region : {"signal", "tail"})
        for (const auto item : {"candidates","available","volume","observed_magnitude","fitted_magnitude","coverage"})
            audit << ',' << region << '_' << item;
    audit << ",missing_contributors,grid_boundary,pair_failure\n";
    results << "condition,task,population,representation,group,alpha,k,targets,predicted,e2e_ba";
    for (const auto label : {"C", "N", "O", "S"})
        for (const auto item : {"support","correct","assigned","recall","precision"}) results << ',' << label << '_' << item;
    results << '\n';
    paired << "condition,task,population,group,alpha,baseline,representation,element,targets,"
        "corrected,introduced,both_correct,both_incorrect,unavailable\n";
    if (!audit_path.empty())
    {
        const auto train = LoadTransferCohort(input, audit_path, output / "training-audit", true, true);
        CheckFrozenTraining(ReadFrozenPolicy(frozen_path), train);
        WriteObservedAudit(audit, provenance, "D-APF", train.data, train.scopes);
        EvaluateObservedMatrix(results, paired, "D-APF", train.data,
            StudyRows(train.data, train.records, train.parameters, train.responses, "Y5", false), train.scopes, false, jobs);
    }
    else
    {
        std::map<std::string, SimulationCohort> cohorts;
        LoadSimulation(input, cohorts, true);
        auto oracle = Output(output / "observed_oracle_peeling.csv");
        oracle << "condition,source,serial,element,estimated_peeled_tail,oracle_peeled_tail,estimated_minus_oracle\n";
        Output(output / "simulation_observation_evidence.json") << json::serialize(json::object{
            {"truth_sha256",FileSha256(input / "signal_simulation_truth.csv")},
            {"parameters_sha256",FileSha256(input / "signal_parameter_recovery.csv")},
            {"fingerprints_sha256",FileSha256(input / "signal_run_fingerprints.jsonl")},
            {"oracle","normalized generator truth, subtract true non-target contributors on the matched available support"}}) << '\n';
        for (const auto & [name, cohort] : cohorts)
        {
            const auto folder = output / name;
            fs::create_directories(folder);
            const auto parameters = WriteParameterAudit(folder, cohort.data, cohort.scopes, cohort.estimated);
            const auto response = WriteResponseAudit(folder, cohort.data, cohort.scopes);
            WriteObservedAudit(audit, provenance, name, cohort.data, cohort.scopes);
            for (std::size_t i = 0; i < cohort.data.samples.size(); ++i)
            {
                const auto & sample = cohort.data.samples[i];
                const auto estimated = TailFor(cohort.scopes, sample).observed.value;
                const auto actual = cohort.oracle_tail[i];
                oracle << name << ',' << cohort.data.sources[sample.source_index].model_key << ','
                    << sample.local_features.serial_id << ',' << Label(sample.element) << ',';
                Value(oracle, estimated); oracle << ',';
                Value(oracle, actual); oracle << ',';
                if (estimated && actual) oracle << *estimated - *actual;
                oracle << '\n';
            }
            EvaluateObservedMatrix(results, paired, name, cohort.data,
                ParameterRows(parameters, kY5, false, response), cohort.scopes, true, jobs);
        }
    }
}

constexpr std::array kStudyElements{Element::CARBON, Element::NITROGEN, Element::OXYGEN, Element::SULFUR};
constexpr std::array<std::size_t, 3> kSameK{3,15,51};

json::object FrozenPreprocessing(const FoldTraining & fit);
json::object ReadFrozenPolicy(const fs::path & path);
void CheckFrozenTraining(const json::object & frozen, const TransferCohort & train);

void CompareSignalAtSameK(const fs::path & manifest, const fs::path & ledger, const fs::path & output,
    const fs::path & frozen_path, std::string_view revision, int jobs)
{
    const auto train = LoadTransferCohort(manifest, ledger, output, true);
    CheckFrozenTraining(ReadFrozenPolicy(frozen_path), train);
    ClassificationDesign design;
    design.groups = BuildIndependentGroups(train.data);
    design.folds = BuildGroupedFolds(design.groups);
    WriteApoferritinFolds(output, train.data, design);
    auto predictions = Output(output / "same_k_predictions.csv");
    predictions << "task,representation,group,source,serial,element,k,eligible,prediction,p_C,p_N,p_O,p_S,"
        "truth_in_candidates,raw_truth_probability,smoothed_truth_probability\n";
    auto neighbors = Output(output / "neighbor_source_distribution.csv");
    neighbors << "task,representation,group,element,k,neighbor_group,neighbor_source,neighbor_element,count\n";
    auto contributions = Output(output / "feature_distance_contributions.csv");
    contributions << "task,representation,group,element,k,column,pairs,squared_distance_sum\n";
    auto preprocessing = Output(output / "same_k_preprocessing.jsonl");
    auto timings = Output(output / "same_k_timings.csv");
    timings << "task,representation,group,fit_query_seconds,search_seconds,voting_diagnostics_seconds\n";
    for (const auto rep : {"Y0", "Y1", "Y2", "Y5"})
    {
        const auto layout = TransferLayout(train, rep, false);
        for (const auto count : {3u,4u})
        {
            const auto classes = std::span(kStudyElements).first(count);
            const auto task = count == 3 ? "CNO" : "CNOS";
            for (const auto & design_fold : design.folds)
            {
                const auto & fold = design_fold.outer;
                const auto & group = design.groups[fold.held_out_group].id;
                const auto start = Clock::now();
                const auto fitted = PrepareFoldTraining(layout, fold.training, classes);
                const auto queries = PrepareFoldQueries(layout, fold.test, fitted.scaler, fitted.transformation);
                const auto metric = PackedMetric(fitted.scaler, {1., 1.});
                const auto model = FitBlockKnn(fitted, metric);
                const auto search_start = Clock::now();
                const auto nearest = model ? SearchBlockKnn(*model, metric, queries, kSameK.back(), jobs) :
                    std::vector<KnnNeighbors>(queries.size());
                const auto vote_start = Clock::now();
                const auto rows = TrainingRowIndex(fitted, train.data.samples.size());
                preprocessing << json::serialize(json::object{{"task",task},{"representation",rep},{"group",group},
                    {"preprocessing",FrozenPreprocessing(fitted)}}) << '\n';
                for (const auto k : kSameK)
                {
                    std::map<std::tuple<std::size_t, std::size_t, std::size_t>, std::size_t> counts;
                    std::array<FeatureVector, 4> distances{};
                    std::array<std::size_t, 4> pairs{};
                    for (std::size_t q = 0; q < queries.size(); ++q)
                    {
                        const auto & query = queries[q];
                        const auto & sample = train.data.samples[query.sample_index];
                        const auto truth = ClassIndex(classes, sample.element);
                        if (!truth) continue;
                        const auto vote = model ? model->Vote(nearest[q], k) : ClassificationPrediction{};
                        predictions << task << ',' << rep << ',' << group << ','
                            << train.data.sources[sample.source_index].model_key << ',' << sample.local_features.serial_id
                            << ',' << Label(sample.element) << ',' << k << ',' << EligibleFeatures(layout, query.sample_index) << ',';
                        if (vote.predicted_class) predictions << Label(classes[*vote.predicted_class]);
                        for (std::size_t c = 0; c < kStudyElements.size(); ++c)
                        {
                            predictions << ',';
                            if (c < vote.probabilities.size()) predictions << vote.probabilities[c];
                        }
                        if (vote.predicted_class)
                        {
                            const auto probability = vote.probabilities[*truth];
                            const auto size = static_cast<double>(k);
                            const auto truth_votes = std::round(probability * size);
                            predictions << ',' << (truth_votes > 0.) << ',' << probability << ','
                                << (truth_votes + .5) / (size + .5 * count) << '\n';
                            for (const auto & neighbor : std::span(nearest[q].rows).first(k))
                            {
                                const auto source = train.data.samples[neighbor.sample_index].source_index;
                                ++counts[{*truth,source,neighbor.label}];
                                const auto & point = fitted.features[rows[neighbor.sample_index]];
                                for (std::size_t d = 0; d < fitted.scaler.dimensions; ++d)
                                {
                                    const double gap = (*query.features)[d] - point[d];
                                    distances[*truth][d] += gap * gap;
                                }
                                ++pairs[*truth];
                            }
                        }
                        else predictions << ",,,\n";
                    }
                    for (const auto & [key, n] : counts)
                    {
                        const auto [truth, source, label] = key;
                        const auto & entry = train.data.sources[source];
                        neighbors << task << ',' << rep << ',' << group << ',' << Label(classes[truth]) << ',' << k
                            << ',' << entry.validation_group << ',' << entry.model_key << ',' << Label(classes[label])
                            << ',' << n << '\n';
                    }
                    for (std::size_t c = 0; c < classes.size(); ++c)
                    {
                        std::size_t d{};
                        for (const auto column : ScalerFeatureIndices(fitted.scaler))
                            if (fitted.scaler.columns[column].active)
                                contributions << task << ',' << rep << ',' << group << ',' << Label(classes[c]) << ','
                                    << k << ',' << column << ',' << pairs[c] << ',' << distances[c][d++] << '\n';
                    }
                }
                timings << task << ',' << rep << ',' << group << ','
                    << std::chrono::duration<double>(search_start - start).count() << ','
                    << std::chrono::duration<double>(vote_start - search_start).count() << ','
                    << std::chrono::duration<double>(Clock::now() - vote_start).count() << '\n';
            }
        }
    }
    Output(output / "same_k_metadata.json") << json::serialize(json::object{{"revision",revision},{"jobs",jobs},
        {"transformation","T0"},{"scaler","S0"},{"training_manifest_sha256",train.data.manifest_sha256},
        {"previous_policy_sha256",FileSha256(frozen_path)},{"sqlite_loading_seconds",train.data.loading_seconds},
        {"reconstruction_seconds",train.data.reconstruction_seconds}}) << '\n';
}

std::vector<std::string> ReadHomologousSites(const fs::path & path, const ClassificationDataset & data);

void AuditApoferritinNeighbors(const fs::path & manifest, const fs::path & ledger, const fs::path & output,
    const fs::path & frozen_path, int jobs, const fs::path & site_mapping = {},
    const fs::path & external_manifest = {}, const fs::path & external_audit = {})
{
    const auto train = LoadTransferCohort(manifest, ledger, output / "training-audit", true);
    CheckFrozenTraining(ReadFrozenPolicy(frozen_path), train);
    const auto groups = BuildIndependentGroups(train.data);
    const auto folds = BuildGroupedFolds(groups);
    const auto sites = site_mapping.empty() ? std::vector<std::string>{} : ReadHomologousSites(site_mapping, train.data);
    const auto external = external_manifest.empty() ? std::nullopt :
        std::optional{LoadTransferCohort(external_manifest, external_audit, output / "external-audit", false)};
    std::vector<std::size_t> all, targets;
    if (external)
    {
        RequireIndependentCohorts(train.data, external->data);
        if (std::ranges::any_of(external->tiers, [](const auto & tier) { return tier != "V1" && tier != "V2"; }))
            throw std::invalid_argument("This retrospective neighbor audit requires historical V1/V2 sources");
        all.resize(train.data.samples.size());
        targets.resize(external->data.samples.size());
        std::iota(all.begin(), all.end(), std::size_t{});
        std::iota(targets.begin(), targets.end(), std::size_t{});
    }
    auto diagnostics = Output(output / "element_neighbor_availability.csv");
    diagnostics << "task,representation,group,source,serial,element,k,prediction,n_C,n_N,n_O,n_S,"
        "first_true_rank_in_top51,d_C,d_N,d_O,d_S,d_other,d_relative,entropy,margin,failure,"
        "n_APF-G1,n_APF-G2,n_APF-G3,n_APF-G4,unique_sources,unique_parents,mapped_neighbors,unique_sites\n";
    for (std::string_view rep : {"F1", "Y2", "Y5"})
    {
        const auto layout = TransferLayout(train, rep, false);
        const auto test = external ? std::optional{TransferLayout(*external, rep, false)} : std::nullopt;
        for (const auto count : {3u,4u})
        {
            const auto classes = std::span(kStudyElements).first(count);
            const auto tag = std::string(count == 3 ? "CNO," : "CNOS,") + std::string(rep);
            if (test)
                AuditNeighborhood(diagnostics, layout, *test, all, targets, classes, tag, jobs, sites);
            else
                for (const auto & fold : folds)
                    AuditNeighborhood(diagnostics, layout, layout, fold.outer.training, fold.outer.test, classes, tag, jobs, sites);
        }
    }
}

std::vector<std::string> ReadHomologousSites(const fs::path & path, const ClassificationDataset & data)
{
    std::map<std::pair<std::string, std::string>, std::string> site;
    std::ifstream stream(path);
    std::string text;
    if (!std::getline(stream, text)) throw std::invalid_argument("Missing homologous site mapping");
    while (std::getline(stream, text))
    {
        std::istringstream line(text);
        std::string source, serial, element, identity;
        if (!(std::getline(line, source, ',') && std::getline(line, serial, ',') && std::getline(line, element, ',')))
            throw std::invalid_argument("Invalid homologous site mapping");
        std::getline(line, identity);
        if (!identity.empty() && identity.back() == '\r') identity.pop_back();
        if (!site.emplace(std::pair{source, serial}, identity).second)
            throw std::invalid_argument("Duplicate homologous site entry");
    }
    std::vector<std::string> result;
    for (const auto & sample : data.samples)
    {
        const auto key = std::pair{data.sources[sample.source_index].model_key, std::to_string(sample.local_features.serial_id)};
        result.push_back(site.at(key));
    }
    return result;
}

void StudyBalancedApoferritin(const fs::path & manifest, const fs::path & ledger, const fs::path & output,
    const fs::path & frozen_path, const fs::path & site_mapping, std::string_view revision, int jobs)
{
    const auto train = LoadTransferCohort(manifest, ledger, output / "training-audit", true);
    CheckFrozenTraining(ReadFrozenPolicy(frozen_path), train);
    const auto sites = ReadHomologousSites(site_mapping, train.data);
    const auto groups = BuildIndependentGroups(train.data);
    const auto folds = BuildGroupedFolds(groups);
    auto report = Output(output / "balanced_knn_group_results.csv");
    auto elements = Output(output / "balanced_knn_elements.csv");
    auto states = Output(output / "balanced_knn_sampling_manifest.jsonl");
    auto dependence = Output(output / "homologous_site_exclusion_results.csv");
    auto decisions = Output(output / "balanced_knn_selected_predictions.csv");
    auto timings = Output(output / "balanced_knn_timings.csv");
    const auto selected_header = "task,representation,outer,policy,seed,alpha,k,selected";
    report << selected_header << ",targets,predicted,e2e_ba,accuracy,macro_f1,corrected_vs_K0,introduced_vs_K0\n";
    elements << selected_header << ",element,support,correct,assigned,recall,precision\n";
    dependence << selected_header << ",group_holdout_ba,site_exclusion_ba,targets,site_exclusion_predicted\n";
    timings << "task,representation,outer,seconds\n";
    decisions << "fold,policy,seed,alpha,k,source,serial,element,prediction,raw_C,raw_N,raw_O,raw_S,"
        "local_C,local_N,local_O,local_S,score_C,score_N,score_O,score_S\n";
    const auto policies = BalancePolicies();
    const auto columns = kKnnCandidates.size();
    for (const auto rep : {"Y2", "Y5", "F1"})
    {
        const auto layout = TransferLayout(train, rep, false);
        for (const auto count : {3u,4u})
        {
            const auto classes = std::span(kStudyElements).first(count);
            const auto task = count == 3 ? "CNO" : "CNOS";
            for (const auto & fold : folds)
            {
                const auto started = Clock::now();
                const auto & outer = groups[fold.outer.held_out_group].id;
                const auto tag = std::string(task) + "/" + rep + "/" + outer;
                std::vector<std::vector<std::optional<double>>> tuning(policies.size() * columns);
                for (const auto & inner : fold.inner)
                {
                    const auto metrics = EvaluateBalancedFold(layout, inner, classes, policies, {}, jobs, states,
                        tag + "/" + groups[inner.held_out_group].id);
                    for (std::size_t i = 0; i < tuning.size(); ++i)
                        tuning[i].push_back(metrics[i].metrics.predicted ? metrics[i].metrics.end_to_end_balanced_accuracy : std::nullopt);
                }
                std::map<std::pair<std::string_view, std::uint64_t>, std::vector<std::size_t>> candidates;
                for (std::size_t p = 0; p < policies.size(); ++p)
                    for (std::size_t k = 0; k < columns; ++k)
                        candidates[{policies[p].name, policies[p].seed}].push_back(p * columns + k);
                std::set<std::size_t> chosen;
                for (const auto & [name, choices] : candidates)
                {
                    (void)name;
                    std::vector<std::vector<std::optional<double>>> scores;
                    for (const auto i : choices) scores.push_back(tuning[i]);
                    if (const auto winner = SelectGroupedCandidate(scores, fold.inner.size()))
                        chosen.insert(choices[*winner]);
                }
                const auto measured = EvaluateBalancedFold(layout, fold.outer, classes, policies, sites, jobs, states,
                    tag, &chosen, &decisions);
                for (std::size_t i = 0; i < measured.size(); ++i)
                {
                    const auto & p = policies[i / columns];
                    const auto & row = measured[i];
                    const auto prefix = [&](std::ostream & stream) -> std::ostream & {
                        return stream << task << ',' << rep << ',' << outer << ',' << p.name << ',' << p.seed << ','
                            << p.alpha << ',' << kKnnCandidates[i % columns] << ',' << chosen.contains(i);
                    };
                    prefix(report) << ',' << row.metrics.target << ',' << row.metrics.predicted << ',';
                    Value(report, row.metrics.end_to_end_balanced_accuracy); report << ',';
                    Value(report, row.metrics.end_to_end_accuracy); report << ',';
                    Value(report, row.metrics.macro_f1);
                    report << ',' << row.effects.corrected << ',' << row.effects.introduced << '\n';
                    prefix(dependence) << ',';
                    Value(dependence, row.metrics.end_to_end_balanced_accuracy); dependence << ',';
                    Value(dependence, row.site_excluded_ba); dependence << ',' << row.metrics.target
                        << ',' << row.site_excluded_predicted << '\n';
                    for (std::size_t c = 0; c < row.metrics.elements.size(); ++c)
                    {
                        const auto & e = row.metrics.elements[c];
                        prefix(elements) << ',' << Label(classes[c]) << ',' << e.support << ',' << e.true_positive
                            << ',' << e.assigned << ',';
                        Value(elements, e.end_to_end_recall); elements << ',';
                        Value(elements, e.precision); elements << '\n';
                    }
                }
                timings << task << ',' << rep << ',' << outer << ','
                    << std::chrono::duration<double>(Clock::now() - started).count() << '\n' << std::flush;
            }
        }
    }
    Output(output / "balanced_knn_metadata.json") << json::serialize(json::object{{"revision",revision},{"jobs",jobs},
        {"scaler","S0"},{"transformation","T0"},{"manifest_sha256",train.data.manifest_sha256},
        {"site_map_sha256",FileSha256(site_mapping)},
        {"site_exclusion","query-specific diagnostic; identical fitted preprocessing"}}) << '\n';
}

struct ChosenKnn
{
    bool robust{};
    std::size_t k{};
    double score{};
};

ChosenKnn SelectTransferKnn(const TransferCohort & train, std::span<const Element> classes, std::string_view rep, int jobs)
{
    const auto groups = BuildIndependentGroups(train.data);
    const auto folds = BuildGroupedFolds(groups);
    ChosenKnn best{};
    for (const auto robust : {false, true})
    {
        if (robust && (rep == "F1" || rep == "F2")) continue;
        const auto data = TransferLayout(train, rep, robust);
        std::vector<std::vector<std::optional<double>>> scores(kKnnCandidates.size());
        for (const auto & fold : folds)
        {
            const auto & held = fold.outer;
            const auto training = PrepareFoldTraining(data, held.training, classes);
            const auto metric = PackedMetric(training.scaler, {1., 1.});
            const auto model = FitBlockKnn(training, metric);
            if (!model)
            {
                for (auto & candidate : scores) candidate.push_back(std::nullopt);
                continue;
            }
            const auto queries = PrepareFoldQueries(data, held.test, training.scaler, training.transformation);
            const auto neighbors = SearchBlockKnn(*model, metric, queries,
                std::min(kKnnCandidates.front(), training.features.size()), jobs);
            for (std::size_t i = 0; i < kKnnCandidates.size(); ++i)
            {
                const auto predictions = SignalVotes(model, neighbors, held.test.size(), kKnnCandidates[i]);
                const auto observations = EvaluationObservations(data, classes, held.test, predictions);
                const auto score = ComputeClassificationMetrics(observations, classes.size());
                scores[i].push_back(score.predicted ? score.end_to_end_balanced_accuracy : std::nullopt);
            }
        }
        if (const auto selected = SelectGroupedCandidate(scores, folds.size()))
        {
            const auto score = SummarizeGroups(scores[*selected]).mean.value();
            if (!best.k || score > best.score) best = {robust, kKnnCandidates[*selected], score};
        }
    }
    return best.k ? best : ChosenKnn{false, kKnnFallback, 0.};
}

GeometrySignalCohort TransferBlocks(const TransferCohort & cohort, std::string_view rep)
{
    if (rep == "F5") return {cohort.data, cohort.geometry, cohort.records, {}};
    if (rep == "X3") return {cohort.data, cohort.geometry, cohort.records, kSignalLayouts[3]};
    GeometrySignalCohort result(cohort.data, cohort.geometry, cohort.records, {});
    const auto signal = *TransferLayout(cohort, rep, true).research;
    for (const auto peeling : {false, true})
    {
        auto & data = peeling ? result.with_peeling : result.without_peeling;
        auto & rows = data.research.emplace();
        rows.names.assign(kLocalFittingFeatureNames.begin(), kLocalFittingFeatureNames.begin() + 4);
        rows.names.insert(rows.names.end(), signal.names.begin(), signal.names.end());
        rows.asinh_columns = signal.asinh_columns << 4;
        for (std::size_t i = 0; i < data.samples.size(); ++i)
        {
            auto & packed = rows.rows.emplace_back();
            if (!signal.rows[i] || !cohort.geometry.rows[i]) continue;
            auto raw = *cohort.geometry.rows[i];
            if (peeling)
            {
                const auto & sample = data.samples[i];
                if (sample.missing[2] || sample.missing[3]) continue;
                raw[2] = sample.local_features.features[2];
                raw[3] = sample.local_features.features[3];
            }
            std::copy_n(signal.rows[i]->begin(), signal.names.size(), raw.begin() + 4);
            packed = raw;
        }
    }
    return result;
}

void StudyIntegratedApoferritin(const fs::path & manifest, const fs::path & ledger, const fs::path & output,
    const fs::path & frozen_path, std::string_view revision, int jobs)
{
    const auto train = LoadTransferCohort(manifest, ledger, output / "training-audit", true, true);
    CheckFrozenTraining(ReadFrozenPolicy(frozen_path), train);
    auto evidence = Output(output / "integrated_signal_group_results.csv");
    evidence << "task,scaler,representation,group,method,k,kg,peeling,signal,target,complete,predicted,"
        "end_to_end_ba,signal_gain,corrected,introduced,N_recall,S_recall,selected,common_target,"
        "common_ba,common_geometry_ba,truth_candidate_available,candidate_targets,alpha,matched_geometry_ba,"
        "reranked_truth_available,paired_both_correct,paired_both_incorrect,paired_corrected,paired_introduced,"
        "geometry_correct_signal_unavailable,geometry_incorrect_signal_unavailable,geometry_unavailable_signal_correct,"
        "geometry_unavailable_signal_incorrect,both_unavailable,distance_pairs,geometry_distance_sq_sum,"
        "peeling_distance_sq_sum,signal_distance_sq_sum,N_precision,S_precision\n";
    auto timings = Output(output / "integrated_signal_timings.csv");
    timings << "task,representation,seconds\n";
    json::array fitted;
    for (const auto rep : {"F5", "Y2", "Y5", "YC", "Y6", "Y7"})
    {
        const auto blocks = TransferBlocks(train, rep);
        for (const auto count : {3u,4u})
        {
            const auto start = Clock::now();
            const auto classes = std::span(kStudyElements).first(count);
            const auto task = count == 3 ? "CNO" : "CNOS";
            const std::array alphas{0., count == 3 ? 1. : .5};
            std::array<std::optional<GeometrySignalSelection>, 2> selected;
            EvaluateGeometrySignalBlocks(evidence, blocks, blocks, classes, task, "S0", rep, jobs, &selected, alphas);
            evidence.flush();
            for (const auto conditional : {false, true})
                if (selected[conditional])
                {
                    const auto & c = selected[conditional]->candidate;
                    fitted.push_back(json::object{{"task",task},{"representation",rep},{"conditional",conditional},
                        {"k",c.k},{"kg",c.kg},{"peeling",c.weights.peeling},{"signal",c.weights.own_signal},
                        {"alpha",c.alpha},{"selection_group_avg_e2e_ba",selected[conditional]->score}});
                }
            timings << task << ',' << rep << ',' << std::chrono::duration<double>(Clock::now() - start).count()
                << '\n' << std::flush;
        }
    }
    Output(output / "integrated_signal_selected_parameters.json") << json::serialize(json::object{
        {"revision",revision},{"training_manifest_sha256",train.data.manifest_sha256},{"policies",std::move(fitted)}}) << '\n';
}

json::object FrozenBlockFit(const FoldTraining & fit, BlockWeights weights)
{
    // Use hexadecimal long-double text so refitting cannot hide changed MAD state
    // behind a conversion to the narrower JSON number type.
    const auto exact = [](long double value) {
        std::ostringstream out;
        out.imbue(std::locale::classic());
        out << std::hexfloat << value;
        return out.str();
    };
    json::array columns;
    std::size_t packed{};
    for (const auto index : ScalerFeatureIndices(fit.scaler))
    {
        const auto & col = fit.scaler.columns[index];
        const auto & transform = fit.transformation.columns[index];
        const auto weight = index < 2 ? 1. : index < 4 ? weights.peeling : weights.own_signal;
        const auto coordinate = col.active ? json::value(packed++) : json::value{};
        if (weight == 0.) continue;
        columns.push_back(json::object{{"index",index},{"packed",coordinate},{"active",col.active},
            {"weight",weight},{"exponent",col.exponent},{"lower",exact(col.lower)},{"upper",exact(col.upper)},
            {"half_gap",exact(col.half_gap)},{"denominator",exact(col.denominator)},
            {"multiplier",exact(col.multiplier)},{"zero_mad_fallback",col.zero_mad_fallback},
            {"function",NonlinearFunctionName(transform.function)},{"anchor",json::value_from(transform.scale)}});
    }
    const auto metric = PackedMetric(fit.scaler, weights);
    return {{"training_rows",fit.sample_indices.size()},{"classes",json::value_from(fit.class_counts)},
        {"failure",fit.failure},{"columns",std::move(columns)},
        {"metric_coordinates",json::value_from(std::span(metric.retained).first(metric.dimensions))},
        {"metric_scales",json::value_from(std::span(metric.scales).first(metric.dimensions))}};
}

bool HasGeometrySearch(GeometrySignalCandidate candidate)
{
    return candidate.kg || candidate.weights == BlockWeights{};
}

json::object FrozenBlockPreprocessing(GeometrySignalCandidate chosen, const FoldTraining * geometry,
    const FoldTraining * active)
{
    json::object result{{"voting","empirical-majority/canonical-class-ties"},
        {"peeling_weight",chosen.weights.peeling},{"signal_weight",chosen.weights.own_signal},
        {"k",chosen.k},{"kg",chosen.kg}};
    if (geometry) result["geometry_search"] = FrozenBlockFit(*geometry, {});
    if (active) result["weighted_distance"] = FrozenBlockFit(*active, chosen.weights);
    return result;
}

GeometrySignalCandidate TransferBlockCandidate(const json::object & row)
{
    return {{row.at("peeling").to_number<double>(),row.at("signal").to_number<double>()},
        row.at("k").to_number<std::size_t>(),row.at("kg").to_number<std::size_t>(),
        row.contains("alpha") ? row.at("alpha").to_number<double>() : 0.};
}

json::object FitFrozenBlockPreprocessing(const GeometrySignalCohort & train, std::span<const std::size_t> training,
    std::span<const Element> classes, GeometrySignalCandidate chosen)
{
    const auto mask = BlockMask(chosen.weights);
    const auto geometry = HasGeometrySearch(chosen) ?
        std::optional{FitGeometrySignalBlock(train, training, classes, 0)} : std::nullopt;
    const auto active = mask ?
        std::optional{FitGeometrySignalBlock(train, training, classes, mask)} : std::nullopt;
    auto state = FrozenBlockPreprocessing(chosen, geometry ? &*geometry : nullptr, active ? &*active : nullptr);
    if (chosen.alpha > 0.)
    {
        state["voting"] = "prior-adjusted/empirical-measure/canonical-class-ties";
        state["alpha"] = chosen.alpha;
        const auto & fit = active ? *active : *geometry;
        state["vote_measure"] = BalanceState(FitVoteMeasure(train.data, fit, false), FitVoteMeasure(train.data, fit, true));
    }
    return state;
}

std::vector<ClassificationPrediction> ApplyTransferBlock(const GeometrySignalCohort & train,
    const GeometrySignalCohort & test, std::span<const std::size_t> training, std::span<const std::size_t> targets,
    std::span<const Element> classes, GeometrySignalCandidate chosen, int jobs,
    std::vector<bool> & candidate_truth, const json::value * frozen_preprocessing)
{
    const auto mask = BlockMask(chosen.weights);
    const bool geometry = HasGeometrySearch(chosen);
    const auto fold = PrepareGeometrySignalFold(train, test, training, targets, classes, jobs,
        (1u << mask) | static_cast<unsigned>(geometry));
    const auto & block = fold.blocks[mask];
    const auto empirical = chosen.alpha > 0. ? FitVoteMeasure(train.data, block.training, false) : VoteMeasure{};
    if (frozen_preprocessing)
    {
        auto state = FrozenBlockPreprocessing(chosen,
            geometry ? &fold.blocks[0].training : nullptr, mask ? &block.training : nullptr);
        if (chosen.alpha > 0.)
        {
            state["voting"] = "prior-adjusted/empirical-measure/canonical-class-ties";
            state["alpha"] = chosen.alpha;
            state["vote_measure"] = BalanceState(empirical, FitVoteMeasure(train.data, block.training, true));
        }
        if (*frozen_preprocessing != state)
            throw std::invalid_argument("Block preprocessing disagrees with frozen state");
    }
    if (chosen.kg)
    {
        candidate_truth.resize(targets.size());
        for (std::size_t i = 0; i < targets.size() && i < fold.geometry_neighbors.size(); ++i)
        {
            const auto truth = ClassIndex(classes, test.data.samples[targets[i]].element);
            if (!truth) continue;
            const auto & neighbors = fold.geometry_neighbors[i].rows;
            const auto candidates = std::span(neighbors).first(std::min(chosen.kg, neighbors.size()));
            candidate_truth[i] = std::ranges::any_of(candidates, [&](const auto & n) { return n.label == *truth; });
        }
    }
    if (geometry)
        return GeometrySignalVotes(fold.geometry_model, GeometrySignalRank(fold, chosen, train.data.samples.size(), jobs),
            targets.size(), chosen, empirical);
    const auto metric = PackedMetric(block.training.scaler, chosen.weights);
    const auto model = FitBlockKnn(block.training, metric);
    const auto nearest = model ? SearchBlockKnn(*model, metric, block.queries, chosen.k, jobs) : std::vector<KnnNeighbors>{};
    return GeometrySignalVotes(model, nearest, targets.size(), chosen, empirical);
}

TransferCohort BuildObservedReplayCohort(SimulationCohort source, const fs::path & output)
{
    fs::create_directories(output);
    TransferCohort result;
    result.data = std::move(source.data);
    result.scopes = std::move(source.scopes);
    result.geometry = std::move(source.geometry);
    result.records = std::move(source.estimated);
    result.parameters = WriteParameterAudit(output, result.data, result.scopes, result.records);
    result.responses = WriteResponseAudit(output, result.data, result.scopes);
    return result;
}

void WriteGeometryStress(const TransferCohort & clean, const TransferCohort & shifted, const fs::path & output,
    double sigma, bool synthetic, int jobs)
{
    using Identity = std::tuple<std::string, std::string, int, Element>;
    const auto identity = [](const ClassificationDataset & data, const ClassificationSample & sample) -> Identity {
        const auto & source = data.sources[sample.source_index];
        return {source.validation_group,*source.metadata->map_sha256,sample.local_features.serial_id,sample.element};
    };
    std::set<Identity> shifted_inventory, clean_inventory;
    std::map<Identity, std::size_t> originals;
    for (const auto & sample : shifted.data.samples)
        if (!shifted_inventory.insert(identity(shifted.data, sample)).second)
            throw std::invalid_argument("Duplicate stress-replay Output identity");
    auto clean_groups = BuildIndependentGroups(clean.data);
    for (auto & group : clean_groups)
    {
        std::erase_if(group.samples, [&](auto i) {
            const auto key = identity(clean.data, clean.data.samples[i]);
            if (!shifted_inventory.contains(key)) return true;
            if (!clean_inventory.insert(key).second) throw std::invalid_argument("Duplicate paired clean Output");
            originals.emplace(key, i);
            return false;
        });
        if (group.samples.empty()) throw std::invalid_argument("Stress replay is missing an experimental group");
    }
    if (clean_inventory != shifted_inventory) throw std::invalid_argument("Stress replay changed the paired target inventory");
    auto supports = Output(output / "coordinate_paired_tail_features.csv");
    supports << "group,source,serial,element,sigma,clean_signal_count,shifted_signal_count,clean_tail_count,"
        "shifted_tail_count,clean_observed,shifted_observed,clean_fitted,shifted_fitted,clean_delta,shifted_delta\n";
    for (const auto & sample : shifted.data.samples)
    {
        const auto & source = shifted.data.sources[sample.source_index];
        const auto & after = TailFor(shifted.scopes, sample);
        const auto & before = TailFor(clean.scopes, clean.data.samples[originals.at(identity(shifted.data, sample))]);
        supports << source.validation_group << ',' << source.model_key << ',' << sample.local_features.serial_id
            << ',' << Label(sample.element) << ',' << sigma << ',' << before.available[0] << ',' << after.available[0]
            << ',' << before.available[1] << ',' << after.available[1];
        for (const auto v : {before.observed,after.observed,before.fitted,after.fitted,before.difference,after.difference})
        {
            supports << ',';
            Value(supports, v.value);
        }
        supports << '\n';
    }
    const auto shifted_groups = BuildIndependentGroups(shifted.data);
    const auto clean_folds = BuildGroupedFolds(clean_groups);
    const auto shifted_folds = BuildGroupedFolds(shifted_groups);
    auto report = Output(output / "geometry_degraded_signal_compensation.csv");
    report << "task,group,representation,training,condition,sigma,population,target,geometry_predicted,"
        "signal_predicted,geometry_ba,signal_ba,actual_signal_gain,compensation_gain\n";
    for (const auto rep : {"Y5", "YC", "Y6", "Y7"})
    {
        const auto clean_blocks = TransferBlocks(clean, rep);
        const auto shifted_blocks = TransferBlocks(shifted, rep);
        for (const auto count : {3u,4u})
        {
            if (synthetic && count == 3) continue;
            const auto task = count == 3 ? "CNO" : "CNOS";
            const auto classes = std::span(kStudyElements).first(count);
            const GeometrySignalCandidate geometry{{},15,0,.5};
            const GeometrySignalCandidate signal{{0.,.1},15,51,.5};
            for (const auto & clean_design : clean_folds)
            {
                const auto & fold = clean_design.outer;
                const auto & id = clean_groups[fold.held_out_group].id;
                const auto other = std::ranges::find_if(shifted_folds, [&](const auto & row) {
                    return shifted_groups[row.outer.held_out_group].id == id;
                });
                if (other == shifted_folds.end()) throw std::invalid_argument("Stress group partition changed");
                const auto & perturbed = other->outer;
                std::array<std::optional<double>, 2> clean_gain;
                for (const std::string_view mode : {"clean", "D1", "D2"})
                {
                    const auto & training = mode == "D2" ? shifted_blocks : clean_blocks;
                    const auto & test = mode == "clean" ? clean_blocks : shifted_blocks;
                    const auto & train_indices = mode == "D2" ? perturbed.training : fold.training;
                    const auto & test_indices = mode == "clean" ? fold.test : perturbed.test;
                    std::vector<bool> ignored;
                    const auto geometry_values = ApplyTransferBlock(training, test, train_indices, test_indices,
                        classes, geometry, jobs, ignored, nullptr);
                    const auto signal_values = ApplyTransferBlock(training, test, train_indices, test_indices,
                        classes, signal, jobs, ignored, nullptr);
                    const auto geom = EvaluationObservations(test.geometry, classes, test_indices, geometry_values);
                    const auto own = EvaluationObservations(test.ForMask(2), classes, test_indices, signal_values);
                    for (const bool common : {false, true})
                    {
                        std::vector<MetricObservation> a, b;
                        for (std::size_t i = 0; i < test_indices.size(); ++i)
                            if (!common || (geom[i].classifier_eligible && own[i].classifier_eligible))
                            {
                                a.push_back(geom[i]);
                                b.push_back(own[i]);
                            }
                        const auto baseline = ComputeClassificationMetrics(a, count);
                        const auto signal_score = ComputeClassificationMetrics(b, count);
                        std::optional<double> gain;
                        if (baseline.end_to_end_balanced_accuracy && signal_score.end_to_end_balanced_accuracy)
                            gain = *signal_score.end_to_end_balanced_accuracy - *baseline.end_to_end_balanced_accuracy;
                        if (mode == "clean") clean_gain[common] = gain;
                        report << task << ',' << id << ',' << rep << ',' << mode << ',' << (synthetic ? "synthetic" : "D-APF")
                            << ',' << (mode == "clean" ? 0. : sigma) << ',' << (common ? "common-qualified" : "end-to-end")
                            << ',' << baseline.target << ',' << baseline.predicted << ',' << signal_score.predicted << ',';
                        Value(report, baseline.end_to_end_balanced_accuracy); report << ',';
                        Value(report, signal_score.end_to_end_balanced_accuracy); report << ',';
                        Value(report, gain); report << ',';
                        if (gain && clean_gain[common]) report << *gain - *clean_gain[common];
                        report << '\n';
                    }
                }
            }
        }
    }
}

void ApoferritinGeometryStress(const fs::path & original, const fs::path & ledger, const fs::path & frozen_path,
    const fs::path & perturbation_evidence, const fs::path & output, int jobs)
{
    const auto original_data = LoadTransferCohort(original, ledger, output / "clean", true, true);
    CheckFrozenTraining(ReadFrozenPolicy(frozen_path), original_data);
    const auto metadata = ReadFrozenPolicy(perturbation_evidence);
    const auto shifted = BuildObservedReplayCohort(LoadGeometryCohort(
        perturbation_evidence.parent_path() / "classification_dataset_manifest.json", true), output / "shifted");
    for (const auto & source : shifted.data.sources)
    {
        const auto & replays = metadata.at("perturbations").as_array();
        const auto replay = std::ranges::find_if(replays, [&](const auto & row) {
            return row.as_object().at("key").as_string() == source.model_key;
        });
        const auto original_source = std::ranges::find(original_data.data.sources, source.map_family, &ClassificationSource::map_family);
        if (replay == replays.end() || original_source == original_data.data.sources.end())
            throw std::invalid_argument("Missing fixed-Map replay provenance");
        const auto & pair = replay->as_object();
        if (pair.at("sigma").to_number<double>() != .025 || pair.at("seed").to_number<int>() != 20261201 ||
            source.validation_group != original_source->validation_group ||
            pair.at("original_model_sha256") != json::value_from(original_source->metadata->model_sha256) ||
            pair.at("map_sha256") != json::value_from(source.metadata->map_sha256) ||
            pair.at("model_sha256") != json::value_from(source.metadata->model_sha256))
            throw std::invalid_argument("Inconsistent fixed-Map replay provenance");
    }
    WriteGeometryStress(original_data, shifted, output, .025, false, jobs);
}

#include "MissingnessStudy.inl"
#include "GeometryStressStudy.inl"
#include "MatchedFitClassification.inl"
#include "PhysicalSignalClassification.inl"
#include "ReliabilitySignalStudy.inl"

void SyntheticGeometryStress(const fs::path & original, const fs::path & shifted, const fs::path & output, int jobs)
{
    std::map<std::string, SimulationCohort> clean, perturbed;
    LoadSimulation(original, clean, true, "P-M1");
    LoadSimulation(shifted, perturbed, true, "P-M1");
    const auto configuration = ReadFrozenPolicy(shifted / "signal_simulation_manifest.json");
    const auto sigma = configuration.at("coordinate_sigma").to_number<double>();
    WriteGeometryStress(BuildObservedReplayCohort(std::move(clean.at("P-M1")), output / "clean"),
        BuildObservedReplayCohort(std::move(perturbed.at("P-M1")), output / "shifted"), output, sigma, true, jobs);
}

json::object FrozenPreprocessing(const FoldTraining & fit)
{
    json::array columns;
    for (const auto i : ScalerFeatureIndices(fit.scaler))
    {
        const auto & col = fit.scaler.columns[i];
        const auto & transform = fit.transformation.columns[i];
        columns.push_back(json::object{{"active",col.active},{"exponent",col.exponent},
            {"median_lower_scaled",static_cast<double>(col.lower)},{"median_upper_scaled",static_cast<double>(col.upper)},
            {"denominator_scaled",static_cast<double>(col.denominator)},{"positive_deviation_fallback",col.zero_mad_fallback},
            {"function",NonlinearFunctionName(transform.function)},{"anchor",json::value_from(transform.scale)}});
    }
    return {{"training_rows",fit.sample_indices.size()},{"classes",json::value_from(fit.class_counts)},
        {"failure",fit.failure},{"columns",std::move(columns)}};
}

json::object ReadFrozenPolicy(const fs::path & path)
{
    std::ifstream input(path);
    return json::parse(input, {}, {.numbers = json::number_precision::precise}).as_object();
}

void CheckFrozenTraining(const json::object & frozen, const TransferCohort & train)
{
    if (frozen.at("training_manifest_sha256").as_string() != train.data.manifest_sha256)
        throw std::invalid_argument("Training manifest changed since policy freeze");
    const auto & entries = frozen.at("training_sources").as_array();
    if (entries.size() != train.data.sources.size())
        throw std::invalid_argument("Frozen training sources changed in size");
    for (std::size_t i = 0; i < entries.size(); ++i)
    {
        const auto & expected = entries[i].as_object();
        const auto & source = train.data.sources[i];
        if (!source.metadata || expected.at("joint_run").as_string() != train.scopes[i].signal.run_id ||
            expected.at("map_family").as_string() != source.map_family ||
            expected.at("experimental_parent").as_string() != source.validation_group ||
            expected.at("model_sha256") != json::value_from(source.metadata->model_sha256) ||
            expected.at("map_sha256") != json::value_from(source.metadata->map_sha256))
            throw std::invalid_argument("Frozen training source identity changed: " + source.model_key);
    }
}

void CloseApoferritinPolicy(const fs::path & manifest, const fs::path & ledger, const fs::path & output,
    const fs::path & frozen_path, std::string_view revision)
{
    const auto digest = FileSha256(frozen_path);
    auto frozen = ReadFrozenPolicy(frozen_path);
    if (frozen.at("policy_version").to_number<int>() != 1 || frozen.at("biological_family").as_string() != "apoferritin")
        throw std::invalid_argument("Block state closure requires a version-one apoferritin policy");
    const auto train = LoadTransferCohort(manifest, ledger, output / "training-audit", true);
    CheckFrozenTraining(frozen, train);
    std::vector<std::size_t> training(train.data.samples.size());
    std::iota(training.begin(), training.end(), std::size_t{});
    constexpr std::array elements{Element::CARBON, Element::NITROGEN, Element::OXYGEN, Element::SULFUR};
    for (auto & policy : frozen.at("policies").as_array())
    {
        auto & row = policy.as_object();
        const auto task = row.at("task").as_string();
        if (task != "CNO" && task != "CNOS") throw std::invalid_argument("Unsupported frozen task");
        const auto classes = std::span(elements).first(task == "CNO" ? 3 : 4);
        const auto rep = json::value_to<std::string>(row.at("representation"));
        if (row.contains("kg"))
            row["block_preprocessing"] = FitFrozenBlockPreprocessing(
                TransferBlocks(train, rep), training, classes, TransferBlockCandidate(row));
        else if (row.at("preprocessing") != FrozenPreprocessing(
            PrepareFoldTraining(TransferLayout(train, rep, row.at("robust").as_bool()), training, classes)))
            throw std::invalid_argument("Standalone preprocessing changed since policy freeze");
    }
    frozen["policy_version"] = 2;
    frozen["parent_policy_sha256"] = digest;
    frozen["block_preprocessing_revision"] = revision;
    Output(output / "apoferritin_block_preprocessing_policy.json") << json::serialize(frozen) << '\n';
}

void FreezeApoferritinPolicy(const fs::path & manifest, const fs::path & ledger, const fs::path & output,
    int jobs, std::string_view revision)
{
    const auto train = LoadTransferCohort(manifest, ledger, output / "training-audit", true);
    json::array sources, policies;
    auto blocks = Output(output / "apoferritin_block_knn_results.csv");
    blocks << "task,scaler,representation,group,method,k,kg,peeling,signal,target,complete,predicted,"
        "end_to_end_ba,signal_gain,corrected,introduced,N_recall,S_recall,selected,common_target,"
        "common_ba,common_geometry_ba,truth_candidate_available,candidate_targets\n";
    for (std::size_t i = 0; i < train.data.sources.size(); ++i)
    {
        const auto & source = train.data.sources[i];
        sources.push_back(json::object{{"map_family",source.map_family},{"experimental_parent",source.validation_group},
            {"model_sha256",json::value_from(source.metadata->model_sha256)},
            {"map_sha256",json::value_from(source.metadata->map_sha256)},{"joint_run",train.scopes[i].signal.run_id}});
    }
    std::vector<std::size_t> all(train.data.samples.size());
    std::iota(all.begin(), all.end(), std::size_t{});
    std::vector<Element> classes{Element::CARBON, Element::NITROGEN, Element::OXYGEN};
    for (const auto task : {"CNO", "CNOS"})
    {
        if (std::string_view(task) == "CNOS") classes.push_back(Element::SULFUR);
        json::object best;
        double best_score = -1.;
        for (const auto rep : {"F1", "F2", "F3", "F5", "X3", "Y1", "Y2", "Y5"})
        {
            const auto chosen = SelectTransferKnn(train, classes, rep, jobs);
            json::object row{{"task",task},{"name",std::string("V-") + rep},{"representation",rep},
                {"classifier","exact-knn"},{"robust",chosen.robust},{"scaler","S0"},{"k",chosen.k},
                {"selection_group_avg_e2e_ba",chosen.score}};
            const auto layout = TransferLayout(train, rep, chosen.robust);
            row["preprocessing"] = FrozenPreprocessing(PrepareFoldTraining(layout, all, classes));
            policies.push_back(row);
            if (chosen.score > best_score)
            {
                best = std::move(row);
                best_score = chosen.score;
            }
        }
        best["name"] = "V-BEST";
        policies.push_back(std::move(best));

        std::array<std::optional<GeometrySignalSelection>, 2> selected;
        std::array<std::string_view, 2> layouts{"F5","F5"};
        for (const auto rep : {"F5", "X3", "Y2", "Y5"})
        {
            const auto block = TransferBlocks(train, rep);
            std::array<std::optional<GeometrySignalSelection>, 2> candidate;
            EvaluateGeometrySignalBlocks(blocks, block, block, classes, task, "S0", rep, jobs, &candidate);
            blocks.flush();
            for (std::size_t i = 0; i < candidate.size(); ++i)
                if (candidate[i] && (!selected[i] || candidate[i]->score > selected[i]->score))
                {
                    selected[i] = candidate[i];
                    layouts[i] = rep;
                }
        }
        for (const bool conditional : {false, true})
        {
            const auto chosen = selected[conditional].value_or(GeometrySignalSelection{
                {{},kKnnFallback,conditional ? 51u : 0u},0.});
            policies.push_back(json::object{{"task",task},{"name",conditional ? "V-CKNN" : "V-WKNN"},
                {"representation",layouts[conditional]},{"classifier",conditional ? "conditional-knn" : "weighted-knn"},
                {"robust",true},{"scaler","S0"},{"k",chosen.candidate.k},{"kg",chosen.candidate.kg},
                {"peeling",chosen.candidate.weights.peeling},{"signal",chosen.candidate.weights.own_signal},
                {"selection_group_avg_e2e_ba",chosen.score},{"block_preprocessing",FitFrozenBlockPreprocessing(
                    TransferBlocks(train, layouts[conditional]), all, classes, chosen.candidate)}});
        }
    }
    Output(output / "apoferritin_frozen_policy_manifest.json") << json::serialize(json::object{
        {"policy_version",2},{"revision",revision},{"training_manifest_sha256",train.data.manifest_sha256},
        {"biological_family","apoferritin"},{"resolution_angstrom","0 < reported FSC global resolution < 2.0"},
        {"training_population","selected non-H production Output Targets"},
        {"median_population","full certified accepted optimized Joint contributors, Output and Buffer, excluding Fixed Halo"},
        {"selection","leave one apoferritin experimental parent out; mean end-to-end BA; existing k grid and tie order; identity before robust at a transform tie"},
        {"inference","batch-aware label-free run medians; training-only learned transformations, scales, neighbors and parameter selection"},
        {"eligibility","F1 uses independently available geometry; signal uses qualified reconstructed Joint Output points and a finite research layout"},
        {"failure","missing or unsupported rows remain in the target denominator"},
        {"primary_external_metric","protein-family-average end-to-end BA"},
        {"confirmatory_contrast","V-Y2 and V-Y5 versus V-Y1 on identical cohorts, family and common qualified target comparisons"},
        {"observed_signal","Not Run. Fitted Y2 and Y5 improved internal BA, controlled mismatch retained class separation, and the M1 reference scale recovered cross-condition discrimination."},
        {"scaler_decision","S0. S1 was numerically effective under controlled near-constant widths. Its floor activated in zero real apoferritin folds."},
        {"geometry_degraded_transfer","Not Run in the fixed external comparison."},
        {"training_sources",std::move(sources)},{"policies",std::move(policies)}}) << '\n';
}

json::object SelectBalancedFinal(const fs::path & path, const TransferCohort & train,
    std::string_view task, std::string_view representation)
{
    const auto metadata = ReadFrozenPolicy(path.parent_path() / "balanced_knn_metadata.json");
    if (metadata.at("manifest_sha256").as_string() != train.data.manifest_sha256)
        throw std::invalid_argument("Balanced selection was computed on a different training manifest");
    std::ifstream input(path);
    std::string line;
    if (!std::getline(input, line) || !line.starts_with("task,representation,outer,policy,seed,alpha,k,selected,targets,predicted,e2e_ba"))
        throw std::invalid_argument("Invalid balanced selection table");
    using Candidate = std::tuple<bool, double, std::size_t>;
    std::map<Candidate, std::map<std::string, double>> grid;
    while (std::getline(input, line))
    {
        std::array<std::string, 11> row;
        std::istringstream fields(line);
        for (auto & field : row) std::getline(fields, field, ',');
        if (row[0] != task || row[1] != representation || row[10].empty() ||
            (row[3] != "K1" && (representation != "F1" || row[3] != "K3-A"))) continue;
        const auto alpha = std::stod(row[5]);
        const auto score = std::stod(row[10]);
        const auto k = static_cast<std::size_t>(std::stoul(row[6]));
        if ((alpha != .5 && alpha != 1.) || std::ranges::find(kKnnCandidates, k) == kKnnCandidates.end() ||
            !std::isfinite(score) || score < 0. || score > 1. ||
            !grid[{row[3] == "K3-A",alpha,k}].emplace(row[2],score).second)
            throw std::invalid_argument("Invalid or duplicated balanced candidate");
    }
    json::object chosen;
    double highest = -1.;
    const auto groups = BuildIndependentGroups(train.data);
    for (const auto & [candidate, scores] : grid)
    {
        const auto [grouped,alpha,k] = candidate;
        if (scores.size() != groups.size() || !std::ranges::all_of(groups, [&](const auto & g) { return scores.contains(g.id); }))
            continue;
        double score{};
        for (const auto & [group, value] : scores) { (void)group; score += value; }
        score /= static_cast<double>(groups.size());
        if (score > highest)
        {
            highest = score;
            chosen = {{"k",k},{"alpha",alpha},{"group_weighted",grouped},{"selection_group_avg_e2e_ba",score}};
        }
    }
    if (chosen.empty()) throw std::invalid_argument("Incomplete D-APF balanced candidate coverage");
    return chosen;
}

void FreezeIdentifiabilityPolicy(const fs::path & manifest, const fs::path & ledger, const fs::path & output,
    const fs::path & previous_path, const fs::path & block_selection, const fs::path & balanced_results, std::string_view revision)
{
    const auto train = LoadTransferCohort(manifest, ledger, output / "training-audit", true, true);
    auto frozen = ReadFrozenPolicy(previous_path);
    if (frozen.at("policy_version").to_number<int>() != 2)
        throw std::invalid_argument("Expected the v2 block preprocessing closure");
    CheckFrozenTraining(frozen, train);
    const auto integrated = ReadFrozenPolicy(block_selection);
    if (integrated.at("training_manifest_sha256").as_string() != train.data.manifest_sha256)
        throw std::invalid_argument("Integrated selection was computed on a different training manifest");
    auto previous = std::move(frozen.at("policies").as_array());
    json::array policies, historical_controls;
    for (const auto & entry : previous)
    {
        auto row = entry.as_object();
        const auto name = json::value_to<std::string>(row.at("name"));
        if (name == "V-WKNN" || name == "V-CKNN") row["name"] = name + "-v1";
        else if (name != "V-F1" && name != "V-Y1" && name != "V-Y2" && name != "V-Y5") continue;
        policies.push_back(std::move(row));
    }
    std::vector<std::size_t> all(train.data.samples.size());
    std::iota(all.begin(), all.end(), std::size_t{});
    for (const auto task : {"CNO", "CNOS"})
    {
        const auto classes = std::span(kStudyElements).first(std::string_view(task) == "CNO" ? 3 : 4);
        json::object best;
        const auto standalone = [&](std::string name, std::string_view rep, json::object parameters, bool robust = false) {
            const auto layout = TransferLayout(train, rep, robust);
            const auto fit = PrepareFoldTraining(layout, all, classes);
            if (!fit.failure.empty()) throw std::invalid_argument("Frozen standalone fit unavailable: " + name);
            parameters["task"] = task;
            parameters["name"] = std::move(name);
            parameters["representation"] = rep;
            parameters["classifier"] = "exact-knn";
            parameters["robust"] = robust;
            parameters["scaler"] = "S0";
            parameters["preprocessing"] = FrozenPreprocessing(fit);
            parameters["vote_measure"] = BalanceState(FitVoteMeasure(layout, fit, false), FitVoteMeasure(layout, fit, true));
            return parameters;
        };
        for (const auto rep : {"F1", "Y2", "Y5"})
        {
            const auto label = std::string("V-") + rep;
            auto policy = SelectBalancedFinal(balanced_results, train, task, rep);
            auto row = standalone(label + "-B", rep, policy);
            if (std::string_view(task) == "CNO" && std::string_view(rep) != "F1" &&
                (best.empty() || row.at("selection_group_avg_e2e_ba").as_double() > best.at("selection_group_avg_e2e_ba").as_double()))
                best = row;
            policies.push_back(std::move(row));
            const auto matched = std::ranges::find_if(previous, [&](const auto & entry) {
                return entry.as_object().at("task").as_string() == task && entry.as_object().at("name").as_string() == label;
            });
            if (matched == previous.end()) throw std::invalid_argument("Missing historical baseline for matched prior control");
            const auto & reference = matched->as_object();
            policy["k"] = reference.at("k");
            policy.erase("selection_group_avg_e2e_ba");
            policies.push_back(standalone(label + "-B-Matched", rep, std::move(policy), reference.at("robust").as_bool()));
        }
        for (const auto rep : {"Y5", "YC", "Y6", "Y7"})
            policies.push_back(standalone(std::string(rep) == "Y5" ? "V-Y5-Matched" : std::string("V-") + rep,
                rep, {{"k",15},{"alpha",0.},{"group_weighted",false}}));
        for (const auto rep : {"Y0", "Y1", "Y2", "Y5"})
            for (const auto k : kSameK)
                historical_controls.push_back(standalone(std::string("Fixed-") + rep + "-k" + std::to_string(k),
                    rep, {{"k",k},{"alpha",0.},{"group_weighted",false}}));
        if (best.empty())
            best = standalone("V-SBEST", "Y5", {{"k",15},{"alpha",0.},{"group_weighted",false}});
        best["name"] = "V-SBEST";
        policies.push_back(std::move(best));
        for (const bool conditional : {false, true})
        {
            json::object selected;
            const auto preference = [](const json::object & row) {
                const auto candidate = TransferBlockCandidate(row);
                return std::tuple{row.at("selection_group_avg_e2e_ba").to_number<double>(),
                    -candidate.weights.own_signal, -candidate.weights.peeling, -candidate.alpha};
            };
            for (const auto & entry : integrated.at("policies").as_array())
            {
                const auto & row = entry.as_object();
                if (row.at("task").as_string() == task && row.at("conditional").as_bool() == conditional &&
                    (selected.empty() || preference(row) > preference(selected))) selected = row;
            }
            if (selected.empty()) throw std::invalid_argument("Missing integrated D-APF selection");
            const auto rep = json::value_to<std::string>(selected.at("representation"));
            selected["name"] = conditional ? "V-CKNN" : "V-WKNN";
            selected["classifier"] = conditional ? "conditional-knn" : "weighted-knn";
            selected["robust"] = true;
            selected["scaler"] = "S0";
            selected["block_preprocessing"] = FitFrozenBlockPreprocessing(
                TransferBlocks(train, rep), all, classes, TransferBlockCandidate(selected));
            policies.push_back(std::move(selected));
        }
    }
    frozen["policy_version"] = 3;
    frozen["revision"] = revision;
    frozen["parent_policy_sha256"] = FileSha256(previous_path);
    frozen["integrated_selection_sha256"] = FileSha256(block_selection);
    frozen["balanced_selection_sha256"] = FileSha256(balanced_results);
    frozen["observed_signal"] = kObservedSignalDefinition;
    frozen["observed_grid"] = "canonical persisted original-grid-v3, same finite available voxels in [0,1] and (1,2] angstrom";
    frozen["selection"] = "D-APF-only leave one experimental parent out; mean supported-class end-to-end BA; matched observed controls use k=15/T0; CNOS SBEST keeps unadjusted Y5 after the S precision loss in D-APF";
    frozen["group_weights"] = "group-weighted decision policies give each eligible training group 1/G mass; within-group rows share mass equally";
    frozen["subsampling"] = "none in the frozen transfer matrix";
    frozen["failure"] = "No fallback; feature, qualification and prediction failures retain target denominator";
    frozen["independent_confirmation"] = "V3 chains from new non-apoferritin families with no earlier outcome use or shared experimental parent, with paired deposited FSC 0.143 below 2.0 angstrom";
    frozen["confirmatory_contrasts"] = json::array{"V-F1-B/V-F1","V-Y2-B/V-Y2","V-Y5-B/V-Y5",
        "V-F1-B-Matched/V-F1","V-Y2-B-Matched/V-Y2","V-Y5-B-Matched/V-Y5",
        "V-Y6/V-Y5-Matched","V-Y7/V-Y5-Matched","V-Y6/V-YC","V-Y7/V-YC","V-SBEST/V-Y5",
        "V-WKNN/same-k-geometry","V-CKNN/same-k-geometry"};
    frozen["policies"] = std::move(policies);
    frozen["historical_fixed_k_diagnostics"] = std::move(historical_controls);
    Output(output / "apoferritin_identifiability_frozen_policy_manifest.json") << json::serialize(frozen) << '\n';
}

std::vector<ClassificationPrediction> PredictTransferVotes(const ClassificationDataset & test,
    std::span<const std::size_t> targets, const FoldTraining & fit, const VoteMeasure & measure,
    std::size_t k, bool group_weighted, double alpha, int jobs)
{
    if (!group_weighted && alpha == 0.) return PredictKnn(test, targets, fit, k, jobs);
    const auto metric = PackedMetric(fit.scaler, {1.,1.});
    const auto model = FitBlockKnn(fit, metric);
    if (!model) throw std::invalid_argument("Frozen voting model unavailable");
    const auto queries = PrepareFoldQueries(test, targets, fit.scaler, fit.transformation);
    const auto nearest = SearchBlockKnn(*model, metric, queries, k, jobs);
    std::vector<ClassificationPrediction> voted;
    voted.reserve(nearest.size());
    for (const auto & neighbors : nearest)
        voted.push_back(AdjustedDecision(BalanceVotes(*model, neighbors, k, measure, group_weighted, alpha)));
    return voted;
}

#include "GeometryReliabilityFreeze.inl"
#include "MissingnessFreeze.inl"

void PredictApoferritinTransfer(const fs::path & manifest, const fs::path & ledger, const fs::path & output, int jobs,
    const fs::path & frozen_path, const fs::path & external_manifest, const fs::path & external_ledger,
    bool fixed_k_diagnostic = false, std::string_view training_design = {}, const fs::path & replay_config = {},
    bool clean_reference = false)
{
    const auto frozen = ReadFrozenPolicy(frozen_path);
    const auto version = frozen.at("policy_version").to_number<int>();
    if ((version < 1 || version > 3) || frozen.at("biological_family").as_string() != "apoferritin")
        throw std::invalid_argument("Invalid frozen apoferritin policy");
    if (fixed_k_diagnostic && version != 3) throw std::invalid_argument("Fixed-k diagnostics require the v3 policy");
    const auto original = LoadTransferCohort(manifest, ledger, output / "training-audit", true, version == 3 && !fixed_k_diagnostic);
    CheckFrozenTraining(frozen, original);
    const auto * policies = &frozen.at(fixed_k_diagnostic ? "historical_fixed_k_diagnostics" : "policies").as_array();
    std::optional<TransferCohort> replay;
    std::optional<std::pair<double,unsigned>> stress_condition;
    const auto * reliability = frozen.if_contains("geometry_reliability");
    if (!training_design.empty())
    {
        if (!reliability || (training_design != "GS-D1" && training_design != "GS-D2"))
            throw std::invalid_argument("A frozen geometry reliability training variant is required");
        const auto & variants = reliability->as_object().at("stress_training").as_array();
        const auto digest = FileSha256(replay_config);
        const auto chosen = std::ranges::find_if(variants,[&](const auto & row) {
            return row.as_object().at("cohort_sha256").as_string() == digest;
        });
        if (chosen == variants.end()) throw std::invalid_argument("Stress-training cohort changed after policy freeze");
        const auto & state = chosen->as_object();
        stress_condition.emplace(state.at("sigma").to_number<double>(),state.at("seed").to_number<unsigned>());
        policies = &state.at(training_design).as_array();
        if (training_design == "GS-D2")
        {
            replay.emplace(ReadStressTraining(replay_config,output/"perturbed-training-audit"));
            if (StressTrainingSources(*replay) != state.at("sources"))
                throw std::invalid_argument("Stress-training Joint identities changed after policy freeze");
        }
    }
    if (reliability)
        VerifyReliabilityExternalLedger(reliability->as_object(),external_ledger,clean_reference ? std::nullopt : stress_condition);
    const auto & train = replay ? *replay : original;
    const auto test = LoadTransferCohort(external_manifest, external_ledger, output / "external-audit", false,
        version == 3 && !fixed_k_diagnostic, reliability && stress_condition && !clean_reference);
    RequireIndependentCohorts(train.data, test.data);
    if (fixed_k_diagnostic && std::ranges::any_of(test.tiers, [](const auto & tier) { return tier != "V1" && tier != "V2"; }))
        throw std::invalid_argument("Fixed-k retrospective diagnostics are limited to V-Historical");
    std::vector<std::size_t> training(train.data.samples.size()), targets(test.data.samples.size());
    std::iota(training.begin(), training.end(), std::size_t{});
    if (training_design == "GS-D1") training = StressRepresentativeTargets(original.data);
    std::iota(targets.begin(), targets.end(), std::size_t{});
    auto predictions = Output(output / "external_predictions.csv");
    auto report = Output(output / "external_source_results.csv");
    auto elements = Output(output / "external_element_results.csv");
    auto correction = Output(output / "external_correction_accounting.csv");
    std::optional<std::ofstream> candidate_report;
    if (reliability)
        candidate_report.emplace(Output(output/"geometry_reliability_external_candidates.csv"))
            << "task,policy,family,source,serial,true_class_candidate\n";
    predictions << "task,policy,tier,family,source,serial,element,eligible,prediction,p_C,p_N,p_O,p_S\n";
    report << "task,policy,tier,family,source,population,targets,eligible,predicted,e2e_ba,macro_f1,N_recall,S_recall,e2e_accuracy,raw_log_loss,brier,conditional_truth_candidate_available\n";
    elements << "task,policy,tier,family,source,population,element,support,eligible,predicted,correct,assigned,e2e_recall,precision,f1\n";
    correction << "task,policy,source,k,targets,corrected,introduced,both_correct,both_incorrect,failures\n";
    const auto regions = {std::string_view{"end-to-end"}, std::string_view{"common-qualified"}};
    const auto y1 = TransferLayout(test, "Y1", false);
    const auto y2 = TransferLayout(test, "Y2", false);
    const auto y5 = TransferLayout(test, "Y5", false);
    std::map<std::tuple<std::string, std::size_t, double>, std::vector<ClassificationPrediction>> geometry_votes;
    auto timings = Output(output / "external_prediction_timings.csv");
    timings << "task,policy,fit_and_prediction_seconds\n";
    std::vector<std::vector<std::size_t>> by_source(test.data.sources.size());
    for (const auto index : targets) by_source[test.data.samples[index].source_index].push_back(index);
    for (const auto & policy : *policies)
    {
        const auto & row = policy.as_object();
        const auto name = json::value_to<std::string>(row.at("name"));
        const auto task = json::value_to<std::string>(row.at("task"));
        const auto rep = json::value_to<std::string>(row.at("representation"));
        const auto robust = row.at("robust").as_bool();
        const auto k = row.at("k").to_number<std::size_t>();
        if ((task != "CNO" && task != "CNOS") || row.at("scaler").as_string() != "S0" ||
            std::ranges::find(kKnnCandidates, k) == kKnnCandidates.end())
            throw std::invalid_argument("Unsupported frozen task, scaler or k");
        std::vector<Element> classes{Element::CARBON, Element::NITROGEN, Element::OXYGEN};
        if (task == "CNOS") classes.push_back(Element::SULFUR);
        const auto clock = Clock::now();
        const auto train_layout = TransferLayout(train, rep, robust);
        auto test_layout = TransferLayout(test, rep, robust);
        std::vector<ClassificationPrediction> voted;
        std::vector<bool> candidate_truth;
        double geometry_alpha{};
        if (row.if_contains("kg"))
        {
            const auto train_blocks = TransferBlocks(train, rep);
            const auto test_blocks = TransferBlocks(test, rep);
            const auto chosen = TransferBlockCandidate(row);
            geometry_alpha = chosen.alpha;
            test_layout = test_blocks.ForMask(BlockMask(chosen.weights));
            voted = ApplyTransferBlock(train_blocks, test_blocks, training, targets, classes, chosen, jobs,
                candidate_truth, version >= 2 ? &row.at("block_preprocessing") : nullptr);
        }
        else
        {
            const auto fitted = PrepareFoldTraining(train_layout, training, classes);
            if (row.at("preprocessing") != FrozenPreprocessing(fitted))
                throw std::invalid_argument("Training preprocessing disagrees with frozen state: " + task + "/" + name);
            if (row.contains("alpha") || row.contains("vote_measure"))
            {
                const auto plain = FitVoteMeasure(train_layout, fitted, false);
                const auto grouped = FitVoteMeasure(train_layout, fitted, true);
                if (row.at("vote_measure") != BalanceState(plain, grouped))
                    throw std::invalid_argument("Training vote measure disagrees with frozen state: " + task + "/" + name);
                const auto weight = row.at("group_weighted").as_bool();
                const auto alpha = row.at("alpha").to_number<double>();
                voted = PredictTransferVotes(test_layout, targets, fitted, weight ? grouped : plain, k, weight, alpha, jobs);
            }
            else voted = PredictKnn(test_layout, targets, fitted, k, jobs);
        }
        timings << task << ',' << name << ',' << std::chrono::duration<double>(Clock::now() - clock).count() << '\n';
        const auto geometry_key = std::tuple{task, k, geometry_alpha};
        if (name == "V-F1") geometry_votes.emplace(geometry_key, voted);
        if (!geometry_votes.contains(geometry_key))
        {
            const auto f1 = TransferLayout(train, "F1", false);
            const auto query = TransferLayout(test, "F1", false);
            const auto fit = PrepareFoldTraining(f1, training, classes);
            const auto measure = geometry_alpha == 0. ? VoteMeasure{} : FitVoteMeasure(f1, fit, false);
            geometry_votes.emplace(geometry_key, PredictTransferVotes(query, targets, fit, measure, k, false, geometry_alpha, jobs));
        }
        const auto & geometry = geometry_votes.at(geometry_key);
        std::vector<ClassificationPrediction> source_predictions;
        for (std::size_t j = 0; j < by_source.size(); ++j)
        {
            CorrectionCounts corrected;
            const auto & source = test.data.sources[j];
            for (const auto i : by_source[j])
            {
                const auto & sample = test.data.samples[i];
                const auto label = ClassIndex(classes, sample.element);
                if (!label) continue;
                corrected.Add(*label, geometry[i].predicted_class, voted[i].predicted_class);
                if (candidate_report && !candidate_truth.empty())
                    *candidate_report << task << ',' << name << ',' << source.validation_group << ',' << source.model_key
                        << ',' << sample.local_features.serial_id << ',' << candidate_truth[i] << '\n';
                predictions << task << ',' << name << ',' << test.tiers[j] << ',' << source.validation_group << ','
                    << source.model_key << ',' << sample.local_features.serial_id << ',' << Label(sample.element) << ','
                    << EligibleFeatures(test_layout, i) << ',';
                if (voted[i].predicted_class) predictions << Label(classes[*voted[i].predicted_class]);
                for (std::size_t c = 0; c < 4; ++c)
                {
                    predictions << ',';
                    if (c < voted[i].probabilities.size()) predictions << voted[i].probabilities[c];
                }
                predictions << '\n';
            }
            correction << task << ',' << name << ',' << source.model_key << ',' << k << ',' << corrected.target << ','
                << corrected.corrected << ',' << corrected.introduced << ',' << corrected.both_correct << ','
                << corrected.both_incorrect << ',' << corrected.failures << '\n';
            for (const auto population : regions)
            {
                std::vector<std::size_t> indices;
                source_predictions.clear();
                for (const auto i : by_source[j])
                {
                    if (population == "common-qualified" &&
                        (!EligibleFeatures(y1, i) || !EligibleFeatures(y2, i) || !EligibleFeatures(y5, i) ||
                         (version == 3 && !fixed_k_diagnostic && !TailFor(test.scopes, test.data.samples[i]).difference.value))) continue;
                    indices.push_back(i);
                    source_predictions.push_back(voted[i]);
                }
                const auto observations = EvaluationObservations(test_layout, classes, indices, source_predictions);
                const auto score = ComputeClassificationMetrics(observations, classes.size());
                const auto tags = [&](std::ostream & stream) -> std::ostream & {
                    return stream << task << ',' << name << ',' << test.tiers[j] << ',' << source.validation_group
                        << ',' << source.model_key << ',' << population;
                };
                tags(report) << ',' << score.target << ',' << score.eligible << ',' << score.predicted << ',';
                Value(report, score.end_to_end_balanced_accuracy); report << ',';
                Value(report, score.macro_f1); report << ',';
                Value(report, score.elements[1].end_to_end_recall); report << ',';
                if (classes.size() == 4) Value(report, score.elements[3].end_to_end_recall);
                report << ',';
                Value(report, score.end_to_end_accuracy);
                report << ',';
                if (score.infinite_log_loss) report << "inf";
                else Value(report, score.log_loss);
                report << ',';
                Value(report, score.brier);
                report << ',';
                if (!candidate_truth.empty())
                    report << std::ranges::count_if(indices, [&](auto i) { return candidate_truth[i]; });
                report << '\n';
                for (std::size_t c = 0; c < classes.size(); ++c)
                {
                    const auto & e = score.elements[c];
                    tags(elements) << ',' << Label(classes[c]) << ',' << e.support << ',' << e.eligible << ','
                        << e.predicted << ',' << e.true_positive << ',' << e.assigned << ',';
                    Value(elements, e.end_to_end_recall);
                    elements << ',';
                    Value(elements, e.precision);
                    elements << ',';
                    Value(elements, e.f1);
                    elements << '\n';
                }
            }
        }
    }
}

#include "FixedUnsharpenedSources.inl"
#include "FixedUnsharpenedEvidence.inl"
#include "FixedUnsharpenedStudy.inl"
#include "FixedUnsharpenedFolds.inl"

} // namespace

int main(int argc, char ** argv)
{
    try
    {
        if (argc < 5 || argc > 14)
            throw std::invalid_argument("Usage: classification_signal_representation INPUT OUTPUT JOBS REVISION "
                "[--audit-only | --fixed-targets | --fixed-evidence JOINT_PLAN | "
                "--fixed-baseline EVIDENCE HISTORICAL_POLICY [BASELINE_FREEZE] | "
                "--fixed-baseline-candidates EVIDENCE HISTORICAL_POLICY BASELINE_FREEZE | "
                "--fixed-folds EVIDENCE HISTORICAL_POLICY BASELINE_FREEZE | "
                "--simulation [EXTRA_SIMULATIONS] | --geometry-pair PERTURBED_MANIFEST | "
                "--apoferritin-baseline AUDITED_COHORT | --apoferritin-relative AUDITED_COHORT | "
                "--apoferritin-bounded AUDITED_COHORT | --apoferritin-simulation [EXTRA_SIMULATIONS] | "
                "--apoferritin-scaling AUDITED_COHORT PERTURBATIONS | "
                "--apoferritin-scaling-simulation EXTRA_SIMULATIONS PERTURBATIONS | "
                "--apoferritin-freeze AUDITED_COHORT | --apoferritin-close-policy AUDITED_COHORT PREVIOUS_POLICY | "
                "--apoferritin-same-k AUDITED_COHORT PREVIOUS_POLICY | "
                "--apoferritin-neighbor-audit AUDITED_COHORT PREVIOUS_POLICY [HOMOLOGOUS_SITES] | "
                "--apoferritin-neighbor-audit-external AUDITED_COHORT PREVIOUS_POLICY EXTERNAL_MANIFEST EXTERNAL_AUDIT [HOMOLOGOUS_SITES] | "
                "--apoferritin-balanced AUDITED_COHORT PREVIOUS_POLICY HOMOLOGOUS_SITES | "
                "--apoferritin-observed AUDITED_COHORT PREVIOUS_POLICY | --observed-simulation | "
                "--apoferritin-integrated AUDITED_COHORT PREVIOUS_POLICY | "
                "--apoferritin-geometry-stress AUDITED_COHORT PREVIOUS_POLICY PERTURBATION_EVIDENCE | "
                "--apoferritin-multiscale-stress AUDITED_COHORT PREVIOUS_POLICY REPLAY_COHORT | "
                "--missingness-controlled AUDITED_COHORT PREVIOUS_POLICY | "
                "--missingness-stress AUDITED_COHORT PREVIOUS_POLICY REPLAY_COHORT | "
                "--missingness-freeze AUDITED_COHORT HISTORICAL_FREEZE COHORT_025 COHORT_05 | "
                "--missingness-external AUDITED_COHORT HISTORICAL_FREEZE MISSINGNESS_FREEZE EXTERNAL_DATA "
                "EXTERNAL_AUDIT DESIGN [REPLAY_COHORT|none [V5_SOURCE_LOCK]] | "
                "--observed-geometry-stress SHIFTED_SIMULATION | --matched-fit-classification | "
                "--physical-elemental-classification | "
                "--geometry-reliability-simulation | --geometry-reliability-apoferritin AUDIT FROZEN_V3 | "
                "--apoferritin-research-freeze AUDITED_COHORT V2_POLICY INTEGRATED_SELECTION BALANCED_RESULTS | "
                "--geometry-reliability-freeze AUDITED_COHORT PREVIOUS_POLICY V4_REGISTRY STRESS_DESIGN | "
                "--geometry-reliability-gs-d1|--geometry-reliability-gs-d2|--geometry-reliability-clean-reference AUDITED_COHORT FROZEN EXTERNAL_DATA EXTERNAL_AUDIT REPLAY_COHORT | "
                "--apoferritin-external AUDITED_COHORT FROZEN_POLICY "
                "EXTERNAL_MANIFEST EXTERNAL_AUDIT]");
        int jobs{};
        const std::string_view count(argv[3]);
        const auto [end, error] = std::from_chars(count.begin(), count.end(), jobs);
        if (error != std::errc{} || end != count.end() || jobs < 1 || jobs > 4)
            throw std::invalid_argument("JOBS must be between one and four.");
        Eigen::setNbThreads(1);
        fs::create_directories(argv[2]);
        const std::string_view mode = argc >= 6 ? argv[5] : "";
        if (mode == "--fixed-targets" && argc == 6)
            WriteFixedTargets(argv[1], argv[2]);
        else if (mode == "--fixed-evidence" && argc == 7)
            PrepareFixedEvidence(argv[1], argv[6], argv[2]);
        else if ((mode == "--fixed-baseline" && (argc == 8 || argc == 9)) ||
                 (mode == "--fixed-baseline-candidates" && argc == 9))
            RunFixedBaseline(argv[1],argv[6],argv[7],argv[2],argv[4],jobs,argc == 9 ? fs::path(argv[8]) : fs::path{},
                mode == "--fixed-baseline-candidates");
        else if (mode == "--fixed-folds" && argc == 9)
            RunFixedFolds(argv[1],argv[6],argv[7],argv[2],argv[8],jobs);
        else if (mode == "--apoferritin-freeze" && argc == 7)
            FreezeApoferritinPolicy(argv[1], argv[6], argv[2], jobs, argv[4]);
        else if (mode == "--apoferritin-close-policy" && argc == 8)
            CloseApoferritinPolicy(argv[1], argv[6], argv[2], argv[7], argv[4]);
        else if (mode == "--apoferritin-same-k" && argc == 8)
            CompareSignalAtSameK(argv[1], argv[6], argv[2], argv[7], argv[4], jobs);
        else if (mode == "--apoferritin-neighbor-audit" && (argc == 8 || argc == 9))
            AuditApoferritinNeighbors(argv[1], argv[6], argv[2], argv[7], jobs, argc == 9 ? fs::path(argv[8]) : fs::path{});
        else if (mode == "--apoferritin-neighbor-audit-external" && (argc == 10 || argc == 11))
            AuditApoferritinNeighbors(argv[1], argv[6], argv[2], argv[7], jobs,
                argc == 11 ? fs::path(argv[10]) : fs::path{}, argv[8], argv[9]);
        else if (mode == "--apoferritin-balanced" && argc == 9)
            StudyBalancedApoferritin(argv[1], argv[6], argv[2], argv[7], argv[8], argv[4], jobs);
        else if (mode == "--apoferritin-observed" && argc == 8)
            StudyObservedSignal(argv[1], argv[2], jobs, argv[6], argv[7]);
        else if (mode == "--observed-simulation" && argc == 6)
            StudyObservedSignal(argv[1], argv[2], jobs);
        else if (mode == "--apoferritin-integrated" && argc == 8)
            StudyIntegratedApoferritin(argv[1], argv[6], argv[2], argv[7], argv[4], jobs);
        else if (mode == "--apoferritin-geometry-stress" && argc == 9)
            ApoferritinGeometryStress(argv[1], argv[6], argv[7], argv[8], argv[2], jobs);
        else if (mode == "--apoferritin-multiscale-stress" && argc == 9)
            MultiScaleGeometryStress(argv[1], argv[6], argv[7], argv[8], argv[2], jobs);
        else if (mode == "--missingness-controlled" && argc == 8)
            ControlledMissingness(argv[1],argv[6],argv[7],argv[2],jobs);
        else if (mode == "--missingness-stress" && argc == 9)
            MultiScaleGeometryStress(argv[1],argv[6],argv[7],argv[8],argv[2],jobs,true);
        else if (mode == "--matched-fit-classification" && argc == 6)
            EvaluateMatchedFit(argv[1],argv[2],jobs);
        else if (mode == "--physical-elemental-classification" && argc == 6)
            EvaluatePhysicalSignal(argv[1],argv[2],jobs);
        else if (mode == "--geometry-reliability-simulation" && argc == 6)
            StudyReliabilityQueries(argv[1],argv[2],jobs);
        else if (mode == "--geometry-reliability-apoferritin" && argc == 8)
            StudyReliabilityQueries(argv[1],argv[2],jobs,argv[6],argv[7]);
        else if (mode == "--observed-geometry-stress" && argc == 7)
            SyntheticGeometryStress(argv[1], argv[6], argv[2], jobs);
        else if (mode == "--apoferritin-research-freeze" && argc == 10)
            FreezeIdentifiabilityPolicy(argv[1], argv[6], argv[2], argv[7], argv[8], argv[9], argv[4]);
        else if (mode == "--geometry-reliability-freeze" && argc == 10)
            FreezeGeometryReliability(argv[1],argv[6],argv[7],argv[8],argv[9],argv[2],argv[4]);
        else if (mode == "--missingness-freeze" && argc == 10)
            FreezeMissingness(argv[1],argv[6],argv[7],argv[8],argv[9],argv[2],argv[4]);
        else if (mode == "--missingness-external" && argc >= 12)
            ReplayFrozenMissingness(argv[1],argv[6],argv[7],argv[8],argv[9],argv[10],argv[11],
                argc >= 13 ? fs::path(argv[12]) : fs::path{},argv[2],jobs,
                argc == 14 ? fs::path(argv[13]) : fs::path{});
        else if ((mode == "--geometry-reliability-gs-d1" || mode == "--geometry-reliability-gs-d2" ||
            mode == "--geometry-reliability-clean-reference") && argc == 11)
            PredictApoferritinTransfer(argv[1],argv[6],argv[2],jobs,argv[7],argv[8],argv[9],
                false,mode.ends_with("d2") ? "GS-D2" : "GS-D1",argv[10],mode.ends_with("reference"));
        else if (mode == "--apoferritin-external" && argc == 10)
            PredictApoferritinTransfer(argv[1], argv[6], argv[2], jobs, argv[7], argv[8], argv[9]);
        else if (mode == "--apoferritin-external-same-k" && argc == 10)
            PredictApoferritinTransfer(argv[1], argv[6], argv[2], jobs, argv[7], argv[8], argv[9], true);
        else if (mode == "--simulation" && argc <= 7)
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

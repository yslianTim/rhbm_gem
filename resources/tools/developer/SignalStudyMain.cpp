#include "SignalStudy.hpp"
#include "MatchedFitSignalStudy.hpp"
#include "DerivedSignalStudy.hpp"
#include "GeometryStudy.hpp"
#include "ObservedSignalStudy.hpp"
#include "CoordinateReplay.hpp"
#include "core/classifier/ClassificationEvaluation.hpp"
#include "core/estimator/joint_component/ContributorReconstruction.hpp"
#include "core/estimator/joint_component/JointComponentEstimator.hpp"

#include <rhbm_gem/core/CommandSystem.hpp>
#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/io/ModelMapFileIO.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>

#include <boost/json.hpp>

#include <charconv>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>

namespace {

using namespace rhbm_gem;
using namespace rhbm_gem::core;
using namespace rhbm_gem::core::classifier;
using namespace rhbm_gem::core::classifier::study;
namespace fs = std::filesystem;
namespace json = boost::json;
using Clock = std::chrono::steady_clock;

double Seconds(Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

std::ofstream Open(const fs::path & path)
{
    std::ofstream stream;
    stream.exceptions(std::ios::failbit | std::ios::badbit);
    stream.open(path);
    stream << std::setprecision(std::numeric_limits<double>::max_digits10);
    return stream;
}

template<class T>
void Optional(std::ostream & stream, std::optional<T> value)
{
    if (value && std::isfinite(*value)) stream << *value;
}

std::string_view Label(Element element) { return ChemicalDataHelper::GetLabel(element); }

void WriteBlindModel(const fs::path & path, std::span<const SignalSite> sites)
{
    auto out = Open(path);
    out << "data_signal\n_refine.ls_d_res_high 1.50\nloop_\n_atom_site.group_PDB\n_atom_site.id\n"
        "_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.pdbx_PDB_model_num\n"
        << std::fixed << std::setprecision(3);
    for (std::size_t i = 0; i < sites.size(); ++i)
        out << "ATOM " << i + 1 << " C CA . ALA A " << i + 1 << ' '
            << sites[i].position[0] << ' ' << sites[i].position[1] << ' '
            << sites[i].position[2] << " 1.0 10.0 1\n";
    out << "#\n";
}

double ResponseRmse(const SignalCondition & condition, const SignalSite & site, const SignalSite & fitted, double scale)
{
    const auto neutral = condition.response == Response::NeutralFiveGaussian ?
        std::optional{NeutralPotential(condition.neutral_blur)} : std::nullopt;
    double squared{};
    for (int i = 0; i <= 50; ++i)
    {
        const double r = i * .05;
        const double delta = SignalValue(Response::Matched, fitted, r*r) -
            scale * SignalValue(condition.response, site, r*r, neutral ? &*neutral : nullptr);
        squared += delta * delta;
    }
    return std::sqrt(squared / 51.);
}

void WriteEvaluation(std::ostream & out, std::ostream & tuning, std::ostream & preprocessing,
    const ClassificationDataset & data, std::string_view condition, std::string_view population,
    FeatureRepresentation rep, TransformationPolicy transform, int jobs)
{
    const auto evaluation = EvaluateClassification(data, {kSignalElements.begin(), kSignalElements.end()},
        jobs, true, rep, nullptr, transform);
    const auto prefix = [&](std::ostream & stream) -> std::ostream & {
        return stream << condition << ',' << population << ',' << RepresentationName(rep) << ',' << TransformationName(transform);
    };
    for (const auto & result : evaluation.results)
    {
        const auto & m = result.metrics;
        prefix(out) << ',' << evaluation.groups[result.group].id << ',' << ClassifierName(result.method)
            << ',' << PriorName(result.method, result.prior) << ',' << result.k << ',' << m.target
            << ',' << m.complete << ',' << m.eligible << ',' << m.predicted << ',';
        Optional(out, m.balanced_accuracy);
        out << ',';
        Optional(out, m.end_to_end_balanced_accuracy);
        out << ',';
        Optional(out, m.macro_f1);
        for (const auto & e : m.elements)
            out << ',' << e.true_positive << ',' << e.support << ',' << e.predicted << ',' << e.assigned;
        out << ',' << result.tuning_status << ',' << result.failure << '\n';
    }
    for (const auto & candidate : evaluation.candidates)
    {
        prefix(tuning) << ',' << evaluation.groups[candidate.outer].id << ','
            << evaluation.groups[candidate.inner].id << ',' << ClassifierName(candidate.method) << ','
            << PriorName(candidate.method, candidate.prior) << ',' << candidate.k << ',';
        Optional(tuning, candidate.alpha); tuning << ',';
        Optional(tuning, candidate.lambda); tuning << ',';
        Optional(tuning, candidate.balanced_accuracy); tuning << ',' << candidate.failure << '\n';
    }
    for (const auto & state : evaluation.preprocessing)
    {
        json::array columns;
        for (const auto i : FeatureIndices(rep))
        {
            const auto & col = state.scaler.columns[i];
            const auto & transform_col = state.transformation.columns[i];
            columns.push_back(json::object{{"feature", kLocalFittingFeatureNames[i]}, {"active", col.active},
                {"exponent", col.exponent}, {"lower", static_cast<double>(col.lower)},
                {"upper", static_cast<double>(col.upper)}, {"denominator", static_cast<double>(col.denominator)},
                {"zero_mad_fallback", col.zero_mad_fallback}, {"operation", NonlinearFunctionName(transform_col.function)},
                {"transform_scale", json::value_from(transform_col.scale)}});
        }
        preprocessing << json::serialize(json::object{{"condition",condition},{"population",population},
            {"representation",RepresentationName(rep)},{"transformation",TransformationName(transform)},
            {"outer",evaluation.groups[state.outer].id},{"inner",state.inner ? json::value(evaluation.groups[*state.inner].id) : json::value{}},
            {"training_rows",state.training_rows},{"failure",state.failure},{"columns",std::move(columns)}}) << '\n';
    }
}

void WriteConditionShift(std::ostream & out, const ClassificationDataset & baseline, const ClassificationDataset & test,
    std::string_view train_name, std::string_view test_name, int jobs)
{
    const std::vector<Element> classes(kSignalElements.begin(), kSignalElements.end());
    const auto test_groups = BuildIndependentGroups(test);
    for (const auto policy : {TransformationPolicy::T0, TransformationPolicy::T2})
    {
        const auto selection = EvaluateClassification(baseline, classes, jobs, false, FeatureRepresentation::F5, nullptr, policy);
        for (const auto & result : selection.results)
        {
            if (result.method != Classifier::Knn) continue;
            const auto & group = selection.groups[result.group].id;
            const auto found = std::ranges::find(test_groups, group, &IndependentGroup::id);
            if (found == test_groups.end()) throw std::runtime_error("Missing held-out simulation parent.");
            const auto & targets = found->samples;
            const auto & fold = selection.folds[result.group].outer;
            const auto training = PrepareFoldTraining(baseline, fold.training, classes, FeatureRepresentation::F5, policy);
            std::vector<ClassificationPrediction> predictions(targets.size());
            if (training.failure.empty())
            {
                const auto model = KnnClassifier::Fit(training.features, training.labels, training.sample_indices,
                    training.scaler.dimensions, classes.size());
                const auto queries = PrepareFoldQueries(test, targets, training.scaler, training.transformation);
                for (std::size_t i = 0; i < queries.size(); ++i)
                    if (queries[i].features) predictions[i] = model.Predict(*queries[i].features, result.k);
            }
            const auto m = ComputeClassificationMetrics(EvaluationObservations(test, classes, targets, predictions), classes.size());
            out << train_name << ',' << test_name << ",F5," << TransformationName(policy) << ',' << group
                << ',' << result.k << ',' << m.target << ',' << m.predicted << ',';
            Optional(out, m.balanced_accuracy); out << ',';
            Optional(out, m.end_to_end_balanced_accuracy); out << ',' << training.failure << '\n';
        }
    }
}

constexpr std::array kRatioConditions{
    SignalCondition{"width-0.8",1.8,.5,0,1.,1,true,false,Response::Matched,.8},
    SignalCondition{"width-1.25",1.8,.5,0,1.,1,true,false,Response::Matched,1.25},
    SignalCondition{"neutral-blur-0.45",1.8,.5,0,1.,1,false,false,Response::NeutralFiveGaussian,1.,.45},
    SignalCondition{"neutral-blur-0.75",1.8,.5,0,1.,1,false,false,Response::NeutralFiveGaussian,1.,.75},
    SignalCondition{"neutral-half",1.8,.5,0,.5,1,false,false,Response::NeutralFiveGaussian},
    SignalCondition{"neutral-double",1.8,.5,0,2.,1,false,false,Response::NeutralFiveGaussian},
    SignalCondition{"neutral-normalized",1.8,.5,0,1.,1,false,true,Response::NeutralFiveGaussian},
    SignalCondition{"neutral-normalized-half",1.8,.5,0,.5,1,false,true,Response::NeutralFiveGaussian},
    SignalCondition{"neutral-normalized-double",1.8,.5,0,2.,1,false,true,Response::NeutralFiveGaussian}
};

constexpr std::array kPerturbedConditions{
    SignalCondition{"P-M0",1.8,.5,0,1,0}, SignalCondition{"P-M1"},
    SignalCondition{"P-M2",1.8,.5,0,1,2},
    SignalCondition{"P-U-neutral",1.8,.5,0,1,1,false,false,Response::NeutralFiveGaussian}
};

double SpatialResponseRmse(const SignalCondition & condition, const SignalSite & truth, const SignalSite & fit,
    double scale)
{
    const auto spacing = condition.spacing;
    const auto neutral = condition.response == Response::NeutralFiveGaussian ?
        std::optional{NeutralPotential(condition.neutral_blur)} : std::nullopt;
    std::array<int,3> first{}, last{};
    for (std::size_t i = 0; i < 3; ++i)
    {
        first[i] = static_cast<int>(std::ceil((truth.position[i] - kSignalCutoff) / spacing));
        last[i] = static_cast<int>(std::floor((truth.position[i] + kSignalCutoff) / spacing));
    }
    double squared{};
    std::size_t count{};
    for (int z = first[2]; z <= last[2]; ++z)
    for (int y = first[1]; y <= last[1]; ++y)
    for (int x = first[0]; x <= last[0]; ++x)
    {
        const auto point = simulation::GridPosition({x,y,z}, {spacing,spacing,spacing}, {0.,0.,0.});
        const auto original_radius_squared = simulation::SupportSquare(point, truth.position);
        if (original_radius_squared > kSignalCutoff * kSignalCutoff) continue;
        const auto predicted = SignalValue(Response::Matched, fit, simulation::SupportSquare(point, fit.position));
        const auto observed = scale * SignalValue(condition.response, truth, original_radius_squared, neutral ? &*neutral : nullptr);
        const double delta = predicted - observed;
        squared += delta * delta;
        ++count;
    }
    return std::sqrt(squared / static_cast<double>(count));
}

#include "MatchedFitSignalStudy.inl"
#include "PhysicalSignalStudy.inl"

void Run(const fs::path & output, int jobs, std::string_view revision, std::span<const SignalCondition> experiment,
    std::optional<std::pair<double,unsigned>> perturbation = std::nullopt, const MatchedFitShapes * fixture = nullptr,
    bool elemental = false)
{
    std::optional<std::ofstream> physical;
    if (fixture)
        physical.emplace(Open(output / "matched_fit_physical_pairs.csv")) <<
            "condition,parent,serial,shape_a,shape_b,support,true_distance,baseline_norm,both_accepted,interior,"
            "A_scaled_difference,tau_scaled_difference,C_scaled_difference,fitted_distance,residual_distance,"
            "true_contrast,parameter_equivalent,physical_qualified\n";
    std::optional<std::ofstream> oracle;
    if (elemental)
    {
        physical.emplace(Open(output / "physical_response_distances.csv")) <<
            "condition,parent,serial,element_a,element_b,support,both_accepted,interior,"
            "true_distance,baseline_norm,fitted_distance,residual_distance,d_A,d_tau,d_C\n";
        oracle.emplace(Open(output / "physical_oracle_peeling.csv")) <<
            "condition,key,serial,signal_support,tail_support,estimated,oracle,fitted,oracle_minus_fitted,failure\n";
    }
    auto truth = Open(output / "signal_simulation_truth.csv");
    truth << "condition,parent,rotation,key,serial,signal_class,analysis_element,x,y,z,A,tau,C,grid,noise,scale,normalized\n";
    auto recovery = Open(output / "signal_parameter_recovery.csv");
    recovery << "condition,key,parent,serial,signal_class,normalization_divisor,joint_qualified,complete,conditioning,"
        "reconstruction,width_state,truth_width_state,true_A,true_tau,true_C,estimated_A,estimated_tau,estimated_C,"
        "error_A,error_tau,error_C,relative_A,relative_tau,relative_C\n";
    auto response = Open(output / "signal_response_recovery.csv");
    response << "condition,key,parent,serial,radial_rmse,true_center,fitted_center,neighbors,nearest,"
        "original_rows,support_incidences,shared_support_rows,components,fitting_rows,normalized_half_rss,sampled_rmse\n";
    std::optional<std::ofstream> centers;
    if (perturbation)
    {
        centers.emplace(Open(output / "geometry_degraded_feature_shift.csv"));
        *centers << "condition,key,serial,dx,dy,dz,radial_rmse,common_clean_grid_spatial_rmse\n";
    }
    auto scores = Open(output / "signal_condition_group_results.csv");
    scores << "condition,population,representation,transformation,group,method,prior,k,generated,complete,eligible,"
        "predicted,ba,end_to_end_ba,macro_f1";
    for (const auto e : kSignalElements) scores << ",correct_" << Label(e) << ",support_" << Label(e)
        << ",predicted_" << Label(e) << ",assigned_" << Label(e);
    scores << ",selection,failure\n";
    auto tuning = Open(output / "signal_candidates.csv");
    tuning << "condition,population,representation,transformation,outer,inner,method,prior,k,alpha,lambda,ba,failure\n";
    auto preprocessing = Open(output / "signal_preprocessing.jsonl");
    auto persisted = Open(output / "signal_run_fingerprints.jsonl");
    auto cross_condition = Open(output / "signal_cross_condition_group_results.csv");
    cross_condition << "training_condition,test_condition,representation,transformation,held_out_parent,k,generated,predicted,ba,end_to_end_ba,failure\n";
    const auto database = output / "signal.sqlite";
    json::array conditions;
    std::optional<ClassificationDataset> matched_baseline, normalized_baseline;
    double generation_seconds{}, fitting_seconds{}, loading_seconds{};
    for (const auto & condition : experiment)
    {
        const bool matched = !fixture && condition.response == Response::Matched;
        const auto neutral = condition.response == Response::NeutralFiveGaussian ?
            std::optional{NeutralPotential(condition.neutral_blur)} : std::nullopt;
        auto directory = output / condition.name;
        fs::create_directories(directory);
        ClassificationDataset estimated, ideal, geometry;
        ideal.population = geometry.population = ClassificationDataset::Population::ReferenceFeatures;
        const std::string_view response_name = fixture ? "jacobian-null-radial-shape" : matched ? "matched" :
            condition.response == Response::CoreTail ? "phenomenological-core-tail" : "neutral-Peng-five-Gaussian";
        conditions.push_back(json::object{{"name",condition.name},{"response",response_name},{"neighbor_distance",condition.distance},
            {"spacing",condition.spacing},{"noise_rms_fraction",condition.noise},{"scale",condition.scale},{"offset",0.},
            {"simulation_flag",!condition.normalized},{"width_variation",condition.width_variation},{"control",condition.control},
            {"width_scale",condition.width_scale},{"neutral_blur",condition.neutral_blur}});
        for (unsigned parent = 0; parent < kSignalParents; ++parent)
        {
            const auto group = "parent-" + std::to_string(parent);
            const auto clean_model = directory / (group + ".cif");
            auto model_path = clean_model;
            std::array<MatchedFitCounterfactual,kSignalSites> counterfactuals;
            WriteBlindModel(clean_model, fixture || elemental ?
                MatchedFitSites(condition,parent,0) : SignalSites(condition,parent,0));
            if (perturbation && perturbation->first > 0.)
            {
                model_path = directory / (group + "-analysis.cif");
                WritePerturbedCif(clean_model, model_path, perturbation->first, perturbation->second, parent);
            }
            for (unsigned rotation = 0; rotation < kSignalRotations; ++rotation)
            {
                const auto started = Clock::now();
                const auto sites = fixture || elemental ?
                    MatchedFitSites(condition,parent,rotation) : SignalSites(condition,parent,rotation);
                const auto key = std::string(condition.name) + "-" + group + "-r" + std::to_string(rotation);
                const auto map_path = directory / (key + ".map");
                auto map_condition = condition;
                if (fixture) map_condition.scale = 1.;
                const auto map = fixture ? SignalMap(map_condition,sites,parent,rotation,[&](const auto & site,double square) {
                    return MatchedFitResponse(site,square,condition.scale,*fixture);
                }) : elemental ? SignalMap(condition,sites,parent,0,[&](const auto & site,double square) {
                    return PhysicalResponse(condition,site,square,*neutral)/condition.scale;
                }) : SignalMap(condition, sites, parent, rotation);
                WriteMap(map_path, map);
                generation_seconds += Seconds(started);
                PotentialAnalysisRequest request;
                request.database_path = database;
                request.model_file_path = model_path;
                request.map_file_path = map_path;
                request.selected_chain_ids = {"A"};
                request.saved_key_tag = key;
                request.simulation_flag = !condition.normalized;
                request.simulated_map_resolution = 1.5;
                request.job_count = jobs;
                request.verbosity = 0;
                const auto fit_start = Clock::now();
                const auto result = RunCommand(request);
                fitting_seconds += Seconds(fit_start);
                if (!result.succeeded)
                {
                    for (const auto & issue : result.issues) std::cerr << key << ' ' << issue.message << '\n';
                    throw std::runtime_error("Failed to persist simulation fit: " + key);
                }
                const auto load_start = Clock::now();
                const DataRepository repository(database, DataRepository::Access::ReadOnly);
                const auto model = repository.LoadModel(key);
                const auto & joint = *model->GetAnalysisView().GetJointResult();
                ClassificationSource source;
                source.database = database;
                source.model_key = key;
                source.validation_group = source.map_family = group;
                auto samples = BuildClassificationSamples(*model, source, estimated.sources.size());
                const auto g = ComputeGeometry(CaptureGeometry(*model));
                loading_seconds += Seconds(load_start);
                const auto & metadata = joint.metadata;
                const auto divisor = metadata.map_normalization->divisor;
                const auto fit_scale = (fixture ? 1. : condition.scale) / divisor;
                const bool width_available = std::ranges::any_of(joint.evidence, [](const auto & check) {
                    return check.name == "global-width-calibration" && check.status == JointCheckStatus::Passed;
                });
                const auto bounds = width_available ? std::optional{core::detail::AcceptedWidthBounds(joint)} : std::nullopt;
                auto sampled_map = ReadMap(map_path);
                if (condition.normalized) sampled_map->MapValueArrayNormalization();
                const auto support = BuildJointProblem(*sampled_map, *model);
                const auto & original = support.OriginalInput();
                if (fixture || elemental)
                {
                    const auto accepted = ExtractJointSignal(joint);
                    for (std::size_t i = 0; i < original.atom_ids.size(); ++i)
                    {
                        const int serial = std::stoi(original.atom_ids[i]);
                        auto & row = counterfactuals.at(static_cast<std::size_t>(serial-1));
                        std::vector<double> squares;
                        std::vector<std::string> identities;
                        for (const auto & incidence : original.support[i])
                        {
                            squares.push_back(incidence.squared_distance);
                            identities.push_back(original.row_ids.at(incidence.row));
                        }
                        if (rotation == 0)
                        {
                            row.support = std::move(squares);
                            row.rows = std::move(identities);
                        }
                        else if (squares != row.support || identities != row.rows)
                            throw std::runtime_error("Matched-fit source changed original observation support");
                        if (const auto found = accepted.points.find(serial); found != accepted.points.end())
                        {
                            auto point = found->second;
                            if (elemental) { point.amplitude *= divisor; point.charge *= divisor; }
                            row.fits[sites.at(static_cast<std::size_t>(serial-1)).label] = point;
                        }
                        if (elemental)
                            WritePhysicalOracle(*oracle,condition,key,*model->FindAtomPtr(serial),joint,
                                accepted,sites,*neutral,divisor);
                    }
                }
                std::vector<unsigned> multiplicity(original.row_ids.size());
                std::size_t incidences{};
                for (const auto & contributor : original.support)
                    for (const auto & incidence : contributor) { ++multiplicity[incidence.row]; ++incidences; }
                const auto shared = std::ranges::count_if(multiplicity, [](unsigned n) { return n > 1; });
                const auto sampled_rmse = joint.objective && !joint.fitting_row_ids.empty() ? std::optional{
                    joint.observation_scale * std::sqrt(2 * *joint.objective / static_cast<double>(joint.fitting_row_ids.size()))} :
                    std::nullopt;
                json::array unavailable_checks;
                for (const auto & evidence : joint.evidence)
                    if (evidence.status != JointCheckStatus::Passed)
                        unavailable_checks.push_back(json::object{{"name",evidence.name},{"reason",evidence.reason}});
                persisted << json::serialize(json::object{{"condition",condition.name},{"group",group},{"rotation",rotation},
                    {"key",key},{"response",response_name},{"model_sha256",json::value_from(metadata.model_sha256)},
                    {"map_sha256",json::value_from(metadata.map_sha256)},{"grid",json::value_from(metadata.grid_size)},
                    {"origin",json::value_from(metadata.origin)},{"spacing",json::value_from(metadata.grid_spacing)},
                    {"assignment_seed",kAssignmentSeed+parent},{"noise_seed",kNoiseSeed+31*parent+
                        (elemental || condition.control==0 ? 0 : rotation)},
                    {"normalization_divisor",divisor},{"outcome",static_cast<int>(result.outcome)},
                    {"qualified",IsQualifiedJointAnalysisResult(joint)},{"initialization",joint.initialization.reason},
                    {"unpassed_joint_checks",std::move(unavailable_checks)},
                    {"width_lower",bounds && bounds->lower ? json::value(std::exp(*bounds->lower)) : json::value{}},
                    {"width_upper",bounds && bounds->upper ? json::value(std::exp(*bounds->upper)) : json::value{}}}) << '\n';
                if (samples.size() != sites.size()) throw std::runtime_error("Generated Output inventory mismatch: " + key);
                for (auto & sample : samples)
                {
                    const auto serial = sample.local_features.serial_id;
                    const auto & site = sites.at(static_cast<std::size_t>(serial - 1));
                    auto generating_site = site;
                    if (elemental && condition.control == 0) generating_site.label = 0;
                    const auto label = kSignalElements[site.label];
                    if (sample.element != Element::CARBON) throw std::runtime_error("Blind analysis label changed.");
                    const auto parameter = site.parameters;
                    truth << condition.name << ',' << group << ',' << rotation << ',' << key << ',' << serial << ','
                        << Label(label) << ",C," << site.position[0] << ',' << site.position[1] << ',' << site.position[2];
                    for (const auto value : parameter) { truth << ','; if (matched) truth << value; }
                    truth << ',' << condition.spacing << ',' << condition.noise << ',' << condition.scale << ',' << condition.normalized << '\n';
                    sample.element = label;
                    const auto & f = sample.local_features.features;
                    recovery << condition.name << ',' << key << ',' << group << ',' << serial << ',' << Label(label) << ','
                        << divisor << ',' << (sample.quality.joint_qualification == JointCheckStatus::Passed) << ','
                        << sample.HasCompleteFeatures() << ',' << sample.quality.local_conditioning << ','
                        << static_cast<int>(sample.quality.reconstruction) << ',' << static_cast<int>(sample.quality.width_boundary) << ',';
                    if (matched && bounds) recovery << static_cast<int>(bounds->Classify(std::log(parameter[1])));
                    const std::array scaled{fit_scale * parameter[0], parameter[1], fit_scale * parameter[2]};
                    const std::array estimate{f[4], f[5], f[6]};
                    if (centers)
                    {
                        const auto & fitted_center = model->FindAtomPtr(serial)->GetPositionRef();
                        *centers << condition.name << ',' << key << ',' << serial;
                        for (std::size_t axis = 0; axis < 3; ++axis)
                            *centers << ',' << fitted_center[axis] - site.position[axis];
                        *centers << ',';
                        if (std::isfinite(f[5]) && f[5] > 0.)
                        {
                            const SignalSite fitted{fitted_center, site.label, estimate};
                            *centers << ResponseRmse(condition,site,fitted,fit_scale) << ','
                                << SpatialResponseRmse(condition,site,fitted,fit_scale);
                        }
                        else *centers << ',';
                        *centers << '\n';
                    }
                    for (const auto v : scaled) { recovery << ','; if (matched) recovery << v; }
                    for (const auto v : estimate) { recovery << ','; Optional(recovery, std::optional{v}); }
                    for (unsigned i = 0; i < 3; ++i)
                    {
                        recovery << ',';
                        if (matched) Optional(recovery, std::optional{estimate[i] - scaled[i]});
                    }
                    for (unsigned i = 0; i < 3; ++i)
                    {
                        recovery << ',';
                        if (matched) Optional(recovery, RelativeError(estimate[i], scaled[i]));
                    }
                    recovery << '\n';
                    const auto & local = g.at(serial).geometry;
                    response << condition.name << ',' << key << ',' << group << ',' << serial << ',';
                    if (std::isfinite(f[5]) && f[5] > 0.)
                        response << ResponseRmse(condition, generating_site, SignalSite{site.position, site.label, estimate}, fit_scale);
                    response << ',' << fit_scale * (fixture ? MatchedFitResponse(site,0.,condition.scale,*fixture) :
                        SignalValue(condition.response, generating_site, 0., neutral ? &*neutral : nullptr)) << ',';
                    Optional(response, std::optional{f[7]});
                    response << ',' << local.count << ',' << local.distance << ',' << original.row_ids.size() << ','
                        << incidences << ',' << shared << ',' << joint.components.size() << ',' << joint.fitting_row_ids.size() << ',';
                    Optional(response, joint.objective); response << ','; Optional(response, sampled_rmse); response << '\n';
                    auto reference = sample;
                    reference.missing.reset();
                    auto & raw = reference.local_features.features;
                    raw.fill(0.);
                    raw[0] = local.sum;
                    raw[1] = local.distance;
                    reference.missing.set(1, !std::isfinite(local.distance));
                    geometry.samples.push_back(reference);
                    if (matched)
                    {
                        std::copy(scaled.begin(), scaled.end(), raw.begin() + 4);
                        const auto r = EvaluateJointModelResponseFeatures(GaussianModel3D(scaled[0], scaled[1], scaled[2]));
                        raw[7] = r.center_height; raw[8] = r.gaussian_integral; raw[9] = r.charge_integral;
                        ideal.samples.push_back(std::move(reference));
                    }
                }
                std::ranges::move(samples, std::back_inserter(estimated.samples));
                estimated.sources.push_back(source);
                ideal.sources.push_back(source);
                geometry.sources.push_back(std::move(source));
            }
            if (fixture)
                for (std::size_t i = 0; i < counterfactuals.size(); ++i)
                    WritePhysicalPairs(*physical,condition,group,static_cast<int>(i+1),counterfactuals[i],*fixture);
            if (elemental)
                for (std::size_t i = 0; i < counterfactuals.size(); ++i)
                    WriteNeutralPairs(*physical,condition,group,static_cast<int>(i+1),counterfactuals[i],*neutral);
        }
        if (fixture || elemental)
        {
            std::cout << condition.name << " fitted and qualified\n" << std::flush;
            continue;
        }
        const auto evaluate = [&](const auto & data, std::string_view name, auto rep, auto policy) {
            WriteEvaluation(scores, tuning, preprocessing, data, condition.name, name, rep, policy, jobs);
        };
        evaluate(geometry, "geometry-all", FeatureRepresentation::F1, TransformationPolicy::T0);
        for (const auto policy : {TransformationPolicy::T0, TransformationPolicy::T2})
        {
            for (const auto rep : {FeatureRepresentation::F3, FeatureRepresentation::F4, FeatureRepresentation::F5})
                evaluate(estimated, "estimated", rep, policy);
            if (matched)
            {
                auto qualified = ideal;
                for (std::size_t i = 0; i < qualified.samples.size(); ++i)
                    if (!EligibleFeatures(estimated, i)) qualified.samples[i].missing.set();
                for (const auto rep : {FeatureRepresentation::F3, FeatureRepresentation::F4})
                {
                    evaluate(ideal, "truth-all", rep, policy);
                    evaluate(qualified, "truth-qualified", rep, policy);
                }
            }
        }
        evaluate(estimated, "environment", FeatureRepresentation::F2, TransformationPolicy::T0);
        if (condition.name == "M1") matched_baseline = std::move(estimated);
        else if (condition.name == "E6-normalized") normalized_baseline = std::move(estimated);
        else if (matched && condition.name.starts_with("E") && matched_baseline)
        {
            if (condition.normalized && normalized_baseline)
                WriteConditionShift(cross_condition, *normalized_baseline, estimated, "E6-normalized", condition.name, jobs);
            else if (!condition.normalized)
                WriteConditionShift(cross_condition, *matched_baseline, estimated, "M1", condition.name, jobs);
        }
        std::cout << condition.name << " finished\n" << std::flush;
    }
    auto manifest = Open(output / "signal_simulation_manifest.json");
    manifest << json::serialize(json::object{{"revision",revision},{"contract",fixture ? "matched-fit-signal-v1" :
        elemental ? "physical-elemental-response-v1" : "fixed-geometry-signal-v1"},
        {"study_status","exploratory"},{"jobs",jobs},{"parents",kSignalParents},{"rotations_per_parent",kSignalRotations},
        {"targets_per_map",kSignalSites},{"assignment_seed_base",kAssignmentSeed},{"noise_seed_base",kNoiseSeed},
        {"blinded_analysis_element","C"},{"matched_labels","C/N/O/S aliases for four synthetic classes"},
        {"neutral_labels","C/N/O/S neutral scattering response, Peng et al. 1996; IUCr Table 4.3.2.3"},
        {"neutral_gaussian_blur_sigma_angstrom",kNeutralBlur},{"assumed_analysis_resolution_angstrom",1.5},
        {"map_precision","float64 generation, float32 CCP4 storage"},{"generator_cutoff_angstrom",kSignalCutoff},
        {"noise_definition","fraction of clean full-grid RMS before scaling"},{"conditions",std::move(conditions)},
        {"coordinate_sigma",perturbation ? json::value(perturbation->first) : json::value{}},
        {"coordinate_seed",perturbation ? json::value(perturbation->second) : json::value{}},
        {"generation_seconds",generation_seconds},{"fitting_seconds",fitting_seconds},{"loading_seconds",loading_seconds}}) << '\n';
}

} // namespace

int main(int argc, char ** argv)
{
    try
    {
        const std::string_view mode = argc >= 5 ? argv[4] : "";
        if (argc != 4 && !(argc == 5 && (mode == "--ratio-conditions" || mode == "--matched-fit" ||
            mode == "--physical-elemental")) && !(argc == 7 && mode == "--geometry-perturbation"))
            throw std::invalid_argument("Usage: classification_signal_study OUTPUT JOBS REVISION "
                "[--ratio-conditions | --matched-fit | --physical-elemental | --geometry-perturbation SIGMA SEED]");
        int jobs{};
        const std::string_view text = argv[2];
        const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), jobs);
        if (error != std::errc{} || end != text.data() + text.size() || jobs < 1 || jobs > 4)
            throw std::invalid_argument("JOBS must be between one and four.");
        const auto output = fs::absolute(argv[1]);
        fs::create_directories(output);
        if (mode == "--geometry-perturbation")
        {
            const double sigma = std::stod(argv[5]);
            if (!std::isfinite(sigma) || sigma < 0.) throw std::invalid_argument("Invalid coordinate sigma.");
            Run(output, jobs, argv[3], kPerturbedConditions,
                std::pair{sigma,static_cast<unsigned>(std::stoul(argv[6]))});
        }
        else if (mode == "--matched-fit")
        {
            if (fs::exists(output / "signal.sqlite"))
                throw std::invalid_argument("Matched-fit requires a fresh output directory");
            const auto start = Clock::now();
            const auto shapes = MakeMatchedFitShapes(MatchedFitStencil(.5,{.11,.23,.40}));
            Open(output / "matched_fit_simulation_manifest.json") <<
                json::serialize(PreregisterMatchedFit(argv[3],shapes,Seconds(start))) << '\n';
            Run(output,jobs,argv[3],kMatchedFitConditions,std::nullopt,&shapes);
        }
        else if (mode == "--physical-elemental")
        {
            if (fs::exists(output / "signal.sqlite"))
                throw std::invalid_argument("Physical-elemental simulation requires a fresh output directory");
            Run(output,jobs,argv[3],kPhysicalConditions,std::nullopt,nullptr,true);
        }
        else Run(output, jobs, argv[3], mode == "--ratio-conditions" ? std::span<const SignalCondition>{kRatioConditions} :
            std::span<const SignalCondition>{kSignalConditions});
    }
    catch (const std::exception & error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

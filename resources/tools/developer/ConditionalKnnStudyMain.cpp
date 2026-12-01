#include "ConditionalKnnStudy.hpp"
#include "DerivedSignalStudy.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>

#include <boost/json.hpp>

#include <charconv>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>

namespace {
using namespace rhbm_gem;
using namespace rhbm_gem::core::classifier;
using namespace rhbm_gem::core::classifier::study;
namespace json = boost::json;
namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;

double Elapsed(Clock::time_point t) { return std::chrono::duration<double>(Clock::now()-t).count(); }
std::string_view Label(Element element) { return ChemicalDataHelper::GetLabel(element); }
std::string Identity(const ClassificationSample & sample)
{
    return std::to_string(sample.source_index) + "/" + std::to_string(sample.local_features.serial_id);
}
std::ofstream Open(const fs::path & path)
{
    std::ofstream file;
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file.open(path);
    file << std::setprecision(std::numeric_limits<double>::max_digits10);
    return file;
}
template<class T>
void Write(std::ostream & out, const std::optional<T> & value)
{
    if (value) out << *value;
}

struct Candidate
{
    std::size_t policy{}, kg{}, kv{};
};

struct Prepared
{
    std::array<BlockFold,4> blocks;
    std::array<std::vector<std::size_t>,4> rows;
    std::optional<KnnClassifier> model;
    std::vector<KnnNeighbors> geometry;
};

std::vector<ClassificationPrediction> Votes(const std::optional<KnnClassifier> & model,
    std::span<const KnnNeighbors> neighbors, std::size_t k)
{
    std::vector<ClassificationPrediction> result(neighbors.size());
    for (std::size_t i = 0; i < result.size(); ++i)
        if (model) result[i] = model->Vote(neighbors[i],k);
        else result[i].failure = neighbors[i].failure;
    return result;
}

std::optional<double> Margin(const ClassificationPrediction & prediction)
{
    if (prediction.probabilities.size() < 2) return std::nullopt;
    auto sorted = prediction.probabilities;
    std::partial_sort(sorted.begin(), sorted.begin()+2, sorted.end(), std::greater{});
    return sorted[0]-sorted[1];
}

void Neighbors(std::ostream & out, std::span<const KnnNeighbor> rows, const ClassificationDataset & data)
{
    bool first = true;
    for (const auto & row : rows)
    {
        if (!first) out << '|';
        out << Identity(data.samples[row.sample_index]);
        first = false;
    }
}

struct Files
{
    explicit Files(const fs::path & path, bool research = false) :
        candidate(Open(path/"conditional_knn_candidates.csv")), selected(Open(path/"conditional_knn_selected_parameters.csv")),
        group(Open(path/"conditional_knn_group_results.csv")), prediction(Open(path/"conditional_knn_predictions.csv")),
        availability(Open(path/"conditional_candidate_availability.csv")), preprocessing(Open(path/"conditional_preprocessing.jsonl")),
        corrections(Open(path/"conditional_f1_correction_accounting.csv"))
    {
        if (research)
        {
            same_k.emplace(Open(path/"relative_signal_correction_gain.csv"));
            *same_k << "cohort,policy,group,sample,truth,kv,geometry_log_loss,conditional_log_loss,signal_distance_squared\n";
        }
        candidate << "cohort,transformation,outer_group,inner_group,reranking_policy,kg,kv,peeling,own_signal,ba,failure\n";
        selected << "cohort,policy,transformation,group,reranking_policy,kg,kv,peeling,own_signal,inner_ba,status\n";
        group << "cohort,policy,transformation,group,target,predicted,ba,end_to_end_ba,macro_f1,accuracy";
        for (const char e : std::string_view("CNOS")) group << ",correct_" << e << ",support_" << e
            << ",predicted_" << e << ",assigned_" << e;
        group << '\n';
        prediction << "cohort,policy,group,sample,truth,predicted,k,tie,p_C,p_N,p_O,p_S,nearest_id,nearest_distance_squared,failure\n";
        availability << "cohort,policy,group,sample,truth,requested_candidates,available_candidates,"
            "candidate_C,candidate_N,candidate_O,candidate_S,true_class_present,ambiguity_neighbors,geometry_margin_15,"
            "before_vote_margin,after_vote_margin,geometry_ids,ranked_ids\n";
        corrections << "cohort,policy,group,element,target,corrected,introduced,both_correct,both_incorrect,failures\n";
    }
    std::ofstream candidate, selected, group, prediction, availability, preprocessing, corrections;
    std::optional<std::ofstream> same_k;
    double preprocessing_seconds{}, geometry_seconds{}, reranking_seconds{};
};

void RunCohort(Files & files, const ClassificationDataset & data, std::string_view cohort,
    std::span<const Element> classes, int jobs, std::span<const DerivedSignalRecord> records = {},
    std::span<const SignalColumn> layout = {})
{
    const auto groups = BuildIndependentGroups(data);
    const auto folds = BuildGroupedFolds(groups);
    const auto unpeeled = WithoutPeeling(data);
    const auto research_signal = layout.empty() ? std::nullopt : std::optional{WithSignalBlock(data, records, layout, false)};
    const auto research_all = layout.empty() ? std::nullopt : std::optional{WithSignalBlock(data, records, layout, true)};
    std::vector<std::optional<std::size_t>> geometry_prediction(data.samples.size());
    std::vector<Candidate> candidates;
    for (std::size_t w = 0; w < kConditionalWeights.size(); ++w)
        for (const auto kv : kKnnCandidates)
            for (const auto kg : kGeometryCandidates)
                if (kv <= kg) candidates.push_back({w,kg,kv});
    for (const auto transform : {TransformationPolicy::T0,TransformationPolicy::T2})
    {
        const auto transformation = research_all && transform == TransformationPolicy::T2 ? "R1" : TransformationName(transform);
        for (const auto & nested : folds)
        {
            const auto & outer = nested.outer;
            const auto & group = groups[outer.held_out_group].id;
            const auto prepare = [&](const GroupedFold & fold, std::string_view inner) {
                const auto start = Clock::now();
                Prepared p;
                p.blocks = PrepareBlockFolds(data, unpeeled, fold, classes, transform,
                    research_signal ? &*research_signal : nullptr, research_all ? &*research_all : nullptr);
                for (std::size_t mask = 0; mask < p.blocks.size(); ++mask)
                {
                    const auto & training = p.blocks[mask].training;
                    p.rows[mask] = TrainingRowIndex(training,data.samples.size());
                    json::array columns;
                    for (const auto i : ScalerFeatureIndices(training.scaler))
                    {
                        const auto & s = training.scaler.columns[i];
                        const auto & n = training.transformation.columns[i];
                        columns.push_back(json::object{{"index",i},{"active",s.active},{"exponent",s.exponent},
                            {"lower",static_cast<double>(s.lower)},{"upper",static_cast<double>(s.upper)},
                            {"denominator",static_cast<double>(s.denominator)},{"zero_mad_fallback",s.zero_mad_fallback},
                            {"transform_scale",json::value_from(n.scale)},{"operation",NonlinearFunctionName(n.function)}});
                    }
                    files.preprocessing << json::serialize(json::object{{"cohort",cohort},{"transformation",transformation},
                        {"outer",group},{"inner",inner},{"positive_blocks_mask",mask},{"training_rows",training.sample_indices.size()},
                        {"columns",std::move(columns)},{"failure",training.failure}}) << '\n';
                }
                const auto & g = p.blocks[0];
                const auto metric = PackedMetric(g.training.scaler,{});
                p.model = FitBlockKnn(g.training,metric);
                files.preprocessing_seconds += Elapsed(start);
                const auto search = Clock::now();
                if (p.model)
                    p.geometry = SearchBlockKnn(*p.model,metric,g.queries,
                        std::min(kGeometryCandidates.back(),g.training.features.size()),jobs);
                else p.geometry.assign(fold.test.size(),KnnNeighbors{{},g.training.failure});
                files.geometry_seconds += Elapsed(search);
                return p;
            };
            const auto rank = [&](const Prepared & prepared, Candidate c, std::size_t votes) {
                const auto weights = kConditionalWeights[c.policy];
                const auto mask = BlockMask(weights);
                const auto start = Clock::now();
                auto result = RankConditional(prepared.blocks[mask],prepared.geometry,prepared.rows[mask],c.kg,votes,weights,jobs);
                files.reranking_seconds += Elapsed(start);
                return result;
            };
            std::vector<std::vector<std::optional<double>>> scores(candidates.size());
            for (const auto & inner : nested.inner)
            {
                const auto prepared = prepare(inner,groups[inner.held_out_group].id);
                std::map<std::pair<std::size_t,std::size_t>,std::vector<KnnNeighbors>> ranked;
                for (std::size_t i = 0; i < candidates.size(); ++i)
                {
                    const auto c = candidates[i];
                    if (research_all && transform == TransformationPolicy::T0 && c.policy != 0) continue;
                    const auto weights = kConditionalWeights[c.policy];
                    const auto & training = prepared.blocks[0].training;
                    std::string_view failure = training.failure;
                    std::optional<double> ba;
                    if (failure.empty() && c.kg > training.features.size()) failure = "kg-exceeds-training-size";
                    if (failure.empty())
                    {
                        const auto key = std::pair{c.policy,c.kg};
                        if (!ranked.contains(key))
                            ranked.emplace(key,rank(prepared,c,std::min(c.kg,kKnnCandidates.front())));
                        const auto predictions = Votes(prepared.model,ranked.at(key),c.kv);
                        const auto m = ComputeClassificationMetrics(EvaluationObservations(data,classes,inner.test,predictions),classes.size());
                        if (research_all && m.predicted > 0) ba = m.end_to_end_balanced_accuracy;
                        else if (m.eligible > 0 && m.predicted == m.eligible && m.balanced_accuracy) ba = m.balanced_accuracy;
                        else failure = "incomplete-inner-predictions";
                        if (c.kv == kKnnCandidates.back()) ranked.erase(key);
                    }
                    scores[i].push_back(ba);
                    files.candidate << cohort << ',' << transformation << ',' << group << ',' << groups[inner.held_out_group].id
                        << ",B" << c.policy << ',' << c.kg << ',' << c.kv << ',' << weights.peeling << ',' << weights.own_signal << ',';
                    Write(files.candidate,ba); files.candidate << ',' << failure << '\n';
                }
            }
            const auto prepared = prepare(outer,"");
            const auto training_count = prepared.blocks[0].training.features.size();
            std::vector<std::tuple<std::string_view,std::size_t,std::size_t>> policies = transform == TransformationPolicy::T0 ?
                std::vector<std::tuple<std::string_view,std::size_t,std::size_t>>{{"C0",0,0},{"C8_T0",0,5}} :
                std::vector<std::tuple<std::string_view,std::size_t,std::size_t>>{{"C5",1,1},{"C6",2,2},{"C7",3,5},{"C8",0,5}};
            if (research_all && transform == TransformationPolicy::T0) policies.resize(1);
            for (const auto & [id, low, high] : policies)
            {
                auto comparable = scores;
                for (std::size_t i = 0; i < candidates.size(); ++i)
                    if (candidates[i].policy < low || candidates[i].policy > high) comparable[i].clear();
                const auto selected = SelectGroupedCandidate(comparable,nested.inner.size());
                const auto fallback = std::min(kKnnFallback,training_count);
                const auto c = selected ? candidates[*selected] : Candidate{0,fallback,fallback};
                const auto w = kConditionalWeights[c.policy];
                const auto group_ba = selected ? std::optional{std::accumulate(comparable[*selected].begin(),comparable[*selected].end(),0.,
                    [](double sum,const auto & v) { return sum+*v; }) / static_cast<double>(nested.inner.size())} : std::nullopt;
                files.selected << cohort << ',' << id << ',' << transformation << ',' << group << ",B" << c.policy
                    << ',' << c.kg << ',' << c.kv << ',' << w.peeling << ',' << w.own_signal << ',';
                Write(files.selected,group_ba);
                files.selected << ',' << (selected ? "selected-by-inner-groups" : "fallback-no-valid-inner-candidate") << '\n';
                const auto final = rank(prepared,c,c.kv);
                const auto predictions = Votes(prepared.model,final,c.kv);
                const auto m = ComputeClassificationMetrics(EvaluationObservations(data,classes,outer.test,predictions),classes.size());
                files.group << cohort << ',' << id << ',' << transformation << ',' << group << ',' << m.target << ',' << m.predicted << ',';
                Write(files.group,m.balanced_accuracy); files.group << ',';
                Write(files.group,m.end_to_end_balanced_accuracy); files.group << ',';
                Write(files.group,m.macro_f1); files.group << ','; Write(files.group,m.accuracy);
                for (const auto & e : m.elements)
                    files.group << ',' << e.true_positive << ',' << e.support << ',' << e.predicted << ',' << e.assigned;
                if (classes.size() == 3) files.group << ",,,,";
                files.group << '\n';
                std::array<CorrectionCounts,4> correction;
                for (std::size_t i = 0; i < outer.test.size(); ++i)
                {
                    const auto & sample = data.samples[outer.test[i]];
                    const auto truth = ClassIndex(classes,sample.element);
                    if (!truth) continue;
                    const auto & pred = predictions[i];
                    auto & baseline = geometry_prediction[outer.test[i]];
                    if (id == "C0") baseline = pred.predicted_class;
                    correction[*truth].Add(*truth,baseline,pred.predicted_class);
                    const auto identity = Identity(sample);
                    const auto prefix = [&](std::ostream & out) -> std::ostream & {
                        return out << cohort << ',' << id << ',' << group << ',' << identity << ',' << Label(sample.element);
                    };
                    prefix(files.prediction) << ',' << (pred.predicted_class ? Label(classes[*pred.predicted_class]) : "")
                        << ',' << c.kv << ',' << pred.tie;
                    for (std::size_t e = 0; e < 4; ++e)
                    {
                        files.prediction << ',';
                        if (e < pred.probabilities.size()) files.prediction << pred.probabilities[e];
                    }
                    files.prediction << ',';
                    if (!final[i].rows.empty())
                        files.prediction << Identity(data.samples[final[i].rows.front().sample_index]) << ',' << final[i].rows.front().squared_distance;
                    else files.prediction << ',';
                    files.prediction << ',' << pred.failure << '\n';
                    const auto & geometry = prepared.geometry[i];
                    if (files.same_k)
                    {
                        const auto loss = [&](const ClassificationPrediction & value) -> std::optional<double> {
                            if (!value.predicted_class) return std::nullopt;
                            const auto votes = static_cast<double>(c.kv);
                            return -std::log((votes * value.probabilities[*truth] + .5) /
                                (votes + .5 * static_cast<double>(classes.size())));
                        };
                        auto & out = prefix(*files.same_k);
                        out << ',' << c.kv << ',';
                        if (prepared.model) Write(out, loss(prepared.model->Vote(geometry, c.kv)));
                        out << ','; Write(out, loss(pred)); out << ',';
                        if (!final[i].rows.empty())
                        {
                            const auto mask = BlockMask(w);
                            const auto fitted = prepared.rows[mask][final[i].rows.front().sample_index];
                            Write(out, SignalDistanceContribution(prepared.blocks[mask], i, fitted, w.own_signal));
                        }
                        out << '\n';
                    }
                    const auto pool = std::span(geometry.rows).first(std::min(c.kg,geometry.rows.size()));
                    std::array<std::size_t,4> counts{};
                    for (const auto & neighbor : pool) ++counts[neighbor.label];
                    prefix(files.availability) << ',' << c.kg << ',' << pool.size();
                    for (const auto n : counts) files.availability << ',' << n;
                    const auto ambiguity_k = std::min<std::size_t>(15,training_count);
                    files.availability << ',' << (counts[*truth] != 0) << ',' << ambiguity_k << ',';
                    if (prepared.model) Write(files.availability,Margin(prepared.model->Vote(geometry,ambiguity_k)));
                    files.availability << ',';
                    if (prepared.model) Write(files.availability,Margin(prepared.model->Vote(geometry,c.kv)));
                    files.availability << ','; Write(files.availability,Margin(pred));
                    files.availability << ','; Neighbors(files.availability,pool,data);
                    files.availability << ','; Neighbors(files.availability,final[i].rows,data);
                    files.availability << '\n';
                }
                for (std::size_t e = 0; e < classes.size(); ++e)
                {
                    const auto & cts = correction[e];
                    files.corrections << cohort << ',' << id << ',' << group << ',' << Label(classes[e]) << ','
                        << cts.target << ',' << cts.corrected << ',' << cts.introduced << ',' << cts.both_correct << ','
                        << cts.both_incorrect << ',' << cts.failures << '\n';
                }
            }
            std::cout << "Conditional KNN " << cohort << ' ' << transformation << ' ' << group << std::endl;
        }
    }
}

std::map<std::string,ClassificationDataset> LoadSimulation(const fs::path & folder)
{
    const auto start = Clock::now();
    const auto database = folder/"signal.sqlite";
    const DataRepository repository(database,DataRepository::Access::ReadOnly);
    std::ifstream truth(folder/"signal_simulation_truth.csv"), fingerprints(folder/"signal_run_fingerprints.jsonl");
    if (!truth || !fingerprints) throw std::runtime_error("Signal study evidence unavailable.");
    std::string line;
    std::map<std::string,std::map<int,Element>> labels;
    std::getline(truth,line);
    while (std::getline(truth,line))
    {
        std::istringstream row(line);
        std::array<std::string,7> fields;
        for (auto & field : fields) std::getline(row,field,',');
        if (fields[0] != "M0" && fields[0] != "M1" && fields[0] != "M2") continue;
        if (fields[6] != "C" || !labels[fields[3]].emplace(std::stoi(fields[4]),
            ChemicalDataHelper::GetElementFromString(fields[5])).second)
            throw std::runtime_error("Duplicate truth identity or non-blind analysis element.");
    }
    std::map<std::string,ClassificationDataset> runs;
    while (std::getline(fingerprints,line))
    {
        const auto evidence = json::parse(line).as_object();
        const auto key = json::value_to<std::string>(evidence.at("key"));
        if (!labels.contains(key)) continue;
        auto & data = runs[json::value_to<std::string>(evidence.at("condition"))];
        ClassificationSource source;
        source.database = database;
        source.model_key = key;
        source.validation_group = source.map_family = json::value_to<std::string>(evidence.at("group"));
        const auto model = repository.LoadModel(key);
        auto rows = BuildClassificationSamples(*model,source,data.sources.size());
        if (rows.size() != labels.at(key).size() || !source.metadata ||
            json::value_from(source.metadata->model_sha256) != evidence.at("model_sha256") ||
            json::value_from(source.metadata->map_sha256) != evidence.at("map_sha256"))
            throw std::runtime_error("Simulation inventory or source mismatches persisted truth evidence.");
        for (auto & sample : rows)
        {
            if (sample.element != Element::CARBON) throw std::runtime_error("Expected a blind model.");
            sample.element = labels.at(key).at(sample.local_features.serial_id);
            data.samples.push_back(std::move(sample));
        }
        data.sources.push_back(std::move(source));
        labels.erase(key);
    }
    if (runs.size() != 3 || !labels.empty()) throw std::runtime_error("Incomplete M0/M1/M2 signal evidence.");
    const auto total = Elapsed(start);
    for (auto & [_,data] : runs) data.loading_seconds = total;
    return runs;
}

void Run(const fs::path & input, const fs::path & output, bool simulation, int jobs, std::string_view revision)
{
    fs::create_directories(output);
    Files files(output);
    std::map<std::string,ClassificationDataset> data;
    if (simulation) data = LoadSimulation(input);
    else data.emplace("real", LoadClassificationDataset(input));
    constexpr std::array classes{Element::CARBON,Element::NITROGEN,Element::OXYGEN,Element::SULFUR};
    json::array runs;
    for (const auto & [name,cohort] : data)
    {
        if (simulation) RunCohort(files,cohort,name,classes,jobs);
        else
        {
            RunCohort(files,cohort,"cno",std::span(classes).first(3),jobs);
            RunCohort(files,cohort,"cnos",classes,jobs);
        }
        json::array sources;
        for (const auto & source : cohort.sources)
            sources.push_back(json::object{{"key",source.model_key},{"group",source.validation_group},
                {"model_sha256",source.metadata ? json::value_from(source.metadata->model_sha256) : json::value{}},
                {"map_sha256",source.metadata ? json::value_from(source.metadata->map_sha256) : json::value{}}});
        runs.push_back(json::object{{"name",name},{"manifest_sha256",cohort.manifest_sha256},{"sources",std::move(sources)},
            {"loading_seconds",cohort.loading_seconds},{"reconstruction_seconds",cohort.reconstruction_seconds}});
    }
    auto metadata = Open(output/"conditional_knn_metadata.json");
    metadata << json::serialize(json::object{{"revision",revision},{"jobs",jobs},{"evaluation_status","exploratory"},
        {"runs",std::move(runs)},{"geometry_counts",json::value_from(kGeometryCandidates)},{"vote_counts",json::value_from(kKnnCandidates)},
        {"weights",json::array{json::array{0.,0.},json::array{.1,0.},json::array{0.,.1},json::array{.1,.1},
            json::array{.5,.5},json::array{1.,1.}}},
        {"selection","complete mean inner-group BA; ties by B0-B5 order, larger voting count, smaller geometry count"},
        {"preprocessing_seconds",files.preprocessing_seconds},{"geometry_search_seconds",files.geometry_seconds},
        {"reranking_seconds",files.reranking_seconds}}) << '\n';
}

void RunRelative(const fs::path & input, const fs::path & output, int jobs, std::string_view revision)
{
    std::vector<JointSignalRun> runs;
    const auto data = LoadClassificationDataset(input, [&](const ModelObject & model, std::size_t) {
        const auto & joint = model.GetAnalysisView().GetJointResult();
        runs.push_back(joint ? ExtractJointSignal(*joint) : JointSignalRun{});
    });
    std::vector<DerivedSignalRecord> records;
    for (const auto & sample : data.samples)
        records.push_back(ExtractDerivedSignal(runs.at(sample.source_index), sample.local_features.serial_id));
    constexpr std::array classes{Element::CARBON,Element::NITROGEN,Element::OXYGEN,Element::SULFUR};
    for (const auto i : {3u,6u,7u})
    {
        const auto folder = output / ("X" + std::to_string(i));
        fs::create_directories(folder);
        Files files(folder, true);
        RunCohort(files, data, "cno", std::span(classes).first(3), jobs, records, kSignalLayouts[i]);
        RunCohort(files, data, "cnos", classes, jobs, records, kSignalLayouts[i]);
        auto metadata = Open(folder / "conditional_knn_metadata.json");
        metadata << json::serialize(json::object{{"revision",revision},{"jobs",jobs},{"representation",i},
            {"transformation","R1"},{"evaluation_status","exploratory"},{"manifest_sha256",data.manifest_sha256},
            {"preprocessing_seconds",files.preprocessing_seconds},{"geometry_search_seconds",files.geometry_seconds},
            {"reranking_seconds",files.reranking_seconds}}) << '\n';
    }
}
} // namespace

int main(int argc,char ** argv)
{
    try
    {
        const std::string_view mode = argc == 6 ? argv[1] : "";
        if (mode != "real" && mode != "simulation" && mode != "relative")
            throw std::invalid_argument("Usage: classification_conditional_study real|simulation|relative INPUT OUTPUT JOBS REVISION");
        int jobs{};
        const std::string_view arg = argv[4];
        const auto [end,ec] = std::from_chars(arg.data(),arg.data()+arg.size(),jobs);
        if (ec != std::errc{} || end != arg.data()+arg.size() || jobs < 1 || jobs > 4)
            throw std::invalid_argument("JOBS must be between one and four.");
        if (mode == "relative") RunRelative(argv[2],argv[3],jobs,argv[5]);
        else Run(argv[2],argv[3],mode == "simulation",jobs,argv[5]);
    }
    catch (const std::exception & e)
    {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

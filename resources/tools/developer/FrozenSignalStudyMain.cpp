#include "FrozenSignalStudy.hpp"

#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>

#include <boost/json.hpp>
#include <Eigen/Core>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace {

using namespace rhbm_gem;
using namespace rhbm_gem::core::classifier;
using namespace rhbm_gem::core::classifier::study;
namespace fs = std::filesystem;
namespace json = boost::json;

auto Output(const fs::path & path)
{
    std::ofstream stream;
    stream.exceptions(std::ios::badbit | std::ios::failbit);
    stream.open(path);
    stream << std::setprecision(std::numeric_limits<long double>::max_digits10);
    return stream;
}

template<class T>
void Write(std::ostream & out, std::optional<T> value)
{
    if (value) out << *value;
}

struct Cohort
{
    ClassificationDataset data;
    std::vector<JointSignalRun> runs;
    std::vector<DerivedSignalRecord> records;
};

Cohort Load(const fs::path & manifest)
{
    Cohort result;
    result.data = LoadClassificationDataset(manifest, [&](const ModelObject & model, std::size_t) {
        const auto & joint = model.GetAnalysisView().GetJointResult();
        result.runs.push_back(joint ? ExtractJointSignal(*joint) : JointSignalRun{});
    });
    for (const auto & sample : result.data.samples)
        result.records.push_back(ExtractDerivedSignal(result.runs[sample.source_index], sample.local_features.serial_id));
    return result;
}

FrozenSignalPolicy ParsePolicy(const json::object & config)
{
    using Rep = FeatureRepresentation;
    const auto name = json::value_to<std::string>(config.at("representation"));
    const auto strategy = json::value_to<std::string>(config.at("transformation"));
    FrozenSignalPolicy policy{};
    if (name.size() == 2 && name[0] == 'X' && name[1] >= '0' && name[1] <= '7')
    {
        if (strategy != "R0" && strategy != "R1")
            throw std::invalid_argument("Unrecognized research transformation.");
        policy.signal_layout = static_cast<std::size_t>(name[1] - '0');
        policy.representation = Rep::F3;
    }
    else if (name.size() == 2 && name[0] == 'F' && name[1] >= '1' && name[1] <= '6')
    {
        if (strategy != "T0" && strategy != "T2")
            throw std::invalid_argument("Unrecognized baseline transformation.");
        policy.representation = kFeatureRepresentations[static_cast<std::size_t>(name[1] - '1')];
    }
    else throw std::invalid_argument("Unrecognized frozen representation.");
    policy.transformation = strategy == "T2" || strategy == "R1" ? TransformationPolicy::T2 : TransformationPolicy::T0;
    policy.k = json::value_to<std::size_t>(config.at("k"));
    policy.geometry_candidates = json::value_to<std::size_t>(config.at("kg"));
    policy.weights = {json::value_to<double>(config.at("peeling")), json::value_to<double>(config.at("signal"))};
    return policy;
}

std::string_view Label(Element element) { return ChemicalDataHelper::GetLabel(element); }

void Run(const fs::path & development_path, const fs::path & holdout_path, const fs::path & frozen_path,
    const fs::path & output, int jobs)
{
    std::ifstream policy_file(frozen_path);
    std::ostringstream contents;
    contents << policy_file.rdbuf();
    const auto frozen = json::parse(contents.str()).as_object();
    if (json::value_to<int>(frozen.at("policy_version")) != 1)
        throw std::invalid_argument("Expected frozen policy version one.");
    const auto development = Load(development_path);
    if (development.data.manifest_sha256 != json::value_to<std::string>(frozen.at("development_manifest_sha256")))
        throw std::invalid_argument("Development manifest does not match the frozen policy.");
    const auto holdout = Load(holdout_path);
    RequireIndependentCohorts(development.data, holdout.data);
    const auto families = BuildIndependentGroups(holdout.data);
    auto group_results = Output(output / "independent_cohort_group_results.csv");
    auto pooled = Output(output / "independent_cohort_results.csv");
    auto corrections = Output(output / "independent_cohort_corrections.csv");
    auto predictions = Output(output / "independent_cohort_predictions.csv");
    auto sources = Output(output / "independent_joint_run_audit.jsonl");
    auto elements_results = Output(output / "independent_cohort_element_results.csv");
    group_results << "cohort,policy,group,target,predicted,coverage,ba,end_to_end_ba,N_recall,S_recall\n";
    pooled << "cohort,policy,groups,target,predicted,coverage,group_average_ba,worst_group_ba,pooled_ba,"
        "group_average_end_to_end_ba,pooled_end_to_end_ba,N_recall,S_recall\n";
    corrections << "cohort,policy,comparator,group,element,target,corrected,introduced,both_correct,both_incorrect,failures\n";
    predictions << "cohort,policy,source,serial,truth,predicted,p_C,p_N,p_O,p_S,failure\n";
    elements_results << "cohort,policy,group,element,support,predicted,recall,end_to_end_recall,precision,f1\n";
    for (std::size_t i = 0; i < holdout.runs.size(); ++i)
    {
        const auto & run = holdout.runs[i];
        const auto & source = holdout.data.sources[i];
        std::size_t charge_available{}, width_available{};
        for (std::size_t j = 0; j < holdout.records.size(); ++j)
            if (holdout.data.samples[j].source_index == i)
            {
                charge_available += bool(holdout.records[j].charge_to_amplitude.value);
                width_available += bool(holdout.records[j].relative_width.value);
            }
        sources << json::serialize(json::object{{"source",source.model_key},{"family",source.validation_group},
            {"map_family",source.map_family},{"run",run.run_id},{"outputs",run.outputs},{"buffers",run.buffers},
            {"fixed_halos",run.fixed_halos},{"accepted_width_count",run.points.size()},
            {"median_angstrom",json::value_from(run.median)},{"q50",json::value_from(run.calibration_q50)},
            {"charge_to_amplitude_available",charge_available},{"relative_width_available",width_available},
            {"model_sha256",json::value_from(source.metadata->model_sha256)},
            {"map_sha256",json::value_from(source.metadata->map_sha256)}}) << '\n';
    }
    std::vector<std::size_t> all(holdout.data.samples.size());
    std::iota(all.begin(), all.end(), std::size_t{});
    constexpr std::array elements{Element::CARBON,Element::NITROGEN,Element::OXYGEN,Element::SULFUR};
    for (const auto & [cohort, policies] : frozen.at("class_sets").as_object())
    {
        if (cohort != "CNO" && cohort != "CNOS") throw std::invalid_argument("Unknown frozen class set.");
        const auto classes = std::span(elements).first(cohort == "CNO" ? 3u : 4u);
        std::map<std::string,std::vector<ClassificationPrediction>> variants;
        for (const auto & config : policies.as_array())
        {
            const auto & object = config.as_object();
            const auto name = json::value_to<std::string>(object.at("id"));
            const auto policy = ParsePolicy(object);
            auto evaluated = ApplyFrozenSignalPolicy(development.data, holdout.data, development.records,
                holdout.records, classes, policy, jobs);
            if (!variants.emplace(name, std::move(evaluated)).second)
                throw std::invalid_argument("Duplicate policy id.");
        }
        for (const auto & [name, values] : variants)
        {
            const auto report_elements = [&](const ClassificationMetrics & m, std::string_view group) {
                for (std::size_t j = 0; j < classes.size(); ++j)
                {
                    const auto & e = m.elements[j];
                    elements_results << cohort << ',' << name << ',' << group << ',' << Label(classes[j]) << ','
                        << e.support << ',' << e.predicted << ',';
                    Write(elements_results,e.recall); elements_results << ',';
                    Write(elements_results,e.end_to_end_recall); elements_results << ',';
                    Write(elements_results,e.precision); elements_results << ',';
                    Write(elements_results,e.f1); elements_results << '\n';
                }
            };
            const auto coverage = [](const ClassificationMetrics & m) -> std::optional<double> {
                return m.target ? std::optional{static_cast<double>(m.predicted) / static_cast<double>(m.target)} : std::nullopt;
            };
            auto all_rows = EvaluationObservations(holdout.data, classes, all, values);
            const auto metrics = ComputeClassificationMetrics(all_rows, classes.size());
            std::vector<std::optional<double>> ba, end_ba;
            for (const auto & group : families)
            {
                std::vector<MetricObservation> rows;
                for (const auto i : group.samples) rows.push_back(all_rows[i]);
                const auto m = ComputeClassificationMetrics(rows, classes.size());
                group_results << cohort << ',' << name << ',' << group.id << ',' << m.target << ',' << m.predicted << ',';
                Write(group_results, coverage(m)); group_results << ','; Write(group_results,m.balanced_accuracy);
                group_results << ','; Write(group_results,m.end_to_end_balanced_accuracy);
                group_results << ','; Write(group_results,m.elements[1].end_to_end_recall);
                group_results << ','; if (classes.size() == 4) Write(group_results,m.elements[3].end_to_end_recall);
                group_results << '\n';
                report_elements(m,group.id);
                ba.push_back(m.balanced_accuracy);
                end_ba.push_back(m.end_to_end_balanced_accuracy);
                const std::vector<std::string_view> comparators = name == "X3" || name == "X4" ?
                    std::vector<std::string_view>{"F3","F5"} : std::vector<std::string_view>{"F1"};
                for (const auto baseline : comparators)
                {
                    const auto & reference = variants.at(std::string(baseline));
                    std::array<CorrectionCounts,4> pair{};
                    for (const auto i : group.samples)
                    {
                        const auto truth = ClassIndex(classes, holdout.data.samples[i].element);
                        if (truth) pair[*truth].Add(*truth, reference[i].predicted_class, values[i].predicted_class);
                    }
                    for (std::size_t e = 0; e < classes.size(); ++e)
                    {
                        const auto & c = pair[e];
                        corrections << cohort << ',' << name << ',' << baseline << ',' << group.id << ',' << Label(classes[e]) << ','
                            << c.target << ',' << c.corrected << ',' << c.introduced << ',' << c.both_correct << ','
                            << c.both_incorrect << ',' << c.failures << '\n';
                    }
                }
            }
            pooled << cohort << ',' << name << ',' << families.size() << ',' << metrics.target << ',' << metrics.predicted << ',';
            Write(pooled, coverage(metrics)); pooled << ',';
            Write(pooled, SummarizeGroups(ba).mean); pooled << ',';
            for (const auto v : ba)
                if (v && (!ba.front() || *v < *ba.front())) ba.front() = v;
            Write(pooled, ba.front()); pooled << ','; Write(pooled, metrics.balanced_accuracy);
            pooled << ','; Write(pooled, SummarizeGroups(end_ba).mean);
            pooled << ','; Write(pooled, metrics.end_to_end_balanced_accuracy);
            pooled << ','; Write(pooled, metrics.elements[1].end_to_end_recall);
            pooled << ','; if (classes.size() == 4) Write(pooled, metrics.elements[3].end_to_end_recall);
            pooled << '\n';
            report_elements(metrics,"pooled");
            for (std::size_t i = 0; i < all_rows.size(); ++i)
            {
                const auto & atom = holdout.data.samples[i];
                if (!all_rows[i].truth) continue;
                const auto & prediction = values[i];
                predictions << cohort << ',' << name << ',' << holdout.data.sources[atom.source_index].model_key << ','
                    << atom.local_features.serial_id << ',' << Label(atom.element) << ',';
                if (prediction.predicted_class) predictions << Label(classes[*prediction.predicted_class]);
                for (std::size_t c = 0; c < 4; ++c)
                {
                    predictions << ',';
                    if (c < prediction.probabilities.size()) predictions << prediction.probabilities[c];
                }
                predictions << ',' << std::quoted(prediction.failure) << '\n';
            }
        }
    }
}

} // namespace

int main(int argc, char ** argv)
{
    try
    {
        if (argc != 6) throw std::invalid_argument("Usage: classification_frozen_signal_study "
            "DEVELOPMENT_MANIFEST HOLDOUT_MANIFEST FROZEN_POLICY OUTPUT JOBS");
        const int jobs = std::stoi(argv[5]);
        if (jobs < 1 || jobs > 4) throw std::invalid_argument("Expected 1–4 jobs.");
        Eigen::setNbThreads(1);
        fs::create_directories(argv[4]);
        Run(argv[1],argv[2],argv[3],argv[4],jobs);
    }
    catch (const std::exception & error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

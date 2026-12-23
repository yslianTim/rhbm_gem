#include "SensitivityStatistics.hpp"
#include "ClassificationOutput.hpp"

#include <boost/json.hpp>
#include <cmath>
#include <iomanip>
#include <limits>

namespace rhbm_gem::core::command_internal {
namespace {

using namespace classifier;
namespace json = boost::json;
using Rate = std::optional<double>;
constexpr std::array metrics{"kea", "closed_accuracy", "n_recall", "kea_loss_pp", "other_unknown_recall",
    "false_acceptance", "known_false_rejection"};
constexpr std::array chains{"All", "Main-chain", "Side-chain"};
constexpr std::array strata{&StratifiedClassificationEvaluation::all, &StratifiedClassificationEvaluation::main_chain,
    &StratifiedClassificationEvaluation::side_chain};

std::array<Rate, metrics.size()> Rates(const ClassificationEvaluationResult & row, const ClassificationEvaluationResult & base)
{
    Rate loss;
    if (base.known_effective_accuracy && row.known_effective_accuracy)
        loss = 100. * (*base.known_effective_accuracy - *row.known_effective_accuracy);
    return {row.known_effective_accuracy, row.closed_accuracy, row.per_element[1].recall,
        loss, row.unknown_recall, row.unknown_false_acceptance, row.known_false_rejection};
}

struct Moments
{
    std::size_t count{};
    double mean{}, m2{};

    void Add(Rate value)
    {
        if (!value) return;
        const auto delta = *value - mean;
        mean += delta / static_cast<double>(++count);
        m2 += delta * (*value - mean);
    }
};

void WriteRun(std::ostream & out, const SensitivityRun & run, int seed, int step,
    const ClassificationEvaluationResult & base)
{
    const auto & row = run.evaluation.all;
    const auto & elements = row.per_element;
    out << step / 100. << ',';
    if (seed) out << seed;
    out << ',' << run.exit_code << ',' << (run.exit_code == 0) << ',' << (run.exit_code == 0) << ',';
    CsvString(out, run.reason);
    out << ',' << run.seconds << ',';
    CsvString(out, run.sweeps);
    out << ',' << run.csv_sha256 << ',' << row.labeled_count << ',' << row.excluded_label_count << ','
        << row.unavailable_count << ',' << row.labeled_count - elements[3].support << ','
        << elements[0].true_positive + elements[1].true_positive + elements[2].true_positive << ','
        << row.closed_correct << ',' << elements[1].support << ',' << elements[1].true_positive << ','
        << elements[3].support << ',' << elements[3].true_positive << ','
        << row.confusion[3][0] + row.confusion[3][1] + row.confusion[3][2];
    for (const auto value : Rates(row, base))
    {
        out << ',';
        if (value) out << *value;
    }
    out << '\n';
}

} // namespace

json::object EvaluateSensitivitySchedule(std::ostream & runs, std::ostream & summary,
    const SensitivityRun & baseline, const StratifiedClassificationEvaluation & unavailable,
    const std::function<SensitivityRun(int, int)> & refit)
{
    if (baseline.exit_code || !baseline.evaluation.all.labeled_count)
        throw std::invalid_argument("Coordinate sensitivity requires a qualified baseline with usable non-hydrogen labels.");
    for (auto * stream : {&runs, &summary})
    {
        stream->imbue(std::locale::classic());
        *stream << std::setprecision(std::numeric_limits<double>::max_digits10);
    }
    runs << "sigma,seed,exit_code,qualified,available,reason,seconds,sweeps,csv_sha256,labeled,excluded,unavailable,"
        "known_support,known_correct,closed_correct,n_support,n_correct,other_support,other_unknown,other_accepted";
    summary << "sigma,scope,chain,planned,qualified,available";
    for (auto name : metrics)
    {
        runs << ',' << name;
        summary << ',' << name << "_mean," << name << "_sd," << name << "_n";
    }
    runs << '\n';
    summary << '\n';

    std::array<std::vector<SensitivityRun>, 11> groups;
    groups[0].push_back(baseline);
    WriteRun(runs, baseline, 0, 0, baseline.evaluation.all);
    for (int seed = 188; seed <= 192; ++seed)
        for (int step = 1; step <= 10; ++step)
        {
            auto run = refit(seed, step);
            if (run.exit_code) run.evaluation = unavailable;
            WriteRun(runs, run, seed, step, baseline.evaluation.all);
            runs.flush();
            groups[static_cast<std::size_t>(step)].push_back(std::move(run));
        }

    json::array availability;
    constexpr std::array scopes{"conditional", "end_to_end"};
    std::array<Rate, 2> integral{0., 0.};
    for (std::size_t step = 0; step < groups.size(); ++step)
    {
        const auto & group = groups[step];
        std::size_t qualified{}, available{}, legacy_donor_unavailable{};
        for (const auto & run : group)
        {
            qualified += run.exit_code == 0;
            available += run.exit_code == 0;
            legacy_donor_unavailable += run.exit_code == 0 && run.legacy_donor_unavailable;
        }
        const double sigma = static_cast<double>(step) / 100.;
        availability.emplace_back(json::object{{"sigma",sigma},{"planned",group.size()},
            {"qualified",qualified},{"available",available},{"legacy_available",available - legacy_donor_unavailable},
            {"legacy_donor_unavailable",legacy_donor_unavailable}});
        for (std::size_t scope = 0; scope < scopes.size(); ++scope)
            for (std::size_t chain = 0; chain < chains.size(); ++chain)
            {
                std::array<Moments, metrics.size()> stats{};
                for (const auto & run : group)
                {
                    if (!scope && run.exit_code) continue;
                    const auto values = Rates(run.evaluation.*strata[chain], baseline.evaluation.*strata[chain]);
                    for (std::size_t i = 0; i < values.size(); ++i) stats[i].Add(values[i]);
                }
                summary << sigma << ',' << scopes[scope] << ',' << chains[chain] << ',' << group.size()
                    << ',' << qualified << ',' << available;
                for (const auto & stat : stats)
                {
                    summary << ',';
                    if (stat.count) summary << stat.mean;
                    summary << ',';
                    if (stat.count > 1) summary << std::sqrt(stat.m2 / static_cast<double>(stat.count - 1));
                    summary << ',' << stat.count;
                }
                summary << '\n';
                // Trapezoid weights for equally spaced 0.01 Å steps divided by the 0.10 Å range.
                if (!chain && integral[scope])
                {
                    if (!stats.front().count) integral[scope].reset();
                    else *integral[scope] += stats.front().mean * (step == 0 || step == 10 ? .05 : .1);
                }
            }
    }
    return {{"availability",std::move(availability)},{"R",json::object{
        {scopes[0],json::value_from(integral[0])},{scopes[1],json::value_from(integral[1])}}}};
}

} // namespace rhbm_gem::core::command_internal

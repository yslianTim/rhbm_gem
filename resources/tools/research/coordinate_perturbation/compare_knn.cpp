#include "core/classifier/ElementClassifier.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <algorithm>
#include <exception>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>

using namespace rhbm_gem;
using namespace rhbm_gem::core::classifier;

namespace {

void WriteVote(std::ostream & out, const KnnClassifier & knn, const KnnNeighbors & neighbors,
    const FittedClassificationModel & fit, const ClassValues & scores)
{
    auto vote = knn.Vote(neighbors, kClassificationNeighbors);
    if (!vote.predicted_class) throw std::runtime_error(vote.failure);
    AdjustKnnPriors(vote.proportions, fit.Integrated().priors, kClassificationPriorAlpha);
    const auto winner = static_cast<std::size_t>(std::ranges::max_element(vote.proportions) - vote.proportions.begin());
    const auto decision = DecideIntegratedRejection(scores, winner, fit.IntegratedCalibration());
    constexpr std::array names{"predicted", "unknown", "ambiguous", "unavailable"};
    out << ',' << kClassificationClasses[winner] << ',' << names.at(static_cast<std::size_t>(decision.status)) << ',';
    for (const auto & point : neighbors.rows) out << point.sample_index << ' ';
}

} // namespace

int main(int argc, char ** argv) try
{
    if (argc != 4) throw std::invalid_argument("Expected frozen v8 JSON, baseline SQLite and current SQLite");
    const auto fit = FittedClassificationModel::Load(argv[1]);
    const auto & state = fit.Integrated();
    if (fit.ArtifactSha256() != kClassificationArtifactSha256 ||
        !std::ranges::all_of(state.metric_scales, [](double scale) { return scale == 1.; }))
        throw std::runtime_error("Expected v8 with unit metric scales");
    std::vector<std::size_t> labels;
    for (const auto & id : fit.Identities()) labels.push_back(id.label);
    std::vector<std::size_t> order(labels.size());
    std::iota(order.begin(), order.end(), 0);
    const auto geometry = KnnClassifier::Fit(state.references, labels, order, 2, kClassificationClasses.size());
    const auto global = KnnClassifier::Fit(state.references, labels, order, 5, kClassificationClasses.size());

    const auto load = [](const char * path) {
        return DataRepository(path, DataRepository::Access::ReadOnly).LoadModel("9KAY");
    };
    const auto model = load(argv[3]);
    const auto current = PrepareClassificationFeatures(*model).targets;
    const bool baseline = std::string_view(argv[2]) == argv[3];
    const auto original = baseline ? current : PrepareClassificationFeatures(*load(argv[2])).targets;
    if (original.size() != current.size()) throw std::runtime_error("Changed target population");

    std::cout << "atom_serial_id,Z,main,arm,x0,x1,x2,x3,x4,nc_C,nc_N,nc_O,"
                 "v8_vote,v8_status,v8_neighbors,global_vote,global_status,global_neighbors\n";
    std::vector<std::string> rows(current.size());
    std::vector<std::exception_ptr> errors(current.size());
#ifdef USE_OPENMP
    #pragma omp parallel for num_threads(4) schedule(static)
#endif
    for (std::size_t i = 0; i < current.size(); ++i)
    {
        try
        {
            const auto & a = original[i];
            const auto & b = current[i];
            if (a.serial != b.serial) throw std::runtime_error("Changed Output serial");
            const auto & atom = *model->FindAtomPtr(b.serial);
            std::ostringstream out;
            out << std::setprecision(17);
            const auto compare = [&](const char * arm, const ClassificationFeatures & g, const ClassificationFeatures & s) {
                out << b.serial << ',' << static_cast<int>(atom.GetElement()) << ',' << atom.IsMainChainAtom() << ',' << arm;
                if (!s.own_signal)
                {
                    // No accepted JCE signal. Both classifiers abstain before neighbor search.
                    out << ",,,,,,,," << ",,unavailable," << ",,unavailable,\n";
                    return;
                }
                const auto x = state.Transform(g.geometry.value(), s.own_signal.value());
                const auto candidates = geometry.Nearest(x, kClassificationCandidates);
                const auto local = RerankKnnCandidates(candidates.rows, kClassificationNeighbors, x,
                    state.references, state.metric_scales);
                const auto direct = global.Nearest(x, kClassificationNeighbors);
                const auto scores = ScoreIntegratedRejection(x, state.references, labels);
                for (double value : x) out << ',' << value;
                for (double value : scores) out << ',' << value;
                WriteVote(out, geometry, local, fit, scores);
                WriteVote(out, global, direct, fit, scores);
                out << '\n';
            };
            if (baseline) compare("P00", a, a);
            else
            {
                compare("P10", b, a);
                compare("P01", a, b);
                compare("P11", b, b);
            }
            rows[i] = out.str();
        }
        catch (...) { errors[i] = std::current_exception(); }
    }
    for (const auto & error : errors)
        if (error) std::rethrow_exception(error);
    for (const auto & row : rows) std::cout << row;
    if (!std::cout) throw std::runtime_error("Failed to write comparison");
    return 0;
}
catch (const std::exception & e)
{
    std::cerr << e.what() << '\n';
    return 1;
}

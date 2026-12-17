#include "core/classifier/ElementClassifier.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>

using namespace rhbm_gem;
using namespace rhbm_gem::core::classifier;

int main(int argc, char ** argv) try
{
    const bool verify = argc == 6 && std::string_view(argv[5]) == "--verify-prefixes";
    if (argc != 5 && !verify)
        throw std::invalid_argument("Expected model.json key baseline.db current.db [--verify-prefixes]");
    const auto fit = FittedClassificationModel::Load(argv[1]);
    if (fit.ArtifactSha256() != kClassificationArtifactSha256) throw std::runtime_error("Unexpected model");
    const auto & state = fit.Integrated();
    std::vector<std::size_t> labels;
    for (const auto & id : fit.Identities()) labels.push_back(id.label);
    std::vector<std::size_t> order(labels.size());
    std::iota(order.begin(), order.end(), 0);
    const auto knn = KnnClassifier::Fit(state.references, labels, order, state.dimensions, kClassificationClasses.size());
    const auto load = [&](const char * path) {
        return DataRepository(path, DataRepository::Access::ReadOnly).LoadModel(argv[2]);
    };
    const bool baseline = std::string_view(argv[3]) == argv[4];
    const auto model = load(argv[4]);
    const auto current = PrepareClassificationFeatures(*model).targets;
    const auto original = baseline ? current : PrepareClassificationFeatures(*load(argv[3])).targets;
    if (current.size() != original.size()) throw std::runtime_error("Changed target count");
    std::cout << "serial,Z,main,arm,x0,x1,x2,x3,x4,x5,x6,C,N,O,k15,k30,k50,k100,neighbors\n";
    std::vector<std::string> rows(current.size());
    std::vector<std::exception_ptr> errors(rows.size());
#ifdef USE_OPENMP
    #pragma omp parallel for num_threads(4) schedule(static)
#endif
    for (std::size_t i = 0; i < rows.size(); ++i)
    {
        try
        {
            const auto & now = current[i];
            const auto & base = original[i];
            if (now.serial != base.serial) throw std::runtime_error("Changed serial");
            const auto & atom = *model->FindAtomPtr(now.serial);
            std::ostringstream out;
            out << std::setprecision(17);
            const auto evaluate = [&](const char * arm, const auto & geometry, const auto & signal) {
                out << now.serial << ',' << static_cast<int>(atom.GetElement()) << ',' << atom.IsMainChainAtom() << ',' << arm;
                if (!geometry || !signal)
                {
                    out << std::string(FeatureVector{}.size() + 8, ',') << '\n';
                    return;
                }
                const auto x = state.Transform(*geometry, *signal);
                for (const auto value : x) out << ',' << value;
                const auto scores = ScoreIntegratedRejection(x, state.references, labels);
                for (const auto score : scores) out << ',' << score;
                const auto top = knn.Nearest(x, 100);
                if (!top.failure.empty()) throw std::runtime_error(top.failure);
                for (const auto k : {15u, 30u, 50u, 100u})
                {
                    // Independent searches verify prefix equivalence; only Top-100 supplies votes.
                    if (verify && k < 100 && !std::ranges::equal(knn.Nearest(x, k).rows, std::span(top.rows).first(k)))
                        throw std::runtime_error("KNN prefix mismatch");
                    auto vote = knn.Vote(top, k);
                    AdjustKnnPriors(vote.proportions, state.priors, kClassificationPriorAlpha);
                    const auto winner = std::ranges::max_element(vote.proportions) - vote.proportions.begin();
                    out << ',' << kClassificationClasses[static_cast<std::size_t>(winner)];
                }
                out << ',';
                for (const auto & neighbor : top.rows) out << neighbor.sample_index << ' ';
                out << '\n';
            };
            if (baseline) evaluate("P00", now.geometry, now.own_signal);
            else
            {
                evaluate("P10", now.geometry, base.own_signal);
                evaluate("P01", base.geometry, now.own_signal);
                evaluate("P11", now.geometry, now.own_signal);
            }
            rows[i] = out.str();
        }
        catch (...) { errors[i] = std::current_exception(); }
    }
    for (const auto & error : errors)
        if (error) std::rethrow_exception(error);
    for (const auto & row : rows) std::cout << row;
    return 0;
}
catch (const std::exception & error)
{
    std::cerr << error.what() << '\n';
    return 1;
}

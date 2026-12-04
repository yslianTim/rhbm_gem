#include "RejectionScores.hpp"
#include "core/classifier/ElementClassifier.hpp"
#include "core/features/JointSignalFeatures.hpp"

#include <boost/json.hpp>

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>

using namespace rhbm_gem::core;
using namespace rhbm_gem::core::classifier;
namespace fs = std::filesystem;
namespace json = boost::json;

namespace {

using Clock = std::chrono::steady_clock;
constexpr std::string_view kLabels = "CNOS";
constexpr double kNeighborRadius = 2.;

struct Target
{
    ClassificationFeatures features;
    std::string element, component;
    int boundary;
};

std::vector<Target> LoadTargets(const fs::path & path)
{
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot read " + path.string());
    std::string line;
    std::getline(input, line);
    std::vector<Target> rows;
    while (std::getline(input, line))
    {
        std::array<std::string, 13> field;
        std::istringstream data(line);
        for (auto & value : field)
            if (!std::getline(data, value, '\t')) throw std::runtime_error("Invalid target row in " + path.string());
        Target row{{.serial = std::stoi(field[0]), .signal_unavailable_reason = field[7]},
            field[1], field[2], std::stoi(field[4])};
        if (field[5] == "1") row.features.geometry = {std::stod(field[8]), std::stod(field[9])};
        if (field[6] == "1") row.features.own_signal = {std::stod(field[10]), std::stod(field[11]), std::stod(field[12])};
        rows.push_back(std::move(row));
    }
    return rows;
}

FeatureVector Decode(const ClassificationFeatures & row, bool normalize, bool normalize_before_decode = false)
{
    auto geometry = row.geometry.value();
    if (normalize_before_decode) geometry[0] /= kNeighborRadius;
    const auto signal = row.own_signal ? std::span<const double>(*row.own_signal) : std::span<const double>{};
    auto result = DecodeClassificationFeatures(geometry, signal);
    if (normalize && !normalize_before_decode) result[0] /= kNeighborRadius;
    return result;
}

struct Fit
{
    FittedClassificationState state;
    KnnClassifier geometry;
    std::vector<std::size_t> baseline_indices;
    bool normalized;
};

using ReferenceTargets = std::vector<ClassificationFeatures>;

Fit Train(const ReferenceTargets & targets, std::span<const ClassificationReferenceIdentity> identities,
    bool normalized, double signal_weight, bool normalize_before_decode = false)
{
    Fit fit{.normalized = normalized};
    auto & state = fit.state;
    state.dimensions = FeatureVector{}.size();
    std::vector<std::size_t> labels, indices;
    std::array<std::size_t, 3> counts{};
    for (std::size_t i = 0; i < identities.size(); ++i)
    {
        if (identities[i].label == 3) continue;
        indices.push_back(labels.size());
        fit.baseline_indices.push_back(i);
        labels.push_back(identities[i].label);
        ++counts[identities[i].label];
        state.references.push_back(Decode(targets[i], normalized, normalize_before_decode));
    }
    for (std::size_t cls = 0; cls < counts.size(); ++cls)
        state.priors[cls] = static_cast<double>(counts[cls]) / static_cast<double>(labels.size());
    std::vector<double> column, magnitudes;
    column.reserve(labels.size());
    for (const auto & row : state.references) magnitudes.push_back(row[2]);
    state.asinh_anchors[2] = features::NonnegativeSignalMedian(std::move(magnitudes));
    for (std::size_t axis = 0; axis < state.dimensions; ++axis)
    {
        column.clear();
        for (auto & row : state.references)
        {
            row[axis] = TransformNonlinearValue(row[axis], state.asinh_anchors[axis]);
            column.push_back(row[axis]);
        }
        state.mad[axis] = features::FitFrozenMadColumn(column);
        state.metric_scales[axis] = axis < 2 ? 1. : std::sqrt(signal_weight);
        for (auto & row : state.references)
            row[axis] = features::TransformFrozenMadValue(row[axis], state.mad[axis]);
    }
    // Projecting columns 0–1 gives both Geometry states over the same qualified inventory.
    fit.geometry = KnnClassifier::Fit(state.references, labels, indices, 2, 3);
    return fit;
}

FeatureVector Project(const Fit & fit, const ClassificationFeatures & row, bool normalize_before_decode = false)
{
    auto result = Decode(row, fit.normalized, normalize_before_decode);
    for (std::size_t axis = 0; axis < (row.own_signal ? 5u : 2u); ++axis)
        result[axis] = features::TransformFrozenMadValue(
            TransformNonlinearValue(result[axis], fit.state.asinh_anchors[axis]), fit.state.mad[axis]);
    return result;
}

struct Decision
{
    char element{'-'};
    FeatureVector coordinates{};
    KnnNeighbors candidates, neighbors;
    std::vector<double> votes, scores;
};

std::vector<double> Vote(const Fit & fit, const KnnNeighbors & neighbors, std::vector<double> & raw)
{
    const auto voted = fit.geometry.Vote(neighbors, kClassificationNeighbors);
    if (!voted.predicted_class) throw std::runtime_error("Research KNN failed: " + voted.failure);
    raw = voted.proportions;
    auto adjusted = raw;
    AdjustKnnPriors(adjusted, std::span(fit.state.priors).first<3>(), kClassificationPriorAlpha);
    return adjusted;
}

Decision Classify(const Fit & fit, const ClassificationFeatures & row, bool normalize_before_decode = false)
{
    if (!row.geometry) return {};
    Decision result;
    result.coordinates = Project(fit, row, normalize_before_decode);
    result.candidates = fit.geometry.Nearest(result.coordinates,
        row.own_signal ? kClassificationCandidates : kClassificationNeighbors);
    if (!result.candidates.failure.empty()) throw std::runtime_error(result.candidates.failure);
    result.neighbors = row.own_signal ?
        RerankKnnCandidates(result.candidates.rows, kClassificationNeighbors, result.coordinates,
            fit.state.references, fit.state.metric_scales) : result.candidates;
    result.scores = Vote(fit, result.neighbors, result.votes);
    result.element = kLabels[static_cast<std::size_t>(std::ranges::max_element(result.scores) - result.scores.begin())];
    return result;
}

json::object Describe(const FittedClassificationState & state, std::size_t classes)
{
    json::array columns, priors;
    for (std::size_t i = 0; i < classes; ++i) priors.emplace_back(state.priors[i]);
    for (std::size_t axis = 0; axis < state.dimensions; ++axis)
    {
        const auto & col = state.mad[axis];
        columns.emplace_back(json::object{{"anchor", json::value_from(state.asinh_anchors[axis])},
            {"active", col.active}, {"fallback", col.zero_mad_fallback}, {"exponent", col.exponent},
            {"median", std::scalbn(static_cast<double>(col.lower + col.half_gap), col.exponent)},
            {"scaled_lower", static_cast<double>(col.lower)}, {"scaled_upper", static_cast<double>(col.upper)},
            {"scaled_half_gap", static_cast<double>(col.half_gap)},
            {"scaled_multiplier", static_cast<double>(col.multiplier)},
            {"scaled_denominator", static_cast<double>(col.denominator)},
            {"mad_scale", std::scalbn(static_cast<double>(col.denominator), col.exponent)},
            {"metric_scale", state.metric_scales[axis]}});
    }
    return {{"columns", std::move(columns)}, {"priors", std::move(priors)}, {"references", state.references.size()}};
}

bool SameBits(double left, double right)
{
    return std::bit_cast<std::uint64_t>(left) == std::bit_cast<std::uint64_t>(right);
}

bool SameVector(const FeatureVector & left, const FeatureVector & right)
{
    return std::ranges::equal(left, right, SameBits);
}

bool SameDistances(const KnnNeighbors & left, const KnnNeighbors & right)
{
    return std::ranges::equal(left.rows, right.rows, [](const auto & a, const auto & b) {
        return SameBits(a.squared_distance, b.squared_distance);
    });
}

template<class Key>
std::size_t Overlap(std::span<const KnnNeighbor> left, std::span<const KnnNeighbor> right, Key right_key)
{
    return static_cast<std::size_t>(std::ranges::count_if(left, [&](const auto & value) {
        return std::ranges::any_of(right, [&](const auto & other) { return value.sample_index == right_key(other); });
    }));
}

std::size_t PositionalOverlap(std::span<const KnnNeighbor> left, std::span<const KnnNeighbor> right,
    std::span<const std::size_t> indices)
{
    std::size_t matches{};
    for (std::size_t i = 0; i < std::min(left.size(), right.size()); ++i)
        matches += left[i].sample_index == indices[right[i].sample_index];
    return matches;
}

std::array<double, 2> Contributions(const Fit & fit, const Decision & decision)
{
    std::array<double, 2> group{};
    for (const auto & neighbor : decision.neighbors.rows)
        for (std::size_t i = 0; i < (decision.candidates.rows.size() == kClassificationCandidates ? 5u : 2u); ++i)
        {
            const auto delta = (decision.coordinates[i] - fit.state.references[neighbor.sample_index][i]) *
                fit.state.metric_scales[i];
            group[i >= 2] += delta * delta;
        }
    for (auto & value : group) if (!decision.neighbors.rows.empty()) value /= static_cast<double>(decision.neighbors.rows.size());
    return group;
}

ReferenceTargets LoadReferences(const fs::path & folder, std::span<const ClassificationReferenceIdentity> identities)
{
    ReferenceTargets targets;
    std::string source;
    std::vector<Target> rows;
    std::size_t i{};
    for (const auto & id : identities)
    {
        if (id.accession != source)
        {
            if (i != rows.size()) throw std::runtime_error("Unexpected reference targets for " + source);
            source = id.accession;
            rows = LoadTargets(folder / (source + ".tsv"));
            i = 0;
        }
        if (i >= rows.size()) throw std::runtime_error("Too few reference targets for " + source);
        const auto & row = rows[i++];
        if (!row.features.geometry || !row.features.own_signal || row.features.serial != id.serial ||
            row.element != std::string(1, kLabels[id.label]))
            throw std::runtime_error("Reference qualification differs from B0 for " + source);
        targets.push_back(row.features);
    }
    if (i != rows.size()) throw std::runtime_error("Unexpected reference targets for " + source);
    return targets;
}

void ScoreTargets(const Fit & fit, const KnnClassifier & global, std::span<const FeatureVector> rejection_references,
    std::span<const std::size_t> labels,
    std::span<const Target> targets, const fs::path & output, [[maybe_unused]] int jobs,
    std::span<const cno_research::LocalScale> density = {})
{
    const auto start = Clock::now();
    std::vector<std::string> results(targets.size());
    std::vector<std::exception_ptr> errors(targets.size());
    std::vector<std::array<double, 2>> times(targets.size());
#ifdef USE_OPENMP
    #pragma omp parallel for num_threads(jobs) schedule(static)
#endif
    for (std::size_t q = 0; q < targets.size(); ++q)
    try
    {
        const auto & target = targets[q];
        const auto & row = target.features;
        const auto first = Clock::now();
        const auto b3 = Classify(fit, row);
        auto geometry_only = row;
        geometry_only.own_signal.reset();
        const auto fallback = row.own_signal ? Classify(fit, geometry_only) : b3;
        const auto second = Clock::now();
        cno_research::Nonconformities scores;
        if (row.geometry) scores = cno_research::Score(b3.coordinates, rejection_references, labels,
            row.own_signal.has_value(), !density.empty());
        const auto third = Clock::now();
        auto votes = b3.scores;
        std::ranges::sort(votes, std::greater<>{});
        double global_distance{};
        if (row.geometry)
        {
            const auto nearest = row.own_signal ? global.Nearest(b3.coordinates, kClassificationNeighbors) : b3.neighbors;
            if (!nearest.failure.empty()) throw std::runtime_error(nearest.failure);
            for (const auto & neighbor : nearest.rows) global_distance += neighbor.squared_distance;
            global_distance /= static_cast<double>(nearest.rows.size());
        }
        std::ostringstream out;
        out << std::setprecision(17) << row.serial << '\t' << target.element << '\t' << target.component << '\t'
            << target.boundary << '\t' << (row.geometry ? (row.own_signal ? "integrated" : "fallback") : "unavailable")
            << '\t' << b3.element << '\t' << fallback.element << '\t';
        if (!votes.empty()) out << votes[0] << '\t' << votes[0] - votes[1] << '\t' << global_distance;
        else out << "\t\t";
        for (const auto * branch : {&scores.geometry, &scores.signal, &scores.integrated})
            for (const auto & cls : *branch)
                for (const auto score : cls)
                {
                    out << '\t';
                    if (row.geometry && (branch == &scores.geometry || row.own_signal)) out << score;
                }
        if (!density.empty())
            for (const auto scale_index : {2u, 4u})
                for (const auto with_signal : {false, true})
                    for (std::size_t cls = 0; cls < 3; ++cls)
                    {
                        const auto & values = with_signal ? scores.integrated[cls] : scores.geometry[cls];
                        const auto nearest = with_signal ? scores.nearest_integrated[cls] : scores.nearest_geometry[cls];
                        const auto & scales = with_signal ? density[nearest].integrated : density[nearest].geometry;
                        for (const auto value : values)
                        {
                            out << '\t';
                            if (row.geometry && (!with_signal || row.own_signal))
                                out << cno_research::RelativeScore(value, scales[scale_index]);
                        }
                    }
        out << '\n';
        results[q] = std::move(out).str();
        times[q] = {std::chrono::duration<double>(second - first).count(),
            std::chrono::duration<double>(third - second).count()};
    }
    catch (...) { errors[q] = std::current_exception(); }
    for (const auto & error : errors) if (error) std::rethrow_exception(error);
    const auto finish = Clock::now();
    std::ofstream rows(output.string() + ".tsv");
    rows.exceptions(std::ios::badbit | std::ios::failbit);
    rows << "serial\ttruth\tcomponent\tboundary\tbranch\tB3\tmasked_B3\tmax_score\tmargin\tglobal_distance";
    for (const auto branch : {"G", "S", "I"})
        for (const auto label : {"C", "N", "O"})
            for (const auto m : cno_research::kRejectionNeighbors)
                rows << '\t' << branch << '_' << label << '_' << m;
    if (!density.empty())
        for (const auto local_k : {5u, 15u})
            for (const auto branch : {'G', 'I'})
                for (char element : std::string_view("CNO"))
                    for (auto m : cno_research::kRejectionNeighbors)
                        rows << '\t' << branch << local_k << '_' << element << '_' << m;
    rows << '\n';
    for (const auto & result : results) rows << result;
    rows.flush();
    std::array<double, 2> totals{};
    for (const auto & row : times)
        for (std::size_t i = 0; i < row.size(); ++i) totals[i] += row[i];
    std::ofstream(output.string() + ".time.json") << json::serialize(json::object{
        {"worker_seconds_conditional_and_masked", totals[0]}, {"worker_seconds_rejection_all_diagnostics", totals[1]},
        {"combined_wall_seconds", std::chrono::duration<double>(finish - start).count()},
        {"publication_seconds", std::chrono::duration<double>(Clock::now() - finish).count()}}) << '\n';
}

} // namespace

int main(int argc, char ** argv)
try
{
    if (argc < 6) throw std::invalid_argument("Usage: compare B0_ARTIFACT FEATURES_DIR OUTPUT_DIR JOBS [--scores|--half-reference-scores|--local-density-scores] PDB ...");
    const auto start = Clock::now();
    const ElementClassifier b0(FittedClassificationModel::Load(argv[1]));
    const auto after_load = Clock::now();
    const fs::path data(argv[2]), output(argv[3]);
    [[maybe_unused]] const int jobs = std::stoi(argv[4]);
    fs::create_directories(output);
    const auto references = LoadReferences(data, b0.Model().Identities());
    const auto b1 = Train(references, b0.Model().Identities(), false, .1);
    const auto b2 = Train(references, b0.Model().Identities(), true, .1);
    const auto direct = Train(references, b0.Model().Identities(), true, .1, true);
    const auto b3 = Train(references, b0.Model().Identities(), true, 1.);
    std::vector<std::size_t> indices(b3.baseline_indices.size()), labels;
    std::iota(indices.begin(), indices.end(), 0u);
    for (const auto i : b3.baseline_indices) labels.push_back(b0.Model().Identities()[i].label);
    const auto global = KnnClassifier::Fit(b3.state.references, labels, indices, 5, 3);
    const auto metadata = json::object{{"B0_integrated", Describe(b0.Model().Integrated(), 4)},
        {"B0_full_geometry", Describe(b0.Model().FullGeometry(), 4)},
        {"B0_qualified_geometry", Describe(b0.Model().QualifiedGeometry(), 4)},
        {"B1", Describe(b1.state, 3)}, {"B2", Describe(b2.state, 3)}, {"B3", Describe(b3.state, 3)},
        {"B2_reference_coordinate_mismatches", std::ranges::count_if(indices, [&](auto i) {
            return !SameVector(b1.state.references[i], b2.state.references[i]); })},
        {"B2_direct_reference_coordinate_mismatches", std::ranges::count_if(indices, [&](auto i) {
            return !SameVector(b1.state.references[i], direct.state.references[i]); })},
        {"load_seconds", std::chrono::duration<double>(after_load - start).count()},
        {"fit_seconds", std::chrono::duration<double>(Clock::now() - after_load).count()}};
    std::ofstream(output / "fit.json") << json::serialize(metadata) << '\n';
    const auto mode = std::string_view(argv[5]);
    const bool thinning = mode == "--half-reference-scores";
    const bool local = mode == "--local-density-scores";
    const bool score_only = thinning || local || mode == "--scores";
    if (jobs < 1 || jobs > 4 || (score_only && argc < 7)) throw std::invalid_argument("Expected 1–4 jobs and at least one PDB ID");
    std::vector<cno_research::LocalScale> density;
    if (local)
    {
        density.resize(labels.size());
        std::vector<std::exception_ptr> errors(labels.size());
#ifdef USE_OPENMP
        #pragma omp parallel for num_threads(jobs) schedule(static)
#endif
        for (std::size_t i = 0; i < labels.size(); ++i)
        {
            try { density[i] = cno_research::ReferenceScale(b3.state.references, labels, i); }
            catch (...) { errors[i] = std::current_exception(); }
        }
        for (const auto & error : errors) if (error) std::rethrow_exception(error);
    }
    std::vector<FeatureVector> half_references;
    std::vector<std::size_t> half_labels;
    if (thinning)
    {
        std::array<std::size_t, 3> seen{};
        for (std::size_t i = 0; i < labels.size(); ++i)
            if (seen[labels[i]]++ % 2 == 0)
            {
                half_references.push_back(b3.state.references[i]);
                half_labels.push_back(labels[i]);
            }
    }
    for (int arg = score_only ? 6 : 5; arg < argc; ++arg)
    {
        const auto targets = LoadTargets(data / (std::string(argv[arg]) + ".tsv"));
        if (score_only)
        {
            const auto rejection_references = thinning ? std::span(half_references) : std::span(b3.state.references);
            const auto rejection_labels = thinning ? std::span(half_labels) : std::span(labels);
            ScoreTargets(b3, global, rejection_references, rejection_labels, targets, output / argv[arg], jobs, density);
            std::cout << argv[arg] << ' ' << targets.size() << " score rows\n";
            continue;
        }
        std::vector<std::string> results(targets.size());
        std::vector<std::exception_ptr> errors(targets.size());
        std::vector<std::array<double, 4>> times(targets.size());
        const auto query_start = Clock::now();
#ifdef USE_OPENMP
        #pragma omp parallel for num_threads(jobs) schedule(static)
#endif
        for (std::size_t q = 0; q < targets.size(); ++q)
        try
        {
            const auto & target = targets[q];
            const auto & row = target.features;
            ClassificationTrace baseline;
            const auto original = b0.Predict(row, &baseline);
            const auto first = Clock::now();
            const auto p1 = Classify(b1, row);
            const auto second = Clock::now();
            const auto p2 = Classify(b2, row);
            const auto third = Clock::now();
            const auto p3 = Classify(b3, row);
            const auto fourth = Clock::now();
            const auto p_direct = Classify(direct, row, true);
            char global_prediction = p3.element;
            std::size_t global_in_gate{}, global_in_conditional{};
            double max_direct_delta{};
            if (row.geometry && row.own_signal)
            {
                const auto nearest = global.Nearest(p3.coordinates, kClassificationNeighbors);
                std::vector<double> raw_votes;
                const auto scores = Vote(b3, nearest, raw_votes);
                global_prediction = kLabels[static_cast<std::size_t>(std::ranges::max_element(scores) - scores.begin())];
                const auto value = [](const auto & n) { return n.sample_index; };
                global_in_gate = Overlap(nearest.rows, p3.candidates.rows, value);
                global_in_conditional = Overlap(nearest.rows, p3.neighbors.rows, value);
            }
            const auto fifth = Clock::now();
            for (std::size_t i = 0; i < p2.coordinates.size(); ++i)
                max_direct_delta = std::max(max_direct_delta, std::abs(p1.coordinates[i] - p_direct.coordinates[i]));
            const auto baseline_index = [&](const auto & n) { return b1.baseline_indices[n.sample_index]; };
            std::array<std::size_t, 4> composition0{}, composition1{};
            for (const auto & n : baseline.candidates) ++composition0[n.label];
            for (const auto & n : p1.candidates.rows) ++composition1[n.label];
            const auto contribution2 = Contributions(b2, p2), contribution3 = Contributions(b3, p3);
            std::ostringstream out;
            out << std::setprecision(17) << row.serial << '\t' << target.element << '\t' << target.component << '\t'
                << target.boundary << '\t' << (row.geometry ? (row.own_signal ? "integrated" : "fallback") : "unavailable")
                << '\t' << (original.element ? kLabels[*original.element] : '-') << '\t'
                << p1.element << '\t' << p2.element << '\t' << p3.element << '\t' << global_prediction << '\t'
                << SameVector(p1.coordinates, p2.coordinates) << '\t' << SameDistances(p1.candidates, p2.candidates) << '\t'
                << SameDistances(p1.neighbors, p2.neighbors) << '\t' << (p1.candidates.rows == p2.candidates.rows) << '\t'
                << (p1.neighbors.rows == p2.neighbors.rows) << '\t' << (p1.votes == p2.votes) << '\t'
                << (p1.scores == p2.scores) << '\t' << p_direct.element << '\t' << max_direct_delta << '\t'
                << Overlap(baseline.candidates, p1.candidates.rows, baseline_index) << '\t'
                << Overlap(baseline.neighbors, p1.neighbors.rows, baseline_index) << '\t'
                << PositionalOverlap(baseline.neighbors, p1.neighbors.rows, b1.baseline_indices) << '\t'
                << Overlap(p2.neighbors.rows, p3.neighbors.rows, [](const auto & n) { return n.sample_index; }) << '\t'
                << global_in_gate << '\t' << global_in_conditional;
            for (auto value : composition0) out << '\t' << value;
            for (auto value : composition1) out << '\t' << value;
            for (auto value : contribution2) out << '\t' << value;
            for (auto value : contribution3) out << '\t' << value;
            out << '\n';
            results[q] = std::move(out).str();
            times[q] = {std::chrono::duration<double>(second - first).count(),
                std::chrono::duration<double>(third - second).count(),
                std::chrono::duration<double>(fourth - third).count(),
                std::chrono::duration<double>(fifth - fourth).count()};
        }
        catch (...) { errors[q] = std::current_exception(); }
        for (const auto & error : errors) if (error) std::rethrow_exception(error);
        const auto finish = Clock::now();
        const std::string name(argv[arg]);
        std::ofstream rows(output / (name + ".tsv"));
        rows.exceptions(std::ios::badbit | std::ios::failbit);
        rows << "serial\ttruth\tcomponent\tboundary\tbranch\tB0\tB1\tB2\tB3\tglobal\tcoordinates_equal\t"
             << "geometry_distances_equal\tintegrated_distances_equal\tcandidates_equal\tneighbors_equal\tvotes_equal\tscores_equal\t"
             << "B2_direct\tB2_direct_max_delta\tB0_B1_candidates\tB0_B1_neighbors\tB0_B1_rank\tB2_B3_neighbors\t"
             << "global_in_gate\tglobal_in_conditional\tB0_C\tB0_N\tB0_O\tB0_S\tB1_C\tB1_N\tB1_O\tB1_S\t"
             << "B2_geometry_distance\tB2_signal_distance\tB3_geometry_distance\tB3_signal_distance\n";
        for (const auto & result : results) rows << result;
        rows.flush();
        std::array<double, 4> totals{};
        for (const auto & row : times)
            for (std::size_t i = 0; i < row.size(); ++i) totals[i] += row[i];
        std::ofstream(output / (name + ".time.json")) << json::serialize(json::object{
            {"worker_seconds_B1_B2_B3_direct_plus_global", json::value_from(totals)},
            {"combined_wall_seconds", std::chrono::duration<double>(finish - query_start).count()},
            {"publication_seconds", std::chrono::duration<double>(Clock::now() - finish).count()}}) << '\n';
        std::cout << name << ' ' << targets.size() << " results\n";
    }
}
catch (const std::exception & error)
{
    std::cerr << error.what() << '\n';
    return 1;
}

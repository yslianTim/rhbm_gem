#include "core/classifier/KnnClassifier.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <tuple>

namespace rhbm_gem::core::classifier {
namespace {

const double kMinGap = std::sqrt(std::numeric_limits<double>::min());
const double kSmallCoordinateMagnitude = 2 * kMinGap / std::numeric_limits<double>::epsilon();

bool Better(const KnnNeighbor & lhs, const KnnNeighbor & rhs)
{
    return std::tie(lhs.squared_distance, lhs.sample_index) < std::tie(rhs.squared_distance, rhs.sample_index);
}

} // namespace

KnnNeighbors RerankKnnCandidates(std::span<const KnnNeighbor> candidates, std::size_t k,
    const FeatureVector & query, std::span<const FeatureVector> references,
    std::span<const double> scales)
{
    if (candidates.size() < k) return {{}, "insufficient-eligible-geometry-candidates"};
    KnnNeighbors result;
    result.rows.reserve(candidates.size());
    for (const auto & neighbor : candidates)
    {
        const auto row = neighbor.sample_index;
        if (row >= references.size()) return {{}, "missing-geometry-candidate"};
        const auto & point = references[row];
        double squared{};
        for (std::size_t i = 0; i < scales.size(); ++i)
        {
            const auto gap = query[i] - point[i];
            const auto delta = gap * scales[i];
            const auto contribution = delta * delta;
            if (gap != 0. && contribution < std::numeric_limits<double>::min())
                return {{}, "nonzero-coordinate-gap-squares-below-normal-range"};
            squared += contribution;
        }
        if (!std::isfinite(squared)) return {{}, "squared-distance-bound-overflow"};
        result.rows.push_back({squared, neighbor.sample_index, neighbor.label});
    }
    auto last = result.rows.begin() + static_cast<std::ptrdiff_t>(k);
    std::partial_sort(result.rows.begin(), last, result.rows.end(), Better);
    result.rows.resize(k);
    return result;
}

void AdjustKnnPriors(std::span<double> scores, std::span<const double> priors, double alpha)
{
    for (std::size_t i = 0; i < scores.size(); ++i)
        scores[i] = scores[i] > 0. ? std::log(scores[i]) - alpha * std::log(priors[i]) :
            -std::numeric_limits<double>::infinity();
    const double largest = *std::ranges::max_element(scores);
    double sum{};
    for (auto & score : scores) { score = std::exp(score - largest); sum += score; }
    for (auto & score : scores) score /= sum;
}

KnnClassifier KnnClassifier::Fit(std::span<const FeatureVector> features, std::span<const std::size_t> labels,
    std::span<const std::size_t> indices, std::size_t dimensions, std::size_t classes)
{
    if (features.empty() || features.size() != labels.size() || labels.size() != indices.size() ||
        dimensions == 0 || dimensions > std::tuple_size_v<FeatureVector> || classes < 2)
        throw std::invalid_argument("Invalid KNN training dimensions.");
    KnnClassifier model;
    model.m_dimensions = dimensions;
    model.m_classes = classes;
    model.m_points.reserve(features.size());
    model.m_min = model.m_max = features.front();
    std::set<std::size_t> identities;
    std::vector<bool> present(classes);
    for (std::size_t row = 0; row < features.size(); ++row)
    {
        if (labels[row] >= classes || !identities.insert(indices[row]).second)
            throw std::invalid_argument("Invalid KNN label or duplicate training identity.");
        present[labels[row]] = true;
        Point point{{}, indices[row], labels[row]};
        for (std::size_t axis = 0; axis < dimensions; ++axis)
        {
            const auto value = features[row][axis];
            if (!std::isfinite(value)) throw std::invalid_argument("Nonfinite KNN training coordinate.");
            point.coordinates[axis] = value;
            model.m_min[axis] = std::min(model.m_min[axis], value);
            model.m_max[axis] = std::max(model.m_max[axis], value);
            if (std::abs(value) < 2 * kSmallCoordinateMagnitude)
                model.m_small_coordinates[axis].push_back(value);
        }
        model.m_points.push_back(point);
    }
    if (std::ranges::find(present, false) != present.end())
        throw std::invalid_argument("KNN training is missing a class.");
    for (auto & values : model.m_small_coordinates)
    {
        std::ranges::sort(values);
        values.erase(std::unique(values.begin(), values.end()), values.end());
    }
    return model;
}

KnnNeighbors KnnClassifier::Nearest(const FeatureVector & query, std::size_t k) const
{
    if (k == 0 || k > m_points.size()) return {{}, "k-out-of-range"};
    // Certify the distance bound for the complete training population. Near zero, binary64
    // spacing alone cannot prove that nonzero coordinate gaps square normally.
    double diagonal{};
    for (std::size_t axis = 0; axis < m_dimensions; ++axis)
    {
        const auto value = query[axis];
        if (!std::isfinite(value)) return {{}, "nonfinite-query-coordinate"};
        const auto farthest = std::max(std::abs(value - m_min[axis]), std::abs(value - m_max[axis]));
        const auto infinity = std::numeric_limits<double>::infinity();
        diagonal = std::nextafter(diagonal + std::nextafter(farthest * farthest, infinity), infinity);
        if (!std::isfinite(diagonal)) return {{}, "squared-distance-bound-overflow"};
        if (std::abs(value) < kSmallCoordinateMagnitude)
        {
            const auto & values = m_small_coordinates[axis];
            const auto lower = std::ranges::lower_bound(values, value);
            const auto upper = lower != values.end() && *lower == value ? lower + 1 : lower;
            if ((lower != values.begin() && (value - *(lower - 1)) < kMinGap) ||
                (upper != values.end() && (*upper - value) < kMinGap))
                return {{}, "nonzero-coordinate-gap-squares-below-normal-range"};
        }
    }

    KnnNeighbors result;
    auto & heap = result.rows;
    heap.reserve(k);
    for (const auto & point : m_points)
    {
        double squared{};
        for (std::size_t axis = 0; axis < m_dimensions; ++axis)
        {
            const auto delta = query[axis] - point.coordinates[axis];
            squared += delta * delta;
        }
        const KnnNeighbor candidate{squared, point.sample_index, point.label};
        if (heap.size() < k)
        {
            heap.push_back(candidate);
            std::push_heap(heap.begin(), heap.end(), Better);
        }
        else if (Better(candidate, heap.front()))
        {
            std::pop_heap(heap.begin(), heap.end(), Better);
            heap.back() = candidate;
            std::push_heap(heap.begin(), heap.end(), Better);
        }
    }
    std::sort_heap(heap.begin(), heap.end(), Better);
    return result;
}

KnnVote KnnClassifier::Vote(const KnnNeighbors & neighbors, std::size_t k) const
{
    KnnVote result;
    if (!neighbors.failure.empty() || k == 0 || k > neighbors.rows.size())
    {
        result.failure = neighbors.failure.empty() ? "k-out-of-range" : neighbors.failure;
        return result;
    }
    std::vector<std::size_t> votes(m_classes);
    for (std::size_t i = 0; i < k; ++i) ++votes.at(neighbors.rows[i].label);
    const auto winner = std::ranges::max_element(votes);
    result.predicted_class = static_cast<std::size_t>(winner - votes.begin());
    result.tie = std::ranges::count(votes, *winner) > 1;
    result.proportions.reserve(m_classes);
    for (const auto count : votes)
        result.proportions.push_back(static_cast<double>(count) / static_cast<double>(k));
    return result;
}

} // namespace rhbm_gem::core::classifier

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
    std::span<const std::size_t> row_index, std::span<const std::size_t> axes, std::span<const double> scales)
{
    KnnNeighbors result;
    result.rows.reserve(candidates.size());
    for (const auto & neighbor : candidates)
    {
        const auto row = row_index.empty() ? neighbor.sample_index : row_index[neighbor.sample_index];
        if (row >= references.size()) return {{}, "missing-geometry-candidate"};
        const auto & point = references[row];
        double squared{};
        for (std::size_t i = 0; i < axes.size(); ++i)
        {
            const auto axis = axes[i];
            const auto gap = query[axis] - point[axis];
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
    std::span<const std::size_t> indices, std::size_t dimensions, std::size_t classes,
    std::span<const double> distance_axis_scales)
{
    if (features.empty() || features.size() != labels.size() || labels.size() != indices.size() ||
        dimensions == 0 || dimensions > kLocalFittingFeatureCount || classes < 2 ||
        (!distance_axis_scales.empty() && distance_axis_scales.size() != dimensions))
        throw std::invalid_argument("Invalid KNN training dimensions.");
    KnnClassifier model;
    model.m_dimensions = dimensions;
    model.m_classes = classes;
    model.m_axis_scales.fill(1.);
    for (std::size_t axis = 0; axis < distance_axis_scales.size(); ++axis)
    {
        const auto scale = distance_axis_scales[axis];
        if (!std::isfinite(scale) || scale <= 0.)
            throw std::invalid_argument("KNN active distance scales must be finite and positive.");
        model.m_axis_scales[axis] = scale;
        model.m_weighted |= scale != 1.;
    }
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
            if (std::abs(value) < 2 * kSmallCoordinateMagnitude / model.m_axis_scales[axis])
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

KnnNeighbors KnnClassifier::Nearest(const FeatureVector & query, std::size_t k,
    std::optional<std::size_t> diagnostic_label) const
{
    if (k == 0 || k > m_points.size()) return {{}, "k-out-of-range"};
    // Certify the distance bound for the complete training population. Near zero, binary64
    // spacing alone cannot prove that nonzero coordinate gaps square normally.
    double diagonal{};
    for (std::size_t axis = 0; axis < m_dimensions; ++axis)
    {
        const auto value = query[axis];
        if (!std::isfinite(value)) return {{}, "nonfinite-query-coordinate"};
        const auto scale = m_axis_scales[axis];
        const auto farthest = std::max(std::abs(value - m_min[axis]), std::abs(value - m_max[axis])) * scale;
        const auto infinity = std::numeric_limits<double>::infinity();
        diagonal = std::nextafter(diagonal + std::nextafter(farthest * farthest, infinity), infinity);
        if (!std::isfinite(diagonal)) return {{}, "squared-distance-bound-overflow"};
        if (std::abs(value) < kSmallCoordinateMagnitude / scale)
        {
            const auto & values = m_small_coordinates[axis];
            const auto lower = std::ranges::lower_bound(values, value);
            const auto upper = lower != values.end() && *lower == value ? lower + 1 : lower;
            if ((lower != values.begin() && (value - *(lower - 1)) * scale < kMinGap) ||
                (upper != values.end() && (*upper - value) * scale < kMinGap))
                return {{}, "nonzero-coordinate-gap-squares-below-normal-range"};
        }
    }

    KnnNeighbors result;
    auto & heap = result.rows;
    heap.reserve(k);
    const auto scan = [&]<bool weighted>() {
        for (const auto & point : m_points)
        {
            double squared{};
            for (std::size_t axis = 0; axis < m_dimensions; ++axis)
            {
                auto delta = query[axis] - point.coordinates[axis];
                if constexpr (weighted) delta *= m_axis_scales[axis];
                squared += delta * delta;
            }
            const KnnNeighbor candidate{squared, point.sample_index, point.label};
            if (diagnostic_label)
            {
                auto & nearest = point.label == *diagnostic_label ? result.nearest_same : result.nearest_different;
                if (!nearest || Better(candidate, *nearest)) nearest = candidate;
            }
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
    };
    if (m_weighted) scan.operator()<true>();
    else scan.operator()<false>();
    std::sort_heap(heap.begin(), heap.end(), Better);
    return result;
}

ClassificationPrediction KnnClassifier::Vote(const KnnNeighbors & neighbors, std::size_t k) const
{
    ClassificationPrediction result;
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
    result.probabilities.reserve(m_classes);
    for (const auto count : votes)
        result.probabilities.push_back(static_cast<double>(count) / static_cast<double>(k));
    return result;
}

ClassificationPrediction KnnClassifier::Predict(const FeatureVector & query, std::size_t k) const
{
    return Vote(Nearest(query, k), k);
}

} // namespace rhbm_gem::core::classifier

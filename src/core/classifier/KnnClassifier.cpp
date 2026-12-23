#include "core/classifier/KnnClassifier.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <tuple>

namespace rhbm_gem::core::classifier {
namespace {

const double kMinGap = std::sqrt(std::numeric_limits<double>::min());
const double kSmallCoordinateMagnitude = 2 * kMinGap / std::numeric_limits<double>::epsilon();

bool Better(const KnnNeighbor & lhs, const KnnNeighbor & rhs)
{
    return std::tie(lhs.squared_distance, lhs.sample_index) < std::tie(rhs.squared_distance, rhs.sample_index);
}

double FiniteSquare(double delta)
{
    const auto square = delta * delta;
    if (!std::isfinite(square)) throw std::runtime_error("Classification squared coordinate gap overflow.");
    return square;
}

} // namespace

void AdjustKnnPriors(ClassValues & scores, const ClassValues & priors)
{
    for (std::size_t i = 0; i < scores.size(); ++i)
        scores[i] = scores[i] > 0. ? std::log(scores[i]) - kClassificationPriorAlpha * std::log(priors[i]) :
            -std::numeric_limits<double>::infinity();
    const double largest = *std::ranges::max_element(scores);
    double sum{};
    for (auto & score : scores) { score = std::exp(score - largest); sum += score; }
    for (auto & score : scores) score /= sum;
}

KnnClassifier::KnnClassifier(std::span<const FeatureVector> references)
{
    if (references.size() < kClassificationNeighbors)
        throw std::invalid_argument("Insufficient KNN references.");
    m_min = m_max = references.front();
    for (const auto & point : references)
        for (std::size_t axis = 0; axis < point.size(); ++axis)
        {
            const auto value = point[axis];
            if (!std::isfinite(value)) throw std::invalid_argument("Nonfinite KNN training coordinate.");
            m_min[axis] = std::min(m_min[axis], value);
            m_max[axis] = std::max(m_max[axis], value);
            if (std::abs(value) < 2 * kSmallCoordinateMagnitude)
                m_small_coordinates[axis].push_back(value);
        }
    for (auto & values : m_small_coordinates)
    {
        std::ranges::sort(values);
        values.erase(std::unique(values.begin(), values.end()), values.end());
    }
}

KnnNeighbors KnnClassifier::Nearest(const FeatureVector & query, std::span<const FeatureVector> references,
    std::span<const ClassificationReferenceIdentity> identities) const
{
    if (references.size() != identities.size() || references.size() < kClassificationNeighbors)
        throw std::invalid_argument("Invalid KNN reference population.");
    // Certify the distance bound for the complete training population. Near zero, binary64
    // spacing alone cannot prove that nonzero coordinate gaps square normally.
    double diagonal{};
    for (std::size_t axis = 0; axis < query.size(); ++axis)
    {
        const auto value = query[axis];
        if (!std::isfinite(value))
            throw std::runtime_error("Classification integrated search failed: nonfinite-query-coordinate");
        const auto farthest = std::max(std::abs(value - m_min[axis]), std::abs(value - m_max[axis]));
        const auto infinity = std::numeric_limits<double>::infinity();
        diagonal = std::nextafter(diagonal + std::nextafter(farthest * farthest, infinity), infinity);
        if (!std::isfinite(diagonal))
            throw std::runtime_error("Classification integrated search failed: squared-distance-bound-overflow");
        if (std::abs(value) < kSmallCoordinateMagnitude)
        {
            const auto & values = m_small_coordinates[axis];
            const auto lower = std::ranges::lower_bound(values, value);
            const auto upper = lower != values.end() && *lower == value ? lower + 1 : lower;
            if ((lower != values.begin() && (value - *(lower - 1)) < kMinGap) ||
                (upper != values.end() && (*upper - value) < kMinGap))
                throw std::runtime_error("Classification integrated search failed: nonzero-coordinate-gap-squares-below-normal-range");
        }
    }

    KnnNeighbors result;
    result.minimum_squared.fill(std::numeric_limits<double>::infinity());
    auto & heap = result.rows;
    for (std::size_t row = 0; row < references.size(); ++row)
    {
#ifdef RHBM_GEM_TEST_INSTRUMENTATION
        ++result.visited;
#endif
        const auto & point = references[row];
        double prefix{};
        for (std::size_t axis = 0; axis + 1 < query.size(); ++axis)
            prefix += FiniteSquare(query[axis] - point[axis]);
        // The original scalar voting tail can contract to FMA. Rejection rounds
        // the final square separately, just like the LORO calibration distances.
        const auto tail = query.back() - point.back();
        const auto squared = prefix + FiniteSquare(tail);
        if (!std::isfinite(squared)) throw std::runtime_error("Classification integrated distance overflow.");
        const auto label = identities[row].label;
        auto & minimum = result.minimum_squared.at(label);
        minimum = std::min(minimum, squared);

        // Validated model rows are ordered by source ID, then serial.
        const KnnNeighbor candidate{prefix + tail * tail, row, label};
        if (row < heap.size())
        {
            heap[row] = candidate;
            if (row + 1 == heap.size()) std::make_heap(heap.begin(), heap.end(), Better);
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

ClassValues KnnNeighbors::Vote() const
{
    ClassValues votes{};
    for (const auto & neighbor : rows) ++votes[neighbor.label];
    for (auto & vote : votes) vote /= kClassificationNeighbors;
    return votes;
}

} // namespace rhbm_gem::core::classifier

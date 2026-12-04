#include "core/classifier/OpenSetRejection.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace rhbm_gem::core::classifier {
namespace {

double SquaredGap(double left, double right)
{
    const auto gap = left - right;
    const auto squared = gap * gap;
    if (!std::isfinite(squared) || (gap != 0. && squared < std::numeric_limits<double>::min()))
        throw std::runtime_error("Class-conditional squared coordinate gap exceeds binary64 limits.");
    return squared;
}

class NearestGeometry
{
public:
    void Add(double distance)
    {
        auto heap = std::span(m_distances).first(m_size);
        if (m_size == m_distances.size())
        {
            if (distance >= m_distances.front()) return;
            std::ranges::pop_heap(heap);
            m_distances.back() = distance;
        }
        else m_distances[m_size++] = distance;
        std::ranges::push_heap(std::span(m_distances).first(m_size));
    }

    double Mean()
    {
        if (m_size != m_distances.size()) throw std::invalid_argument("Insufficient class-conditional references.");
        std::ranges::sort_heap(m_distances);
        double sum{};
        for (const auto value : m_distances) sum += value;
        if (!std::isfinite(sum)) throw std::runtime_error("Class-conditional distance sum exceeds binary64 limits.");
        return sum / static_cast<double>(m_distances.size());
    }

private:
    std::array<double, kGeometryRejectionNeighbors> m_distances{};
    std::size_t m_size{};
};

double CutoffCompatibility(double score, double cutoff)
{
    if (score == 0.) return cutoff == 0. ? .5 : 1.;
    if (score <= cutoff) return 1. / (1. + score / cutoff);
    const auto ratio = cutoff / score;
    return ratio / (1. + ratio);
}

} // namespace

RejectionScores ScoreOpenSet(const FeatureVector & query, std::span<const FeatureVector> references,
    std::span<const std::size_t> labels, bool integrated, bool geometry)
{
    if (labels.size() != references.size()) throw std::invalid_argument("Mismatched rejection references and labels.");
    std::array<NearestGeometry, kClassificationClasses.size()> nearest_geometry;
    RejectionScores result;
    result.integrated.fill(std::numeric_limits<double>::infinity());
    for (std::size_t index = 0; index < references.size(); ++index)
    {
        const auto & point = references[index];
        const auto label = labels[index];
        const auto squared_geometry = SquaredGap(query[0], point[0]) + SquaredGap(query[1], point[1]);
        if (!std::isfinite(squared_geometry)) throw std::runtime_error("Class-conditional Geometry distance overflow.");
        if (geometry) nearest_geometry.at(label).Add(squared_geometry);
        if (!integrated) continue;
        auto squared_integrated = squared_geometry;
        for (std::size_t axis = 2; axis < query.size(); ++axis)
            squared_integrated += SquaredGap(query[axis], point[axis]);
        if (!std::isfinite(squared_integrated)) throw std::runtime_error("Class-conditional Integrated distance overflow.");
        result.integrated.at(label) = std::min(result.integrated.at(label), squared_integrated);
    }
    if (integrated && !std::ranges::all_of(result.integrated, [](double value) { return std::isfinite(value); }))
        throw std::invalid_argument("Missing Integrated rejection reference class.");
    if (geometry)
        for (std::size_t label = 0; label < result.geometry.size(); ++label)
            result.geometry[label] = nearest_geometry[label].Mean();
    return result;
}

RejectionCalibration FitRejectionCalibration(
    std::array<std::vector<double>, kClassificationClasses.size()> samples, RejectionView view)
{
    const auto alpha = view == RejectionView::Geometry ? kGeometryRejectionAlpha : kIntegratedRejectionAlpha;
    RejectionCalibration result;
    for (std::size_t label = 0; label < samples.size(); ++label)
    {
        auto & scores = samples[label];
        if (scores.empty() || !std::ranges::all_of(scores, [](double v) { return std::isfinite(v) && v >= 0.; }))
            throw std::invalid_argument("Rejection calibration requires finite scores for every CNO class in each view.");
        result.support[label] = scores.size();
        const auto ordinal = static_cast<std::size_t>(std::ceil((1. - alpha) * static_cast<double>(scores.size())));
        std::ranges::nth_element(scores, scores.begin() + static_cast<std::ptrdiff_t>(ordinal - 1));
        result.cutoffs[label] = scores[ordinal - 1];
    }
    return result;
}

RejectionDecision DecideOpenSet(const RejectionScores & scores, std::size_t candidate,
    const RejectionCalibration & integrated, const RejectionCalibration & geometry)
{
    RejectionDecision result;
    for (std::size_t label = 0; label < result.compatible.size(); ++label)
    {
        const auto i = scores.integrated[label];
        const auto g = scores.geometry[label];
        const auto ti = integrated.cutoffs[label];
        const auto tg = geometry.cutoffs[label];
        result.compatible[label] = i <= ti && g <= tg;
        result.compatibility[label] = std::min(CutoffCompatibility(i, ti), CutoffCompatibility(g, tg));
    }
    if (result.compatible.at(candidate)) result.status = PredictionStatus::Predicted;
    else if (std::ranges::any_of(result.compatible, [](bool compatible) { return compatible; }))
        result.status = PredictionStatus::Ambiguous;
    return result;
}

} // namespace rhbm_gem::core::classifier

#include "core/classifier/OpenSetRejection.hpp"

#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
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

double GeometrySquaredDistance(const FeatureVector & query, const FeatureVector & point)
{
    const auto squared = SquaredGap(query[0], point[0]) + SquaredGap(query[1], point[1]);
    if (!std::isfinite(squared)) throw std::runtime_error("Class-conditional Geometry distance overflow.");
    return squared;
}

void AccumulateIntegrated(const FeatureVector & query, const FeatureVector & point,
    double squared, double & minimum)
{
    for (std::size_t axis = 2; axis < query.size(); ++axis)
        squared += SquaredGap(query[axis], point[axis]);
    if (!std::isfinite(squared)) throw std::runtime_error("Class-conditional Integrated distance overflow.");
    minimum = std::min(minimum, squared);
}

void RequireIntegratedSupport(const ClassValues & scores)
{
    if (!std::ranges::all_of(scores, [](double value) { return std::isfinite(value); }))
        throw std::invalid_argument("Missing Integrated rejection reference class.");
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

RejectionDecision FinalizeDecision(RejectionDecision result, std::size_t candidate)
{
    if (result.compatible.at(candidate)) result.status = PredictionStatus::Predicted;
    else if (std::ranges::any_of(result.compatible, [](bool compatible) { return compatible; }))
        result.status = PredictionStatus::Ambiguous;
    return result;
}

} // namespace

ClassValues ScoreIntegratedRejection(const FeatureVector & query, std::span<const FeatureVector> references,
    std::span<const std::size_t> labels)
{
    if (labels.size() != references.size()) throw std::invalid_argument("Mismatched rejection references and labels.");
    ClassValues result;
    result.fill(std::numeric_limits<double>::infinity());
    for (std::size_t index = 0; index < references.size(); ++index)
    {
        const auto & point = references[index];
        AccumulateIntegrated(query, point, GeometrySquaredDistance(query, point), result.at(labels[index]));
    }
    RequireIntegratedSupport(result);
    return result;
}

RejectionScores ScoreLegacyDualView(const FeatureVector & query, std::span<const FeatureVector> references,
    std::span<const std::size_t> labels)
{
    if (labels.size() != references.size()) throw std::invalid_argument("Mismatched rejection references and labels.");
    std::array<NearestGeometry, kClassificationClasses.size()> nearest_geometry;
    RejectionScores result;
    result.integrated.fill(std::numeric_limits<double>::infinity());
    for (std::size_t index = 0; index < references.size(); ++index)
    {
        const auto & point = references[index];
        const auto label = labels[index];
        const auto squared_geometry = GeometrySquaredDistance(query, point);
        nearest_geometry.at(label).Add(squared_geometry);
        AccumulateIntegrated(query, point, squared_geometry, result.integrated.at(label));
    }
    RequireIntegratedSupport(result.integrated);
    for (std::size_t label = 0; label < result.geometry.size(); ++label)
        result.geometry[label] = nearest_geometry[label].Mean();
    return result;
}

std::size_t EmpiricalQuantileRank(double alpha, std::size_t support)
{
    if (!(alpha >= 0. && alpha < 1.) || support == 0)
        throw std::invalid_argument("Empirical quantile requires alpha in [0, 1) and positive support.");
    const auto ordinal = std::ceil((1. - alpha) * static_cast<double>(support));
    // Above binary64's exact integer range the rank cannot describe every sample.
    if (support > (std::uint64_t{1} << std::numeric_limits<double>::digits) ||
        ordinal < 1. || ordinal > static_cast<double>(support))
        throw std::invalid_argument("Empirical quantile rank is outside the supported sample range.");
    return static_cast<std::size_t>(ordinal);
}

RejectionCalibration FitRejectionCalibration(CalibrationClassScores samples, double alpha)
{
    RejectionCalibration result;
    for (std::size_t label = 0; label < samples.size(); ++label)
    {
        auto & scores = samples[label];
        if (scores.empty() || !std::ranges::all_of(scores, [](double v) { return std::isfinite(v) && v >= 0.; }))
            throw std::invalid_argument("Rejection calibration requires finite scores for every CNO class in each view.");
        result.support[label] = scores.size();
        const auto ordinal = EmpiricalQuantileRank(alpha, scores.size());
        std::ranges::nth_element(scores, scores.begin() + static_cast<std::ptrdiff_t>(ordinal - 1));
        result.cutoffs[label] = scores[ordinal - 1];
    }
    return result;
}

std::vector<std::size_t> FamilyWeightDenominators(std::span<const std::string> families)
{
    std::map<std::string_view, std::size_t> counts;
    for (const auto & family : families)
    {
        if (family.empty()) throw std::invalid_argument("Each family-balanced calibration source requires a family.");
        ++counts[family];
    }
    std::vector<std::size_t> result;
    for (const auto & family : families) result.push_back(counts.size() * counts.at(family));
    return result;
}

RejectionCalibration FitFamilyBalancedRejectionCalibration(std::span<const CalibrationClassScores> sources,
    std::span<const std::size_t> weight_denominators)
{
    using boost::multiprecision::cpp_int;
    if (sources.empty() || sources.size() != weight_denominators.size())
        throw std::invalid_argument("Weighted calibration requires one weight per source.");

    RejectionCalibration result;
    for (std::size_t label = 0; label < kClassificationClasses.size(); ++label)
    {
        std::vector<std::pair<double, std::size_t>> scores;
        std::vector<std::size_t> denominators;
        cpp_int common_denominator = 1;
        for (std::size_t i = 0; i < sources.size(); ++i)
        {
            const auto & samples = sources[i][label];
            if (samples.empty() || weight_denominators[i] == 0 ||
                samples.size() > std::numeric_limits<std::size_t>::max() / weight_denominators[i])
                throw std::invalid_argument("Weighted calibration requires positive CNO support and valid weights per source.");
            const auto denominator = samples.size() * weight_denominators[i];
            denominators.push_back(denominator);
            const auto remainder = (common_denominator % denominator).convert_to<std::size_t>();
            common_denominator *= denominator / std::gcd(denominator, remainder);
            for (const auto score : samples)
            {
                if (!std::isfinite(score) || score < 0.)
                    throw std::invalid_argument("Weighted calibration requires finite nonnegative scores.");
                scores.emplace_back(score == 0. ? 0. : score, i);
            }
        }

        std::vector<cpp_int> weights;
        cpp_int total = 0;
        for (std::size_t i = 0; i < sources.size(); ++i)
        {
            weights.emplace_back(common_denominator / denominators[i]);
            total += weights.back() * sources[i][label].size();
        }
        if (total != common_denominator) throw std::invalid_argument("Calibration source weights must sum to one.");

        // Compare exact integer masses to 19/20, including a CDF step at exactly 95%.
        std::ranges::sort(scores);
        const cpp_int threshold = (19 * total + 19) / 20;
        cpp_int cumulative = 0;
        for (const auto & [score, source] : scores)
        {
            cumulative += weights[source];
            if (cumulative < threshold) continue;
            result.cutoffs[label] = score;
            break;
        }
        result.support[label] = scores.size();
    }
    return result;
}

RejectionDecision DecideIntegratedRejection(const ClassValues & scores, std::size_t candidate,
    const RejectionCalibration & calibration)
{
    RejectionDecision result;
    for (std::size_t label = 0; label < result.compatible.size(); ++label)
    {
        result.compatible[label] = scores[label] <= calibration.cutoffs[label];
        result.compatibility[label] = CutoffCompatibility(scores[label], calibration.cutoffs[label]);
    }
    return FinalizeDecision(result, candidate);
}

RejectionDecision DecideLegacyDualView(const RejectionScores & scores, std::size_t candidate,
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
    return FinalizeDecision(result, candidate);
}

} // namespace rhbm_gem::core::classifier

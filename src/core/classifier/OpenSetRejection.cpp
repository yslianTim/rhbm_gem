#include "core/classifier/OpenSetRejection.hpp"

#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <cmath>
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

double ScoreTrainingNonconformity(const FeatureVector & query, std::span<const ReconstructionReferences> sources,
    std::size_t held_out, std::size_t label)
{
    if (held_out >= sources.size()) throw std::invalid_argument("Invalid held-out reconstruction.");
    double minimum = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < sources.size(); ++i)
    {
        if (i == held_out) continue;
        for (const auto & point : sources[i].at(label))
            AccumulateIntegrated(query, point, GeometrySquaredDistance(query, point), minimum);
    }
    if (!std::isfinite(minimum)) throw std::invalid_argument("Missing same-class LORO reference support.");
    return minimum;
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

} // namespace rhbm_gem::core::classifier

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

double GeometrySquaredDistance(const FeatureVector & query, const FeatureVector & point)
{
    double squared{};
    for (std::size_t axis = 0; axis < kGeometryDimensions; ++axis)
        squared += SquaredGap(query[axis], point[axis]);
    if (!std::isfinite(squared)) throw std::runtime_error("Class-conditional Geometry distance overflow.");
    return squared;
}

void AccumulateIntegrated(const FeatureVector & query, const FeatureVector & point,
    double squared, double & minimum)
{
    for (std::size_t axis = kGeometryDimensions; axis < query.size(); ++axis)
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

RejectionCalibration FitEmpiricalRejectionCalibration(std::span<const CalibrationClassScores> sources)
{
    if (sources.empty()) throw std::invalid_argument("Calibration requires LORO scores.");
    RejectionCalibration result;
    for (std::size_t label = 0; label < kClassificationClasses.size(); ++label)
    {
        std::vector<double> scores;
        for (const auto & source : sources)
        {
            if (source[label].empty())
                throw std::invalid_argument("Calibration requires positive CNO support per source.");
            for (const auto score : source[label])
            {
                if (!std::isfinite(score) || score < 0.)
                    throw std::invalid_argument("Calibration requires finite nonnegative scores.");
                scores.push_back(score == 0. ? 0. : score);
            }
        }
        std::ranges::sort(scores);
        // Exact one-based ceil(49 N / 50), with one observation per atom.
        const auto rank = scores.size() - scores.size() / kCalibrationAlphaDenominator;
        result.cutoffs[label] = scores[rank - 1];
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

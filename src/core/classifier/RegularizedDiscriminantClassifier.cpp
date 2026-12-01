#include "core/classifier/RegularizedDiscriminantClassifier.hpp"

#include <Eigen/Cholesky>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace rhbm_gem::core::classifier {

DiscriminantStatistics ComputeDiscriminantStatistics(
    std::span<const FeatureVector> features, std::span<const std::size_t> labels,
    std::size_t dimensions, std::size_t classes)
{
    if (features.size() != labels.size() || dimensions == 0 ||
        dimensions > kLocalFittingFeatureCount || classes < 2)
        throw std::invalid_argument("Invalid discriminant training dimensions.");
    DiscriminantStatistics result;
    result.count = features.size();
    const auto p = static_cast<Eigen::Index>(dimensions);
    result.classes.resize(classes);
    for (auto & element : result.classes)
    {
        element.mean = Eigen::VectorXd::Zero(p);
        element.scatter = Eigen::MatrixXd::Zero(p, p);
    }
    for (std::size_t i = 0; i < features.size(); ++i)
    {
        auto & element = result.classes.at(labels[i]);
        const auto row = Eigen::Map<const Eigen::VectorXd>(features[i].data(), p);
        if (!row.allFinite())
        {
            result.failure = "nonfinite-training-coordinate";
            return result;
        }
        const auto weight = 1.0 / static_cast<double>(++element.count);
        for (Eigen::Index j = 0; j < p; ++j) element.mean[j] = std::lerp(element.mean[j], row[j], weight);
    }
    if (std::ranges::any_of(result.classes, [](const auto & element) { return !element.count; }))
    {
        result.failure = "missing-training-class";
        return result;
    }
    if (features.size() <= classes)
    {
        result.failure = "insufficient-pooled-degrees-of-freedom";
        return result;
    }

    Eigen::VectorXd centered(p);
    for (std::size_t i = 0; i < features.size(); ++i)
    {
        auto & element = result.classes[labels[i]];
        centered = Eigen::Map<const Eigen::VectorXd>(features[i].data(), p) - element.mean;
        element.scatter.selfadjointView<Eigen::Lower>().rankUpdate(centered);
    }
    result.pooled_covariance = Eigen::MatrixXd::Zero(p, p);
    const double pooled_dof = static_cast<double>(features.size() - classes);
    for (auto & element : result.classes)
    {
        element.scatter.triangularView<Eigen::StrictlyUpper>() = element.scatter.transpose();
        if (!element.scatter.allFinite())
        {
            result.failure = "nonfinite-within-class-scatter";
            return result;
        }
        result.pooled_covariance += element.scatter / pooled_dof;
    }
    if (!result.pooled_covariance.allFinite()) result.failure = "nonfinite-pooled-covariance";
    return result;
}

RegularizedDiscriminantClassifier RegularizedDiscriminantClassifier::Fit(
    const DiscriminantStatistics & statistics, double alpha, double lambda)
{
    if (!std::isfinite(alpha) || alpha < 0 || alpha > 1 ||
        !std::isfinite(lambda) || lambda < 0 || lambda > 1)
        throw std::invalid_argument("Alpha and lambda must be finite and within [0, 1].");
    RegularizedDiscriminantClassifier model;
    model.m_failure = statistics.failure;
    if (!model.m_failure.empty()) return model;
    const auto & pooled = statistics.pooled_covariance;
    if (statistics.classes.size() < 2 || pooled.rows() == 0)
        throw std::invalid_argument("Missing discriminant statistics.");
    for (const auto & element : statistics.classes)
    {
        model.m_means.push_back(element.mean);
        model.m_empirical_log_priors.push_back(std::log(
            static_cast<long double>(element.count) / static_cast<long double>(statistics.count)));
    }
    auto matrix = Eigen::MatrixXd(pooled.rows(), pooled.cols());
    const auto factor_count = alpha == 0 ? std::size_t{1} : statistics.classes.size();
    for (std::size_t i = 0; i < factor_count; ++i)
    {
        const auto & element = statistics.classes[i];
        const auto fail = [&](std::string reason)
        {
            model.m_failure = std::move(reason) + (alpha == 0 ? " [pooled]" : " [class " + std::to_string(i) + "]");
        };
        if (alpha != 0 && element.count < 2)
        {
            fail("insufficient-class-degrees-of-freedom");
            break;
        }
        matrix = (1 - alpha) * pooled;
        if (alpha != 0) matrix += (alpha / static_cast<double>(element.count - 1)) * element.scatter;
        const double trace_mean = (matrix.diagonal() / static_cast<double>(matrix.rows())).sum();
        if (!matrix.allFinite() || !matrix.isApprox(matrix.transpose(), 0))
        {
            fail("nonfinite-or-asymmetric-covariance");
            break;
        }
        if (!std::isfinite(trace_mean) || trace_mean <= 0)
        {
            fail("nonpositive-or-nonfinite-covariance-trace");
            break;
        }
        matrix *= 1 - lambda;
        matrix.diagonal().array() += lambda * trace_mean;
        if (!matrix.allFinite())
        {
            fail("nonfinite-regularized-covariance");
            break;
        }
        const Eigen::LLT<Eigen::MatrixXd> factor(matrix);
        if (factor.info() != Eigen::Success)
        {
            fail("covariance-cholesky-failed");
            break;
        }
        Factor stored;
        stored.lower = factor.matrixL();
        const auto diagonal = stored.lower.diagonal().array();
        if (!(diagonal > 0).all() || !stored.lower.allFinite())
        {
            fail("invalid-cholesky-factor");
            break;
        }
        stored.diagnostics.log_determinant = 2 * diagonal.log().sum();
        stored.diagnostics.reciprocal_condition = factor.rcond();
        const auto rcond = stored.diagnostics.reciprocal_condition;
        if (!std::isfinite(stored.diagnostics.log_determinant) || !std::isfinite(rcond) ||
            rcond <= std::numeric_limits<double>::epsilon() * static_cast<double>(matrix.rows()))
        {
            fail("covariance-numerically-singular");
            break;
        }
        model.m_factors.push_back(std::move(stored));
    }
    return model;
}

std::vector<CovarianceDiagnostics> RegularizedDiscriminantClassifier::Diagnostics() const
{
    std::vector<CovarianceDiagnostics> diagnostics;
    for (const auto & factor : m_factors) diagnostics.push_back(factor.diagnostics);
    return diagnostics;
}

const Eigen::MatrixXd & RegularizedDiscriminantClassifier::CholeskyFactor(std::size_t label) const
{
    return m_factors.at(m_factors.size() == 1 ? 0 : label).lower;
}

std::optional<std::vector<long double>> RegularizedDiscriminantClassifier::Scores(const FeatureVector & features) const
{
    if (!m_failure.empty()) return std::nullopt;
    const auto query = Eigen::Map<const Eigen::VectorXd>(features.data(), m_means.front().size());
    if (!query.allFinite()) return std::nullopt;
    std::vector<long double> scores;
    scores.reserve(m_means.size());
    Eigen::VectorXd whitened(query.size());
    for (std::size_t i = 0; i < m_means.size(); ++i)
    {
        const auto & factor = m_factors[m_factors.size() == 1 ? 0 : i];
        whitened = query - m_means[i];
        factor.lower.triangularView<Eigen::Lower>().solveInPlace(whitened);
        long double squared{};
        for (const auto value : whitened)
            squared += static_cast<long double>(value) * value;
        const long double score = -0.5L * (squared + factor.diagnostics.log_determinant);
        if (!std::isfinite(score)) return std::nullopt;
        scores.push_back(score);
    }
    return scores;
}

ClassificationPrediction RegularizedDiscriminantClassifier::Posterior(
    std::span<const long double> scores, PriorPolicy prior) const
{
    ClassificationPrediction result;
    if (scores.empty())
    {
        result.failure = m_failure.empty() ? "nonfinite-discriminant-input-or-score" : m_failure;
        return result;
    }
    // The uniform log prior is the same additive constant for every class.
    std::vector<long double> values(scores.begin(), scores.end());
    if (prior == PriorPolicy::Empirical)
        for (std::size_t i = 0; i < values.size(); ++i) values[i] += m_empirical_log_priors[i];
    const auto maximum = std::ranges::max_element(values);
    result.predicted_class = static_cast<std::size_t>(maximum - values.begin());
    result.tie = std::ranges::count(values, *maximum) > 1;
    const auto max_score = *maximum;
    long double total{};
    for (auto & value : values)
    {
        value -= max_score;
        total += std::exp(value);
    }
    const auto log_total = std::log(total);
    result.log_probabilities.reserve(values.size());
    result.probabilities.reserve(values.size());
    for (const auto value : values)
    {
        result.log_probabilities.push_back(value - log_total);
        result.probabilities.push_back(static_cast<double>(std::exp(result.log_probabilities.back())));
    }
    return result;
}

ClassificationPrediction RegularizedDiscriminantClassifier::Predict(const FeatureVector & features, PriorPolicy prior) const
{
    const auto scores = Scores(features);
    return Posterior(scores ? std::span<const long double>(*scores) : std::span<const long double>{}, prior);
}

std::array<ClassificationPrediction, 2> RegularizedDiscriminantClassifier::PredictPriors(const FeatureVector & features) const
{
    const auto scores = Scores(features);
    const auto values = scores ? std::span<const long double>(*scores) : std::span<const long double>{};
    return {Posterior(values, PriorPolicy::Uniform), Posterior(values, PriorPolicy::Empirical)};
}

} // namespace rhbm_gem::core::classifier

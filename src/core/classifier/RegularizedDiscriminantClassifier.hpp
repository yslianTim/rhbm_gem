#pragma once

#include "core/classifier/ClassificationMetrics.hpp"
#include "core/classifier/FeatureScaler.hpp"

#include <Eigen/Core>

namespace rhbm_gem::core::classifier {

enum class PriorPolicy { Uniform, Empirical };
inline constexpr std::array kDiscriminantPriors{PriorPolicy::Uniform, PriorPolicy::Empirical};

struct DiscriminantClassStatistics
{
    std::size_t count{};
    Eigen::VectorXd mean;
    Eigen::MatrixXd scatter;
};

struct DiscriminantStatistics
{
    std::size_t count{};
    std::vector<DiscriminantClassStatistics> classes;
    Eigen::MatrixXd pooled_covariance;
    std::string failure;
};

DiscriminantStatistics ComputeDiscriminantStatistics(
    std::span<const FeatureVector> features, std::span<const std::size_t> labels,
    std::size_t dimensions, std::size_t classes);

struct CovarianceDiagnostics
{
    double log_determinant{}, reciprocal_condition{};
};

class RegularizedDiscriminantClassifier
{
public:
    static RegularizedDiscriminantClassifier Fit(const DiscriminantStatistics & statistics, double alpha, double lambda);
    const std::string & Failure() const { return m_failure; }
    std::vector<CovarianceDiagnostics> Diagnostics() const;
    const Eigen::MatrixXd & CholeskyFactor(std::size_t label) const;

    ClassificationPrediction Predict(const FeatureVector & features, PriorPolicy prior) const;
    std::array<ClassificationPrediction, 2> PredictPriors(const FeatureVector & features) const;

private:
    struct Factor
    {
        Eigen::MatrixXd lower;
        CovarianceDiagnostics diagnostics;
    };
    std::optional<std::vector<long double>> Scores(const FeatureVector & features) const;
    ClassificationPrediction Posterior(std::span<const long double> scores, PriorPolicy prior) const;

    std::vector<Eigen::VectorXd> m_means;
    std::vector<Factor> m_factors;
    std::vector<long double> m_empirical_log_priors;
    std::string m_failure;
};

} // namespace rhbm_gem::core::classifier

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <rhbm_gem/utils/hrl/RHBMHelper.hpp>

namespace rg = rhbm_gem;

namespace
{
template <typename Callable>
void ExpectInvalidArgumentMessage(
    Callable && callable,
    const std::string & expected_message)
{
    try
    {
        callable();
        FAIL() << "Expected std::invalid_argument";
    }
    catch (const std::invalid_argument & ex)
    {
        EXPECT_EQ(expected_message, ex.what());
    }
}

Eigen::VectorXd MakeVector(std::initializer_list<double> values)
{
    Eigen::VectorXd result(static_cast<Eigen::Index>(values.size()));
    Eigen::Index index{ 0 };
    for (double value : values)
    {
        result(index++) = value;
    }
    return result;
}

rg::RHBMDiagonalMatrix MakeDiagonal(std::initializer_list<double> values)
{
    rg::RHBMDiagonalMatrix result(static_cast<Eigen::Index>(values.size()));
    result.diagonal() = MakeVector(values);
    return result;
}

rg::RHBMMemberDataset MakeDataset(
    const Eigen::MatrixXd & X,
    const Eigen::VectorXd & y)
{
    return rg::RHBMMemberDataset{ X, y };
}

int AlternateThreadCount(int thread_count)
{
    return (thread_count == 1) ? 2 : 1;
}
} // namespace

TEST(RHBMHelperTest, BuildMemberDatasetTransformsSamplesToLogQuadraticDataset)
{
    const LocalPotentialSampleList sampling_entries{
        LocalPotentialSample{ 2.0, SamplingPoint{ 1.0 } },
        LocalPotentialSample{ 4.0, SamplingPoint{ 2.0 } }
    };

    const auto dataset{
        rhbm_gem::rhbm_helper::BuildMemberDataset(
            sampling_entries,
            0.0,
            3.0)
    };

    Eigen::MatrixXd expected_X(2, 2);
    expected_X << 1.0, -0.5,
                  1.0, -2.0;
    EXPECT_TRUE(dataset.X.isApprox(expected_X, 1e-12));
    EXPECT_TRUE(dataset.y.isApprox(MakeVector({ std::log(2.0), std::log(4.0) }), 1e-12));
}

TEST(RHBMHelperTest, BuildMemberDatasetFiltersByRangeAndPositiveResponse)
{
    const LocalPotentialSampleList sampling_entries{
        LocalPotentialSample{ 2.0, SamplingPoint{ 0.5 } },
        LocalPotentialSample{ 3.0, SamplingPoint{ 1.0 } },
        LocalPotentialSample{ -1.0, SamplingPoint{ 2.0 } },
        LocalPotentialSample{ 5.0, SamplingPoint{ 3.0 } },
        LocalPotentialSample{ 7.0, SamplingPoint{ 3.5 } }
    };

    const auto dataset{
        rhbm_gem::rhbm_helper::BuildMemberDataset(
            sampling_entries,
            1.0,
            3.0)
    };

    Eigen::MatrixXd expected_X(2, 2);
    expected_X << 1.0, -0.5,
                  1.0, -4.5;
    EXPECT_TRUE(dataset.X.isApprox(expected_X, 1e-12));
    EXPECT_TRUE(dataset.y.isApprox(MakeVector({ std::log(3.0), std::log(5.0) }), 1e-12));
}

TEST(RHBMHelperTest, BuildMemberDatasetReturnsZeroFallbackWhenNoSampleIsValid)
{
    const LocalPotentialSampleList sampling_entries{
        LocalPotentialSample{ 2.0, SamplingPoint{ 0.5 } },
        LocalPotentialSample{ 0.0, SamplingPoint{ 1.5 } }
    };

    const auto dataset{
        rhbm_gem::rhbm_helper::BuildMemberDataset(
            sampling_entries,
            1.0,
            2.0)
    };

    Eigen::MatrixXd expected_X{ Eigen::MatrixXd::Zero(1, 2) };
    EXPECT_TRUE(dataset.X.isApprox(expected_X, 1e-12));
    EXPECT_TRUE(dataset.y.isApprox(MakeVector({ 0.0 }), 1e-12));
}

TEST(RHBMHelperTest, BuildMemberDatasetRejectsInvalidRange)
{
    const LocalPotentialSampleList sampling_entries{
        LocalPotentialSample{ 2.0, SamplingPoint{ 1.0 } }
    };

    EXPECT_THROW(
        rhbm_gem::rhbm_helper::BuildMemberDataset(
            sampling_entries,
            2.0,
            1.0),
        std::invalid_argument);
}

TEST(RHBMHelperTest, BuildMemberDatasetRejectsNonFiniteValues)
{
    const LocalPotentialSampleList distance_nan{
        LocalPotentialSample{ 2.0, SamplingPoint{ std::numeric_limits<double>::quiet_NaN() } }
    };
    const LocalPotentialSampleList response_nan{
        LocalPotentialSample{ std::numeric_limits<double>::quiet_NaN(), SamplingPoint{ 1.0 } }
    };

    EXPECT_THROW(
        rhbm_gem::rhbm_helper::BuildMemberDataset(
            distance_nan,
            0.0,
            2.0),
        std::invalid_argument);
    EXPECT_THROW(
        rhbm_gem::rhbm_helper::BuildMemberDataset(
            response_nan,
            0.0,
            2.0),
        std::invalid_argument);
}

TEST(RHBMHelperTest, BuildBetaMatrixMapsVectorsToColumns)
{
    const std::vector<Eigen::VectorXd> beta_list{
        MakeVector({ 1.0, 2.0 }),
        MakeVector({ 3.0, 4.0 }),
        MakeVector({ 5.0, 6.0 })
    };

    const auto beta_matrix{ rhbm_gem::rhbm_helper::BuildBetaMatrix(beta_list) };

    Eigen::MatrixXd expected(2, 3);
    expected << 1.0, 3.0, 5.0,
                2.0, 4.0, 6.0;
    EXPECT_TRUE(beta_matrix.isApprox(expected, 1e-12));
}

TEST(RHBMHelperTest, BuildBetaMatrixRejectsEmptyInput)
{
    const std::vector<Eigen::VectorXd> beta_list;
    EXPECT_THROW(rhbm_gem::rhbm_helper::BuildBetaMatrix(beta_list), std::invalid_argument);
}

TEST(RHBMHelperTest, BuildBetaMatrixRejectsEmptyBasis)
{
    const std::vector<Eigen::VectorXd> beta_list{
        Eigen::VectorXd{}
    };
    EXPECT_THROW(rhbm_gem::rhbm_helper::BuildBetaMatrix(beta_list), std::invalid_argument);
}

TEST(RHBMHelperTest, BuildBetaMatrixRejectsNonFiniteValue)
{
    const std::vector<Eigen::VectorXd> beta_list{
        MakeVector({ 1.0, std::numeric_limits<double>::quiet_NaN() })
    };

    EXPECT_THROW(rhbm_gem::rhbm_helper::BuildBetaMatrix(beta_list), std::invalid_argument);
}

TEST(RHBMHelperTest, BuildBetaMatrixRejectsInconsistentBasisSize)
{
    const std::vector<Eigen::VectorXd> beta_list{
        MakeVector({ 1.0, 2.0 }),
        MakeVector({ 3.0, 4.0, 5.0 })
    };

    EXPECT_THROW(rhbm_gem::rhbm_helper::BuildBetaMatrix(beta_list), std::invalid_argument);
}

TEST(RHBMHelperTest, EstimateBetaMDPDEAlphaZeroMatchesOLS)
{
    Eigen::MatrixXd X(4, 2);
    X << 1.0, 0.0,
         1.0, 1.0,
         1.0, 2.0,
         1.0, 3.0;
    const Eigen::VectorXd y{ MakeVector({ 1.0, 2.1, 2.9, 4.2 }) };

    const Eigen::VectorXd expected_beta{
        (X.transpose() * X).inverse() * X.transpose() * y
    };

    const auto result{ rhbm_gem::rhbm_helper::EstimateBetaMDPDE(0.0, MakeDataset(X, y)) };

    EXPECT_EQ(rg::RHBMEstimationStatus::SUCCESS, result.status);
    EXPECT_TRUE(result.beta_ols.isApprox(expected_beta, 1e-12));
    EXPECT_TRUE(result.beta_mdpde.isApprox(expected_beta, 1e-12));
}

TEST(RHBMHelperTest, EstimateBetaMDPDESingleDatumReturnsInsufficientData)
{
    const Eigen::MatrixXd X{ MakeVector({ 1.0, 2.0 }).transpose() };
    const Eigen::VectorXd y{ MakeVector({ 3.0 }) };

    const auto result{ rhbm_gem::rhbm_helper::EstimateBetaMDPDE(0.2, MakeDataset(X, y)) };

    EXPECT_EQ(rg::RHBMEstimationStatus::INSUFFICIENT_DATA, result.status);
    EXPECT_TRUE(result.beta_mdpde.isApprox(Eigen::VectorXd::Zero(2), 1e-12));
    EXPECT_DOUBLE_EQ(std::numeric_limits<double>::max(), result.sigma_square);
}

TEST(RHBMHelperTest, EstimateBetaMDPDERestoresEigenThreadCountAfterEarlyReturn)
{
    const int original_thread_count{ Eigen::nbThreads() };
    const int requested_thread_count{ AlternateThreadCount(original_thread_count) };
    const Eigen::MatrixXd X{ MakeVector({ 1.0, 2.0 }).transpose() };
    const Eigen::VectorXd y{ MakeVector({ 3.0 }) };
    rg::RHBMExecutionOptions options;
    options.thread_size = requested_thread_count;

    const auto result{ rhbm_gem::rhbm_helper::EstimateBetaMDPDE(0.2, MakeDataset(X, y), options) };

    EXPECT_EQ(rg::RHBMEstimationStatus::INSUFFICIENT_DATA, result.status);
    EXPECT_EQ(original_thread_count, Eigen::nbThreads());
    Eigen::setNbThreads(original_thread_count);
}

TEST(RHBMHelperTest, EstimateBetaMDPDERestoresEigenThreadCountAfterNonPositiveRequest)
{
    const int original_thread_count{ Eigen::nbThreads() };
    constexpr int test_thread_count{ 2 };
    Eigen::setNbThreads(test_thread_count);
    const int active_thread_count{ Eigen::nbThreads() };
    const Eigen::MatrixXd X{ MakeVector({ 1.0, 2.0 }).transpose() };
    const Eigen::VectorXd y{ MakeVector({ 3.0 }) };
    rg::RHBMExecutionOptions options;
    options.thread_size = 0;

    const auto result{ rhbm_gem::rhbm_helper::EstimateBetaMDPDE(0.2, MakeDataset(X, y), options) };

    EXPECT_EQ(rg::RHBMEstimationStatus::INSUFFICIENT_DATA, result.status);
    EXPECT_EQ(active_thread_count, Eigen::nbThreads());
    Eigen::setNbThreads(original_thread_count);
}

TEST(RHBMHelperTest, EstimateBetaMDPDERejectsInvalidParameters)
{
    const Eigen::MatrixXd X{ Eigen::MatrixXd::Identity(2, 2) };
    const Eigen::VectorXd y{ MakeVector({ 1.0, 2.0 }) };
    rg::RHBMExecutionOptions options;

    EXPECT_THROW(
        rhbm_gem::rhbm_helper::EstimateBetaMDPDE(-0.1, MakeDataset(X, y), options),
        std::invalid_argument
    );

    options.max_iterations = 0;
    EXPECT_THROW(
        rhbm_gem::rhbm_helper::EstimateBetaMDPDE(0.0, MakeDataset(X, y), options),
        std::invalid_argument
    );

    options = rg::RHBMExecutionOptions{};
    options.tolerance = -1.0;
    EXPECT_THROW(
        rhbm_gem::rhbm_helper::EstimateBetaMDPDE(0.0, MakeDataset(X, y), options),
        std::invalid_argument
    );

    options = rg::RHBMExecutionOptions{};
    options.data_weight_min = 0.0;
    EXPECT_THROW(
        rhbm_gem::rhbm_helper::EstimateBetaMDPDE(0.0, MakeDataset(X, y), options),
        std::invalid_argument
    );
}

TEST(RHBMHelperTest, EstimateBetaMDPDERejectsInvalidDatasetShapeAndValues)
{
    Eigen::MatrixXd X(2, 2);
    X << 1.0, 0.0,
         1.0, 1.0;

    EXPECT_THROW(
        rhbm_gem::rhbm_helper::EstimateBetaMDPDE(0.0, MakeDataset(X, MakeVector({ 1.0 }))),
        std::invalid_argument
    );

    Eigen::MatrixXd X_with_nan{ X };
    X_with_nan(0, 0) = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(
        rhbm_gem::rhbm_helper::EstimateBetaMDPDE(0.0, MakeDataset(X_with_nan, MakeVector({ 1.0, 2.0 }))),
        std::invalid_argument
    );
}

TEST(RHBMHelperTest, EstimateBetaMDPDEDatasetMessageUsesHelperContext)
{
    Eigen::MatrixXd X(2, 2);
    X << 1.0, 0.0,
         1.0, 1.0;

    ExpectInvalidArgumentMessage(
        [&]()
        {
            rhbm_gem::rhbm_helper::EstimateBetaMDPDE(
                0.0,
                MakeDataset(X, MakeVector({ 1.0 })));
        },
        "EstimateBetaMDPDE dataset is invalid. Details: X must have 1 rows."
    );
}

TEST(RHBMHelperTest, EstimateMuMDPDESingleMemberReturnsSingleMember)
{
    Eigen::MatrixXd beta_array(2, 1);
    beta_array << 1.0,
                  2.0;

    const auto result{ rhbm_gem::rhbm_helper::EstimateMuMDPDE(0.2, beta_array) };

    EXPECT_EQ(rg::RHBMEstimationStatus::SINGLE_MEMBER, result.status);
    EXPECT_TRUE(result.mu_mean.isApprox(MakeVector({ 1.0, 2.0 }), 1e-12));
    EXPECT_TRUE(result.mu_mdpde.isApprox(MakeVector({ 1.0, 2.0 }), 1e-12));
}

TEST(RHBMHelperTest, EstimateMuMDPDERejectsInvalidParameters)
{
    Eigen::MatrixXd beta_array(2, 2);
    beta_array << 1.0, 2.0,
                  3.0, 4.0;
    rg::RHBMExecutionOptions options;

    EXPECT_THROW(
        rhbm_gem::rhbm_helper::EstimateMuMDPDE(std::numeric_limits<double>::quiet_NaN(), beta_array, options),
        std::invalid_argument
    );

    options.max_iterations = 0;
    EXPECT_THROW(rhbm_gem::rhbm_helper::EstimateMuMDPDE(0.0, beta_array, options), std::invalid_argument);

    options = rg::RHBMExecutionOptions{};
    options.member_weight_min = 0.0;
    EXPECT_THROW(rhbm_gem::rhbm_helper::EstimateMuMDPDE(0.0, beta_array, options), std::invalid_argument);
}

TEST(RHBMHelperTest, SingularAndUnavailableGroupCovariancesRemainDistinct)
{
    const auto singular = rg::rhbm_helper::EstimateMuMDPDE(0.0, Eigen::MatrixXd::Ones(2, 3));
    ASSERT_EQ(singular.status, rg::RHBMEstimationStatus::SUCCESS);
    EXPECT_TRUE(singular.covariance_available);
    EXPECT_TRUE(singular.capital_lambda.isZero());

    Eigen::MatrixXd separated(2, 4);
    separated << -1000, -1000, 1000, 1000,
                     0,     0,    0,    0;
    const auto fallback = rg::rhbm_helper::EstimateMuMDPDE(0.2, separated);
    ASSERT_EQ(fallback.status, rg::RHBMEstimationStatus::SUCCESS);
    EXPECT_FALSE(fallback.covariance_available);
    EXPECT_TRUE(fallback.capital_lambda.isIdentity());
}

TEST(RHBMHelperTest, EstimateWEBFromInformationRejectsInvalidMemberCovarianceShapeWithHelperMessage)
{
    const std::vector<rg::RHBMInformation> information{
        { Eigen::MatrixXd::Identity(2, 2), MakeVector({ 1.0, 2.0 }) },
        { Eigen::MatrixXd::Identity(2, 2), MakeVector({ 3.0, 4.0 }) }
    };

    ExpectInvalidArgumentMessage(
        [&]()
        {
            rhbm_gem::rhbm_helper::EstimateWEBFromInformation(
                information,
                MakeVector({ 1.0, 2.0 }),
                { Eigen::MatrixXd::Identity(1, 1), Eigen::MatrixXd::Identity(2, 2) }
            );
        },
        "EstimateWEBFromInformation member covariance input is invalid. Details: member_capital_lambda must have shape 2x2."
    );
}

TEST(RHBMHelperTest, EstimateWEBFromInformationReturnsSingleMemberStatus)
{
    const std::vector<rg::RHBMInformation> information{
        { Eigen::MatrixXd::Identity(2, 2), MakeVector({ 1.0, 2.0 }) }
    };

    const auto result{
        rhbm_gem::rhbm_helper::EstimateWEBFromInformation(
            information,
            MakeVector({ 3.0, 4.0 }),
            { Eigen::MatrixXd::Identity(2, 2) }
        )
    };

    EXPECT_EQ(rg::RHBMEstimationStatus::SINGLE_MEMBER, result.status);
}

TEST(RHBMHelperTest, EstimateWEBFromInformationRestoresEigenThreadCountAfterValidationException)
{
    const int original_thread_count{ Eigen::nbThreads() };
    const int requested_thread_count{ AlternateThreadCount(original_thread_count) };
    const std::vector<rg::RHBMInformation> information{
        { Eigen::MatrixXd::Identity(2, 2), MakeVector({ 1.0, 2.0 }) },
        { Eigen::MatrixXd::Identity(2, 2), MakeVector({ 3.0, 4.0 }) }
    };
    rg::RHBMExecutionOptions options;
    options.thread_size = requested_thread_count;

    EXPECT_THROW(
        rhbm_gem::rhbm_helper::EstimateWEBFromInformation(
            information,
            MakeVector({ 1.0, 2.0 }),
            { Eigen::MatrixXd::Identity(1, 1), Eigen::MatrixXd::Identity(2, 2) },
            options
        ),
        std::invalid_argument
    );
    EXPECT_EQ(original_thread_count, Eigen::nbThreads());
    Eigen::setNbThreads(original_thread_count);
}

TEST(RHBMHelperTest, EstimateWEBFromInformationForTwoMembersPinsMuPriorToMuMDPDE)
{
    const std::vector<rg::RHBMInformation> information{
        { Eigen::MatrixXd::Identity(2, 2), MakeVector({ 1.0, 3.0 }) },
        { Eigen::MatrixXd::Identity(2, 2), MakeVector({ 5.0, 7.0 }) }
    };
    const Eigen::VectorXd mu_mdpde{ MakeVector({ 10.0, 20.0 }) };

    const auto result{
        rhbm_gem::rhbm_helper::EstimateWEBFromInformation(
            information,
            mu_mdpde,
            { Eigen::MatrixXd::Identity(2, 2), Eigen::MatrixXd::Identity(2, 2) }
        )
    };

    EXPECT_EQ(rg::RHBMEstimationStatus::SUCCESS, result.status);
    EXPECT_TRUE(result.mu_prior.isApprox(mu_mdpde, 1e-12));
    ASSERT_EQ(result.capital_sigma_posterior_list.size(), 2u);
    ASSERT_EQ(result.beta_posterior_matrix.cols(), 2);
    for (std::size_t i = 0; i < information.size(); ++i)
    {
        EXPECT_TRUE(result.capital_sigma_posterior_list[i].isApprox(0.5 * Eigen::Matrix2d::Identity()));
        EXPECT_TRUE(result.beta_posterior_matrix.col(static_cast<Eigen::Index>(i)).isApprox(
            0.5 * (information[i].moment + mu_mdpde)));
    }
}

TEST(RHBMHelperTest, EstimateWEBFromInformationRejectsMismatchedMemberCounts)
{
    const std::vector<rg::RHBMInformation> information{
        { Eigen::MatrixXd::Identity(2, 2), MakeVector({ 1.0, 2.0 }) },
        { Eigen::MatrixXd::Identity(2, 2), MakeVector({ 3.0, 4.0 }) }
    };

    EXPECT_THROW(
        rhbm_gem::rhbm_helper::EstimateWEBFromInformation(
            information,
            MakeVector({ 1.0, 2.0 }),
            { Eigen::MatrixXd::Identity(2, 2) }
        ),
        std::invalid_argument
    );
}

TEST(RHBMHelperTest, CalculateMemberStatisticalDistanceRejectsInvalidCovarianceShapeWithHelperMessage)
{
    ExpectInvalidArgumentMessage(
        [&]()
        {
            rhbm_gem::rhbm_helper::CalculateMemberStatisticalDistance(
                MakeVector({ 1.0, 2.0 }),
                Eigen::MatrixXd::Identity(1, 1),
                Eigen::MatrixXd::Identity(2, 2)
            );
        },
        "Statistical distance input is invalid. Details: capital_lambda must have shape 2x2."
    );
}

TEST(RHBMHelperTest, CalculateOutlierMemberFlagMatchesThresholdRule)
{
    Eigen::ArrayXd distances(3);
    distances << 1.0, 12.0, 100.0;

    const auto flags{ rhbm_gem::rhbm_helper::CalculateOutlierMemberFlag(3, distances) };

    EXPECT_FALSE(flags(0));
    EXPECT_TRUE(flags(1));
    EXPECT_TRUE(flags(2));
}

TEST(RHBMHelperTest, InformationFormMatchesSampleDomainBaseline)
{
    std::vector<rg::RHBMInformation> information;
    std::vector<rg::RHBMMemberCovarianceMatrix> priors;
    for (int i = 0; i < 4; ++i)
    {
        Eigen::MatrixXd x(3, 2); x << 1, i + 1, 1, 2, 1, -1;
        const auto y = MakeVector({1.0 + i, 3.0, 2.0 - i});
        const auto variance = MakeDiagonal({0.5, 2.0, 1.0});
        information.push_back({x.transpose() * variance.inverse() * x, x.transpose() * variance.inverse() * y});
        priors.push_back(Eigen::Matrix2d::Identity() * (i + 1));
    }
    const auto center = MakeVector({2.0, 1.0});
    const auto web = rg::rhbm_helper::EstimateWEBFromInformation(information, center, priors);
    ASSERT_EQ(web.status, rg::RHBMEstimationStatus::SUCCESS);
    // Reference output of the sample-domain solver before its removal.
    EXPECT_TRUE(web.mu_prior.isApprox(MakeVector({1.2122997780980032, 0.36587549433938121}), 1e-12));
    Eigen::Matrix<double, 2, 4> posterior;
    posterior << 1.6086956521739131, 1.475, 1.009708737864077, 0.39963336388634307,
                 0.13043478260869557, 0.4, 0.71601941747572828, 0.93767186067827668;
    EXPECT_TRUE(web.beta_posterior_matrix.isApprox(posterior, 1e-12));
    ASSERT_EQ(web.capital_sigma_posterior_list.size(), priors.size());
    for (std::size_t i = 0; i < priors.size(); ++i)
    {
        const Eigen::Matrix2d precision = information[i].precision + priors[i].inverse();
        EXPECT_TRUE((precision * web.capital_sigma_posterior_list[i]).isIdentity(1e-12));
    }
}

TEST(RHBMHelperTest, PrecomputedInformationMatchesDatasetGroupBaseline)
{
    const std::vector<rg::RHBMParameterVector> beta_values{
        Eigen::Vector2d(-2.00, 2.00), Eigen::Vector2d(-2.05, 1.92),
        Eigen::Vector2d(-1.95, 2.10), Eigen::Vector2d(-2.10, 1.97)};
    std::vector<rg::RHBMInformation> information;
    for (std::size_t member = 0; member < beta_values.size(); ++member)
    {
        Eigen::MatrixXd x(5, 2);
        const double distances[]{0.1, 0.4, 0.8, 1.3, 1.9};
        Eigen::VectorXd y(5), variance(5);
        for (Eigen::Index row = 0; row < 5; ++row)
        {
            x(row, 0) = 1.0;
            x(row, 1) = -0.5 * distances[row] * distances[row];
            y(row) = x.row(row).dot(beta_values[member]) +
                0.015 * std::sin(static_cast<double>((member + 1) * (row + 2)));
            variance(row) = 0.25 + 0.08 * static_cast<double>(row + member);
        }
        const Eigen::VectorXd inverse = variance.cwiseInverse();
        information.push_back({x.transpose() * inverse.asDiagonal() * x,
            x.transpose() * (inverse.array() * y.array()).matrix()});
    }
    const rg::RHBMExecutionOptions options{};
    const double alpha_g = 0.2;
    const auto mu = rg::rhbm_helper::EstimateMuMDPDE(alpha_g,
        rg::rhbm_helper::BuildBetaMatrix(beta_values), options);
    ASSERT_EQ(mu.status, rg::RHBMEstimationStatus::SUCCESS);
    const auto web = rg::rhbm_helper::EstimateWEBFromInformation(
        information, mu.mu_mdpde, mu.member_capital_lambda_list, options);
    ASSERT_EQ(web.status, rg::RHBMEstimationStatus::SUCCESS);

    // Fixed reference from the original dataset-based group fit.
    EXPECT_TRUE(mu.mu_mean.isApprox(MakeVector({-2.025, 1.9975}), 1e-12));
    EXPECT_TRUE(mu.mu_mdpde.isApprox(MakeVector({-2.0232974586822317, 1.9972701356957052}), 1e-12));
    EXPECT_TRUE(web.mu_prior.isApprox(MakeVector({-2.0192175146783895, 2.0026898341659729}), 1e-12));
    Eigen::Matrix2d covariance;
    covariance << 0.003547421752238168, 0.003364483459882108,
                  0.003364483459882108, 0.005000926698104351;
    EXPECT_TRUE(mu.capital_lambda.isApprox(covariance, 1e-12));
    Eigen::Matrix<double, 2, 4> posterior;
    posterior << -2.022628326370208, -2.024181132265282, -2.021643219003443, -2.024475344463586,
                  1.997791259499283,  1.995825590478615,  1.999354916073995,  1.996515821871608;
    EXPECT_TRUE(web.beta_posterior_matrix.isApprox(posterior, 1e-12));
    ASSERT_EQ(web.capital_sigma_posterior_list.size(), beta_values.size());
    for (std::size_t i = 0; i < beta_values.size(); ++i)
    {
        const Eigen::Matrix2d precision = information[i].precision + mu.member_capital_lambda_list[i].inverse();
        EXPECT_TRUE((precision * web.capital_sigma_posterior_list[i]).isIdentity(1e-12));
    }
    const auto distances = rg::rhbm_helper::CalculateMemberStatisticalDistance(
        web.mu_prior, mu.capital_lambda, web.beta_posterior_matrix);
    EXPECT_TRUE(distances.matrix().isApprox(MakeVector({
        0.004808651822299065, 0.009514822482501831, 0.002249741620376733, 0.008571805464604478}), 1e-12));
    EXPECT_FALSE(rg::rhbm_helper::CalculateOutlierMemberFlag(2, distances).any());
}

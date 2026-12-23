#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <string_view>
#include <vector>

#include "command/detail/CommandCatalog.hpp"
#include "command/detail/CommandEnumCatalog.hpp"
#include <rhbm_gem/core/CommandSystem.hpp>

using namespace rhbm_gem;
using namespace rhbm_gem::core;

namespace {

template <typename EnumType>
std::map<std::string, EnumType> BuildCliMapFromTraits()
{
    std::map<std::string, EnumType> option_map;
    for (const auto & option : command_internal::CommandEnumTraits<EnumType>::kOptions)
    {
        for (const auto alias : option.cli_aliases)
        {
            option_map.emplace(std::string(alias), option.value);
        }
    }
    return option_map;
}

template <typename EnumType>
std::set<int> BuildCliValueSetFromTraits()
{
    std::set<int> values;
    for (const auto & option : command_internal::CommandEnumTraits<EnumType>::kOptions)
    {
        for (const auto alias : option.cli_aliases)
        {
            static_cast<void>(alias);
            values.insert(static_cast<int>(option.value));
        }
    }
    return values;
}

template <typename EnumType>
std::set<int> BuildBindingValueSetFromTraits()
{
    std::set<int> values;
    for (const auto & option : command_internal::CommandEnumTraits<EnumType>::kOptions)
    {
        values.insert(static_cast<int>(option.value));
    }
    return values;
}

template <typename EnumType>
struct EnumMappingExpectation
{
    std::string_view token;
    EnumType value;
};

template <typename EnumType>
struct EnumMappingTraits;

template <>
struct EnumMappingTraits<PainterType>
{
    static constexpr std::string_view kFirstBindingToken{ "GAUS" };
    static constexpr std::array<EnumMappingExpectation<PainterType>, 5> kExpectations{{
        { "gaus", PainterType::GAUS },
        { "0", PainterType::GAUS },
        { "atom", PainterType::ATOM },
        { "collective", PainterType::COLLECTIVE },
        { "6", PainterType::COLLECTIVE },
    }};
};

template <>
struct EnumMappingTraits<PrinterType>
{
    static constexpr std::string_view kFirstBindingToken{ "ATOM_POSITION" };
    static constexpr std::array<EnumMappingExpectation<PrinterType>, 2> kExpectations{{
        { "atom_out", PrinterType::ATOM_OUTLIER },
        { "3", PrinterType::ATOM_OUTLIER },
    }};
};

template <>
struct EnumMappingTraits<PotentialModel>
{
    static constexpr std::string_view kFirstBindingToken{ "SINGLE_GAUS" };
    static constexpr std::array<EnumMappingExpectation<PotentialModel>, 2> kExpectations{{
        { "five", PotentialModel::FIVE_GAUS_CHARGE },
        { "1", PotentialModel::FIVE_GAUS_CHARGE },
    }};
};

template <>
struct EnumMappingTraits<PartialCharge>
{
    static constexpr std::string_view kFirstBindingToken{ "NEUTRAL" };
    static constexpr std::array<EnumMappingExpectation<PartialCharge>, 2> kExpectations{{
        { "amber", PartialCharge::AMBER },
        { "2", PartialCharge::AMBER },
    }};
};

template <>
struct EnumMappingTraits<TesterType>
{
    static constexpr std::string_view kFirstBindingToken{ "BENCHMARK" };
    static constexpr std::array<EnumMappingExpectation<TesterType>, 2> kExpectations{{
        { "benchmark", TesterType::BENCHMARK },
        { "0", TesterType::BENCHMARK },
    }};
};

template <>
struct EnumMappingTraits<SphereSamplingMethod>
{
    static constexpr std::string_view kFirstBindingToken{ "FIBONACCI_DETERMINISTIC" };
    static constexpr std::array<EnumMappingExpectation<SphereSamplingMethod>, 4> kExpectations{{
        { "fibonacci", SphereSamplingMethod::FibonacciDeterministic },
        { "2", SphereSamplingMethod::FibonacciDeterministic },
        { "spiral", SphereSamplingMethod::SpiralDeterministic },
        { "3", SphereSamplingMethod::SpiralDeterministic },
    }};
};

template <typename EnumType>
void AssertEnumMappingsStayInSync()
{
    const auto cli_map{ BuildCliMapFromTraits<EnumType>() };
    for (const auto & expectation : EnumMappingTraits<EnumType>::kExpectations)
    {
        EXPECT_EQ(cli_map.at(std::string(expectation.token)), expectation.value);
    }

    const auto & enum_options{ command_internal::CommandEnumTraits<EnumType>::kOptions };
    ASSERT_FALSE(enum_options.empty());
    EXPECT_EQ(enum_options.front().binding_token, EnumMappingTraits<EnumType>::kFirstBindingToken);
    EXPECT_EQ(BuildCliValueSetFromTraits<EnumType>(), BuildBindingValueSetFromTraits<EnumType>());
}

template <typename EnumType>
class CommandEnumMappingTest : public testing::Test {};

using CommandEnumTypes = testing::Types<
    PainterType,
    PrinterType,
    PotentialModel,
    PartialCharge,
    TesterType,
    SphereSamplingMethod>;

TYPED_TEST_SUITE(CommandEnumMappingTest, CommandEnumTypes, );

std::vector<std::string> BuildExpectedCommandNames()
{
    std::vector<std::string> expected{
        "potential_joint",
        "potential_rhbm",
        "qscore",
        "potential_display",
        "result_dump",
        "map_simulation",
        "rhbm_test",
        "element_prediction",
        "element_model_training",
    };
#ifdef RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE
    expected.emplace_back("map_visualization");
    expected.emplace_back("position_estimation");
#endif
    return expected;
}

std::vector<std::string> BuildCommandNames()
{
    std::vector<std::string> names;
    command_internal::VisitCommandCatalog([&](const auto & entry)
    {
        names.emplace_back(entry.cli_name);
    });
    return names;
}

} // namespace

TEST(CommandCatalogTest, CommandCatalogKeepsExpectedOrder)
{
    EXPECT_EQ(BuildExpectedCommandNames(), BuildCommandNames());
}

TEST(CommandCatalogTest, PainterTypeDoesNotExposeRemovedModelAliases)
{
    const auto cli_map{ BuildCliMapFromTraits<PainterType>() };

    EXPECT_EQ(cli_map.find("model"), cli_map.end());
    EXPECT_EQ(cli_map.find("qscore"), cli_map.end());
    EXPECT_EQ(cli_map.find("1"), cli_map.end());
}

TEST(CommandCatalogTest, PotentialJointCatalogExposesOnlyCurrentSelectionAndPolicies)
{
    std::set<std::string> analysis_options;
    command_internal::RequestFieldCatalog<PotentialJointRequest>::Visit(
        [&](const auto & field) { analysis_options.insert(field.cli_flags); });
    for (const auto * removed_option : {
        "--estimator", "--map-normalization", "--exclude-hydrogen", "--only-backbone", "--asymmetry",
        "--sampling-method", "--second-stage-failed-only-refinement" })
    {
        EXPECT_EQ(analysis_options.count(removed_option), 0u) << removed_option;
    }
    EXPECT_EQ(analysis_options.count("--select-chain"), 1u);

    std::set<std::string> rhbm_options;
    command_internal::RequestFieldCatalog<PotentialRhbmRequest>::Visit(
        [&](const auto & field) { rhbm_options.insert(field.cli_flags); });
    EXPECT_EQ(rhbm_options, (std::set<std::string>{
        "-d,--database", "-k,--model-key", "--output-database", "-a,--model" }));

    std::set<std::string> score_options;
    command_internal::RequestFieldCatalog<QScoreRequest>::Visit(
        [&](const auto & field) { score_options.insert(field.cli_flags); });
    EXPECT_EQ(score_options, (std::set<std::string>{
        "-d,--database", "-k,--model-key", "--output-database", "-m,--map" }));

    std::set<std::string> simulation_options;
    command_internal::RequestFieldCatalog<MapSimulationRequest>::Visit(
        [&](const auto & field) { simulation_options.insert(field.cli_flags); });
    EXPECT_EQ(simulation_options.count("--exclude-hydrogen"), 1u);
    EXPECT_EQ(simulation_options.count("--only-backbone"), 1u);
}

TEST(CommandCatalogTest, RhbmConsumersExposeJointDatabaseOptions)
{
    const auto check = [](auto request, bool multiple_keys)
    {
        std::map<std::string, std::string> fields;
        command_internal::RequestFieldCatalog<decltype(request)>::Visit(
            [&](const auto & field) { fields.emplace(field.field_name, field.cli_flags); });
        EXPECT_EQ(fields.at("joint_database"), "--joint-database");
        EXPECT_EQ(fields.contains("joint_databases"), multiple_keys);
        if (multiple_keys) EXPECT_EQ(fields.at("joint_databases"), "--joint-database-for");
    };
    check(PotentialDisplayRequest{}, true);
    check(ResultDumpRequest{}, true);
    check(ElementPredictionRequest{}, false);
}

TYPED_TEST(CommandEnumMappingTest, CliAndBindingMappingsStayInSync)
{
    AssertEnumMappingsStayInSync<TypeParam>();
}

TEST(CommandCatalogTest, ExperimentalCommandVisibilityFollowsFeatureGuard)
{
    const std::vector<std::string> expected_experimental_names{
        "map_visualization",
        "position_estimation",
    };
    const auto command_names{ BuildCommandNames() };

#ifdef RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE
    ASSERT_GE(command_names.size(), expected_experimental_names.size());
    const std::vector<std::string> trailing_names{
        command_names.end() - static_cast<std::ptrdiff_t>(expected_experimental_names.size()),
        command_names.end()
    };
    EXPECT_EQ(trailing_names, expected_experimental_names);
#else
    for (const auto & experimental_name : expected_experimental_names)
    {
        EXPECT_EQ(
            std::find(command_names.begin(), command_names.end(), experimental_name),
            command_names.end());
    }
#endif
}

TEST(CommandCatalogTest, RenamedCommandsAppearUnderTheirCurrentCliNames)
{
    char program[]{ "RHBM-GEM" };
    char help_flag[]{ "--help" };
    char * help_argv[]{ program, help_flag };
    testing::internal::CaptureStdout();
    const auto status = RunCommandCLI(2, help_argv);
    const auto help = testing::internal::GetCapturedStdout();
    EXPECT_EQ(status, 0);
    EXPECT_NE(help.find("element_prediction"), std::string::npos);
    for (std::string name : { "atom_classification", "umap_embedding", "atom_feature_embedding" })
    {
        EXPECT_EQ(help.find(name), std::string::npos);
        char * removed_argv[]{ program, name.data() };
        EXPECT_NE(RunCommandCLI(2, removed_argv), 0);
    }
}

TEST(CommandCatalogTest, RunCommandCLIReturnsSuccessForHelpRequest)
{
    char program[]{ "RHBM-GEM" };
    char help_flag[]{ "--help" };
    char * argv[]{ program, help_flag };
    const int argc{ static_cast<int>(std::size(argv)) };

    EXPECT_EQ(RunCommandCLI(argc, argv), 0);
    for (const auto & name : { "potential_joint", "potential_rhbm", "qscore", "rhbm_test" })
    {
        std::string command_name{ name };
        char * command_argv[]{ program, command_name.data(), help_flag };
        testing::internal::CaptureStdout();
        EXPECT_EQ(RunCommandCLI(3, command_argv), 0);
        const auto help{ testing::internal::GetCapturedStdout() };
        EXPECT_EQ(help.find("--fit-min"), std::string::npos);
        EXPECT_EQ(help.find("--fit-max"), std::string::npos);
        for (const auto & option : { "--fit-min", "--fit-max" })
        {
            std::string removed_option{ option };
            char value[]{ "1.0" };
            char * removed_argv[]{ program, command_name.data(), removed_option.data(), value };
            EXPECT_NE(RunCommandCLI(4, removed_argv), 0);
        }
    }
}

TEST(CommandCatalogTest, RunCommandCLIReturnsFailureForMissingCommandInput)
{
    char program[]{ "RHBM-GEM" };
    char command[]{ "map_simulation" };
    char * argv[]{ program, command };
    const int argc{ static_cast<int>(std::size(argv)) };

    EXPECT_NE(RunCommandCLI(argc, argv), 0);
}

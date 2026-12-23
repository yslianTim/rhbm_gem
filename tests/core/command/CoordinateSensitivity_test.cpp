#include "core/command/detail/ClassificationOutput.hpp"
#include "core/command/detail/SensitivityStatistics.hpp"
#include "data/io/file/PdbFormat.hpp"
#include "support/CommandTestHelpers.hpp"
#include "utils/domain/FileFingerprint.hpp"

#include <boost/json.hpp>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>

namespace rhbm_gem::core::command_internal {
namespace {

namespace fs = std::filesystem;
using namespace classifier;

TEST(CoordinateSensitivity, PairedScheduleKeepsFailedRunsAndMissingDenominatorsDistinct)
{
    const auto evaluate = [](int correct) {
        std::vector<ClassificationOutcome> outcomes;
        for (int i = 0; i < 20; ++i)
            outcomes.push_back(i < correct ? ClassificationOutcome{Element::CARBON, 0, PredictionStatus::Predicted, 0}
                : ClassificationOutcome{Element::CARBON, {}, PredictionStatus::Unavailable});
        outcomes.push_back({Element::UNK, {}, PredictionStatus::Unavailable});
        return EvaluateClassification(outcomes);
    };
    SensitivityRun baseline;
    baseline.evaluation.all = evaluate(19);
    StratifiedClassificationEvaluation failed;
    failed.all = evaluate(0);
    std::ostringstream runs, summary;
    int calls{};
    const auto refit = [&](int seed, int step) {
        EXPECT_EQ(seed, 188 + calls / 10);
        EXPECT_EQ(step, 1 + calls % 10);
        ++calls;
        SensitivityRun run;
        if (step == 1 && seed == 192) run.exit_code = 3;
        if (step == 2 && seed != 188) run.exit_code = 2;
        if (step == 3) run.exit_code = 3;
        run.legacy_donor_unavailable = step == 4;
        run.evaluation.all = evaluate(step == 4 ? 20 : 18);
        return run;
    };
    EXPECT_THROW(EvaluateSensitivitySchedule(runs, summary, {}, failed, refit), std::invalid_argument);
    EXPECT_EQ(calls, 0);
    const auto result = EvaluateSensitivitySchedule(runs, summary, baseline, failed, refit);
    EXPECT_EQ(calls, 50);
    EXPECT_EQ(std::ranges::count(runs.str(), '\n'), 52);
    EXPECT_EQ(std::ranges::count(summary.str(), '\n'), 67);
    EXPECT_TRUE(result.at("R").as_object().at("conditional").is_null());
    EXPECT_NEAR(result.at("R").as_object().at("end_to_end").as_double(),
        .95 * .05 + (.72 + .18 + 0. + 1. + 5 * .9) * .1 + .9 * .05, 1e-14);
    const auto row = [&](double sigma, std::string_view prefix) {
        std::istringstream lines(summary.str());
        std::string line, cell;
        std::vector<std::string> cells;
        std::getline(lines, line);
        while (std::getline(lines, line))
            if (std::stod(line) == sigma && line.substr(line.find(',') + 1).starts_with(prefix))
            {
                std::istringstream fields(line);
                while (std::getline(fields, cell, ',')) cells.push_back(cell);
                break;
            }
        return cells;
    };
    const auto usable = row(.01, "conditional,All,5,4,4,");
    const auto all = row(.01, "end_to_end,All,5,4,4,");
    EXPECT_EQ(std::stod(usable.at(6)), .9);
    EXPECT_EQ(usable.at(8), "4");
    EXPECT_NEAR(std::stod(usable.at(15)), 5., 1e-12);
    EXPECT_NEAR(std::stod(all.at(6)), .72, 1e-12);
    EXPECT_NEAR(std::stod(all.at(7)), std::sqrt(.162), 1e-12);
    EXPECT_NEAR(std::stod(all.at(15)), 23., 1e-12);
    EXPECT_TRUE(all.at(12).empty());
    EXPECT_EQ(all.at(14), "0");
    EXPECT_TRUE(row(.02, "conditional,All,5,1,1,").at(7).empty());
    EXPECT_TRUE(row(.03, "conditional,All,5,0,0,").at(6).empty());
    const auto & availability = result.at("availability").as_array().at(4).as_object();
    EXPECT_EQ(availability.at("legacy_available").to_number<int>(), 0);
    EXPECT_EQ(availability.at("legacy_donor_unavailable").to_number<int>(), 5);
    EXPECT_EQ(availability.at("available").to_number<int>(), 5);
    EXPECT_EQ(std::stod(row(.04, "conditional,All,5,5,5,").at(6)), 1.);
}

TEST(CoordinateSensitivity, AppliesPdbDisplacementsBeforeImportWithoutRounding)
{
    std::istringstream pdb(
        "ATOM      2  CA  ALA A   2      17.443  20.335   1.213  1.00 10.00           C  \n"
        "HETATM    4  O   HOH B   9      14.000  10.000   1.213  1.00 10.00           O  \n"
        "END\n");
    std::istringstream vectors("0.024 0 0\n0 -0.037 0\n");
    testing::internal::CaptureStderr();
    const auto model = PdbFormat(&vectors, .01).ReadModel(pdb, "test.pdb");
    EXPECT_EQ(testing::internal::GetCapturedStderr().find("[Error]"), std::string::npos);
    EXPECT_DOUBLE_EQ(model->GetResolution(), -1.);
    ASSERT_NE(model->FindAtomPtr(2), nullptr);
    ASSERT_NE(model->FindAtomPtr(4), nullptr);
    EXPECT_DOUBLE_EQ(model->FindAtomPtr(2)->GetPosition()[0], 17.44324);
    EXPECT_DOUBLE_EQ(model->FindAtomPtr(4)->GetPosition()[1], 9.99963);
}

TEST(CoordinateSensitivity, RefusesAllInputAndOutputAliasesAndPreservesPendingDirectories)
{
    const command_test::ScopedTempDir dir("sensitivity_aliases");
    ElementPredictionRequest request;
    request.model_key_tag = "key";
    request.output_dir = dir.path();
    request.coordinate_sensitivity = true;
    const auto input = dir.path() / "original";
    std::ofstream(input) << "unchanged";
    const auto digest = FileSha256(input);
    const auto path = [&](std::string suffix) { return dir.path() / ("key_element_prediction" + suffix); };
    for (const auto suffix : {".csv", "_metadata.json", "_sensitivity_runs.csv", "_sensitivity_summary.csv",
        "_sensitivity.png", "_sensitivity_metadata.json"})
    {
        fs::create_hard_link(input, path(suffix));
        EXPECT_THROW(ClassificationPublication(request, {input}), std::runtime_error);
        EXPECT_EQ(FileSha256(path(suffix)), digest);
        fs::remove(path(suffix));
    }
#ifndef _WIN32
    for (const auto & target : {input, dir.path() / "missing"})
    {
        fs::create_symlink(target, path(".csv"));
        EXPECT_THROW(ClassificationPublication(request, {input}), std::runtime_error);
        fs::remove(path(".csv"));
    }
#endif
    std::ofstream(path(".csv")) << "existing";
    fs::create_hard_link(path(".csv"), path("_sensitivity.png"));
    EXPECT_THROW(ClassificationPublication(request, {input}), std::runtime_error);
    fs::remove(path("_sensitivity.png"));
    const auto pending = dir.path() / ".key_element_prediction.pending";
    fs::create_directory(pending);
    std::ofstream(pending / "backup") << "original";
    EXPECT_THROW(ClassificationPublication(request, {input}), std::runtime_error);
    EXPECT_TRUE(fs::exists(pending / "backup"));
}

TEST(CoordinateSensitivity, RechecksBeforeRenamesAndRollsBackPartialBackup)
{
    const command_test::ScopedTempDir dir("sensitivity_rollback");
    ElementPredictionRequest request;
    request.model_key_tag = "key";
    request.output_dir = dir.path();
    const auto input = dir.path() / "inventory";
    const auto csv = dir.path() / "key_element_prediction.csv";
    const auto metadata = dir.path() / "key_element_prediction_metadata.json";
    std::ofstream(input) << "1\n";
    std::ofstream(metadata) << "previous metadata";
    const auto digest = FileSha256(metadata);
    ClassificationPublication publication(request, {input});
    std::ofstream(publication.Staged(PredictionFile::Csv)) << "new";
    std::ofstream(publication.Staged(PredictionFile::Metadata)) << "new";
    fs::create_hard_link(input, csv);
    EXPECT_THROW(publication.Publish(), std::runtime_error);
    EXPECT_TRUE(fs::equivalent(csv, input));
    fs::remove(csv);
    std::ofstream(csv) << "previous predictions";
    const auto hash = FileSha256(csv);
    // Force the second backup rename to fail after metadata was moved.
    fs::create_directory(publication.Folder() / "previous-0");
    EXPECT_THROW(publication.Publish(), fs::filesystem_error);
    EXPECT_EQ(FileSha256(csv), hash);
    EXPECT_EQ(FileSha256(metadata), digest);
}

} // namespace
} // namespace rhbm_gem::core::command_internal

#include "detail/CommandRunner.hpp"
#include "detail/PotentialAnalysis.hpp"
#include "core/estimator/joint_component/PostJointQScore.hpp"
#include "data/detail/ModelAnalysisData.hpp"
#include "data/io/QScoreStorage.hpp"
#include "utils/domain/FileFingerprint.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisEditor.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/Timer.hpp>

#include <boost/uuid/random_generator.hpp>
#include <boost/uuid/uuid_io.hpp>
#include <cmath>
#include <sstream>

namespace rhbm_gem::core::command_internal {
namespace {

CommandOutcome RunQScore(const QScoreRequest & request)
{
    const auto & key = request.model_key_tag;
    auto [model, digest] = LoadJointParent(request.database_path, key, request.output_database);
    auto & joint = ModelAnalysisData::Of(*model).joint_result.value();
    detail::QScoreMetrics metrics;
    {
        Timer<> timer;
        auto map = VerifiedMap(joint.metadata, request.map_file_path);
        const auto problem = BuildJointProblem(*map, *model);
        CheckJointProblem(problem, joint);
        model->EditAnalysis().BindJointMapObservations(*map);
        timer.Print("QScore map and support verification");

        // Setting the reference invalidates prior comparisons, so it must come first.
        ComputeStandardQScores(*model, *map);
        const auto reconstruction = detail::AttachContributorReconstruction(*model, problem, joint);
        auto results = detail::BuildPostJointQScores(*map, *model, problem, joint, &reconstruction, metrics);
        model->EditAnalysis().ApplyPostJointQScoresBatch(std::move(results));
    }

    if (FileSha256(request.database_path) != digest)
        throw std::invalid_argument("Joint source changed during QScore calculation.");
    const auto run = boost::uuids::to_string(boost::uuids::random_generator()());
    qscore_storage::Save(request.output_database, key, *model, digest, run);

    std::size_t standard{};
    for (const auto * atom : model->GetSelectedAtoms())
        if (std::isfinite(atom->GetStandardQScore())) ++standard;
    const auto outcome = !standard && !metrics.qscore_available ? CommandOutcome::QScoreUnavailable :
        standard == metrics.qscore_targets && !metrics.qscore_unavailable ? CommandOutcome::QScoreCompleted :
        CommandOutcome::QScorePartial;
    std::ostringstream message;
    message << "[QScore] Saved " << run << " for Joint parent " << joint.joint_run_id
        << " | status=" << (outcome == CommandOutcome::QScoreCompleted ? "completed" :
            outcome == CommandOutcome::QScorePartial ? "partial" : "unavailable")
        << " | targets=" << metrics.qscore_targets << " | standard=" << standard
        << " | paired=" << metrics.qscore_available << " | samples=" << metrics.qscore_samples
        << " | contributions=" << metrics.qscore_contributions << " | halos=" << metrics.qscore_halos
        << " | extra_halos=" << metrics.qscore_extra_halos
        << " | unavailable_halos=" << metrics.qscore_unavailable_halos
        << " | comparison_seconds=" << metrics.qscore_seconds
        << " | estimated_payload_bytes=" << metrics.estimated_qscore_peak_bytes;
    Logger::Log(LogLevel::Info, message.str());
    return outcome;
}

} // namespace

CommandResult ExecuteQScoreCommand(const QScoreRequest & request)
{
    using Request = QScoreRequest;
    CommandOutcome outcome{CommandOutcome::Completed};
    auto result = CommandRunner<Request>{}.Run(request,
        [](auto & runner, const Request & prepared)
        {
            runner.RequireExistingPath(prepared, &Request::database_path);
            runner.RequireNonEmptyList(prepared, &Request::model_key_tag);
            runner.RequireNonEmptyList(prepared, &Request::output_database);
            runner.RequireOptionalExistingPath(prepared, &Request::map_file_path);
        },
        [&](const Request & prepared)
        {
            try
            {
                outcome = RunQScore(prepared);
                return true;
            }
            catch (const std::exception & error)
            {
                Logger::Log(LogLevel::Error, "qscore: " + std::string(error.what()));
                return false;
            }
        });
    result.outcome = outcome;
    return result;
}

} // namespace rhbm_gem::core::command_internal

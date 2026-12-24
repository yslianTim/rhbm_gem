#include "detail/CommandRunner.hpp"
#include "detail/PotentialAnalysis.hpp"
#include "core/estimator/PotentialFittingWorkflow.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/Timer.hpp>

#include <boost/uuid/random_generator.hpp>
#include <boost/uuid/uuid_io.hpp>

namespace rhbm_gem::core::command_internal {

namespace {
CommandOutcome RunRhbm(const PotentialRhbmRequest & request)
{
    const auto & key = request.model_key_tag;
    auto [parent, digest] = LoadJointParent(request.database_path, key, request.output_database);
    auto model = LoadAnnotatedJoint(*parent, request.model_file_path);
    parent.reset();
    const auto & joint = *model->GetAnalysisView().GetJointResult();
    {
        Timer<> timer;
        const auto problem = BuildJointProblem(joint, *model);
        CheckJointProblem(problem, joint);
        timer.Print("RHBM support reconstruction and verification");
        detail::JointPostprocessingMetrics metrics;
        detail::RunRhbmWorkflow(*model, problem, FitOptions{}, metrics);
    }

    const auto run = boost::uuids::to_string(boost::uuids::random_generator()());
    DataRepository destination(request.output_database, DataRepository::Access::RhbmOutput);
    destination.SaveRhbm(*model, key, run, digest, request.database_path);
    Logger::Log(LogLevel::Info, "Saved RHBM run " + run + " for Joint parent " + joint.joint_run_id);
    return HasUnavailableJointContributorReconstruction(joint) ?
        CommandOutcome::RhbmReconstructionUnavailable : CommandOutcome::RhbmCompleted;
}
} // namespace

CommandResult ExecutePotentialRhbmCommand(const PotentialRhbmRequest & request)
{
    using Request = PotentialRhbmRequest;
    CommandOutcome outcome{CommandOutcome::Completed};
    auto result = CommandRunner<Request>{}.Run(request,
        [](auto & runner, const Request & prepared)
        {
            runner.RequireExistingPath(prepared, &Request::database_path);
            runner.RequireNonEmptyList(prepared, &Request::model_key_tag);
            runner.RequireNonEmptyList(prepared, &Request::output_database);
            runner.RequireOptionalExistingPath(prepared, &Request::model_file_path);
        },
        [&](const Request & prepared)
        {
            try
            {
                outcome = RunRhbm(prepared);
                return true;
            }
            catch (const std::exception & error)
            {
                Logger::Log(LogLevel::Error, "potential_rhbm: " + std::string(error.what()));
                return false;
            }
        });
    result.outcome = outcome;
    return result;
}

} // namespace rhbm_gem::core::command_internal

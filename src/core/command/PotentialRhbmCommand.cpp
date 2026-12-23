#include "detail/CommandRunner.hpp"
#include "detail/PotentialAnalysis.hpp"
#include "core/estimator/PotentialFittingWorkflow.hpp"
#include "data/detail/LocalPotentialEntry.hpp"
#include "data/detail/ModelAnalysisData.hpp"
#include "data/io/JointGeometry.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/Timer.hpp>

#include <boost/uuid/random_generator.hpp>
#include <boost/uuid/uuid_io.hpp>
#include <limits>

namespace rhbm_gem::core::command_internal {

std::unique_ptr<ModelObject> LoadAnnotatedJoint(const ModelObject & source,
    const std::filesystem::path & override_path)
{
    auto model = ReadJointAnnotations(source, override_path);
    const auto & saved = ModelAnalysisData::Of(source);
    auto & data = ModelAnalysisData::Of(*model);
    data.joint_result = saved.joint_result;
    data.joint_parent_sha256 = saved.joint_parent_sha256;
    for (const auto & [serial, entry] : saved.AtomLocalEntries())
        data.SetAtomLocalEntry(*model->FindAtomPtr(serial), std::make_unique<LocalPotentialEntry>(*entry));
    const auto missing = std::numeric_limits<double>::quiet_NaN();
    model->SetStandardAverageQScore(missing);
    model->SetReferenceHeight(missing);
    model->SetReferenceOffset(missing);
    for (const auto & atom : model->GetAtomList()) atom->SetStandardQScore(missing);
    return model;
}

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

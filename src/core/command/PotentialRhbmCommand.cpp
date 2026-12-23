#include "detail/CommandRunner.hpp"
#include "detail/PotentialAnalysis.hpp"
#include "core/estimator/PotentialFittingWorkflow.hpp"
#include "data/detail/LocalPotentialEntry.hpp"
#include "data/detail/ModelAnalysisData.hpp"
#include "data/io/JointGeometry.hpp"
#include "utils/domain/FileFingerprint.hpp"

#include <rhbm_gem/core/CommandSystem.hpp>
#include <rhbm_gem/data/io/ModelMapFileIO.hpp>
#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/Timer.hpp>

#include <boost/uuid/random_generator.hpp>
#include <boost/uuid/uuid_io.hpp>
#include <limits>
#include <unordered_set>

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

namespace rhbm_gem::core {

void ImportLegacyJoint(const std::filesystem::path & source, const std::string & key,
    const std::filesystem::path & destination, const std::filesystem::path & model,
    const std::filesystem::path & map)
{
    namespace fs = std::filesystem;
    DataRepository archive(source, DataRepository::Access::ReadOnly);
    if (archive.RecordKind(key) != DataRepository::Kind::Legacy || destination.empty() || fs::exists(destination))
        throw std::invalid_argument("Import requires a v28 source and a new destination file.");
    const auto old = archive.LoadModel(key);
    const auto & data = ModelAnalysisData::Of(*old);
    if (!data.joint_result || !IsQualifiedJointAnalysisResult(*data.joint_result) ||
        data.joint_result->joint_run_id.empty() || !data.joint_result->metadata.map_normalization)
        throw std::invalid_argument("Cannot verify an archived Joint endpoint without its run and normalization.");
    auto joint = *data.joint_result;
    auto & metadata = joint.metadata;
    if (!model.empty()) metadata.model_path = fs::absolute(model).string();
    if (!map.empty()) metadata.map_path = fs::absolute(map).string();
    if (FileSha256(metadata.model_path) != metadata.model_sha256)
        throw std::invalid_argument("Archived Joint model SHA-256 mismatch.");
    auto original = ReadModel(metadata.model_path);
    if (FileSha256(metadata.model_path) != metadata.model_sha256 ||
        original->GetNumberOfAtom() != old->GetNumberOfAtom())
        throw std::invalid_argument("Archived Joint model identity mismatch.");

    // v28 SQL rows were sorted by serial. Restore source order before selecting Output.
    for (const auto & atom : original->GetAtomList())
    {
        const auto * saved = old->FindAtomPtr(atom->GetSerialID());
        if (!saved || saved->GetPosition() != atom->GetPosition() || saved->GetElement() != atom->GetElement())
            throw std::invalid_argument("Archived Joint geometry or hydrogen mask mismatch.");
    }
    std::unordered_set<int> selected;
    for (const auto * atom : old->GetSelectedAtoms()) selected.insert(atom->GetSerialID());
    original->SelectAtoms([&](const AtomObject & atom) { return selected.contains(atom.GetSerialID()); });
    if (metadata.simulation) original->ApplySimulationMetadata(old->GetResolution());
    auto density = command_internal::VerifiedMap(metadata, {});
    const auto problem = BuildJointProblem(*density, *original);
    command_internal::CheckJointDomain(problem, joint);
    metadata.geometry_sha256 = JointGeometrySha256(*original);
    metadata.selection_sha256 = JointSelectionSha256(*original);
    metadata.support_sha256 = detail::JointSupportSha256(problem);
    joint.original_observations = problem.OriginalInput().observations;

    auto & target = ModelAnalysisData::Of(*original);
    for (const auto & [serial, entry] : data.AtomLocalEntries())
    {
        if (const auto & peeling = entry->PostFitPeeling())
            for (const auto & sample : peeling->samples)
                if (sample.observation.map_value != joint.original_observations.at(sample.observation.original_row_index))
                    throw std::invalid_argument("Archived Joint observation mismatch.");
        auto copy = std::make_unique<LocalPotentialEntry>(*entry);
        copy->ClearPeeling();
        copy->ClearGroupMemberResult();
        target.SetAtomLocalEntry(*original->FindAtomPtr(serial), std::move(copy));
    }
    joint.contributor_reconstruction.reset();
    std::erase_if(joint.evidence, [](const JointCheck & check) {
        return check.name == JointContributorReconstructionEvidenceName;
    });
    target.joint_result = std::move(joint);
    DataRepository(destination).SaveJoint(*original, key);
}

} // namespace rhbm_gem::core

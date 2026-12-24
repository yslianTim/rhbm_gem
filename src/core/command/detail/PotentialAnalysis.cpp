#include "PotentialAnalysis.hpp"
#include "core/estimator/PotentialFittingWorkflow.hpp"
#include "data/detail/LocalPotentialEntry.hpp"
#include "data/detail/ModelAnalysisData.hpp"
#include "data/io/JointGeometry.hpp"
#include "utils/domain/FileFingerprint.hpp"

#include <rhbm_gem/core/QScoreHelper.hpp>
#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#include <cstring>
#include <limits>

namespace rhbm_gem::core::command_internal {

std::pair<std::unique_ptr<ModelObject>, std::string> LoadJointParent(
    const std::filesystem::path & database, const std::string & key, const std::filesystem::path & output)
{
    namespace fs = std::filesystem;
    if (fs::exists(output) && fs::equivalent(database, output))
        throw std::invalid_argument("Output must be a different file from the Joint source.");

    DataRepository source(database, DataRepository::Access::ReadOnly);
    const auto digest = FileSha256(database);
    if (source.RecordKind(key) != DataRepository::Kind::Joint)
        throw std::invalid_argument("A Joint-only parent is required. Supply a potential_joint database.");
    auto parent = source.LoadModel(key);
    const auto & result = parent->GetAnalysisView().GetJointResult();
    if (!result || !IsQualifiedJointAnalysisResult(*result) || result->joint_run_id.empty() ||
        !result->metadata.map_normalization || !result->metadata.solver || !result->metadata.software)
        throw std::invalid_argument("Missing or unqualified Joint parent.");
    return {std::move(parent), digest};
}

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

std::unique_ptr<MapObject> VerifiedMap(const JointAnalysisMetadata & saved, const std::filesystem::path & path)
{
    auto metadata = saved;
    if (!path.empty()) metadata.map_path = path.string();
    if (FileSha256(metadata.map_path) != saved.map_sha256)
        throw std::invalid_argument("Original map SHA-256 mismatch. Verify --map.");
    auto map = LoadPotentialMap(metadata);
    if (metadata.grid_size != saved.grid_size || metadata.grid_spacing != saved.grid_spacing ||
        metadata.origin != saved.origin || metadata.map_normalization->requested != saved.map_normalization->requested ||
        metadata.map_normalization->applied != saved.map_normalization->applied ||
        metadata.map_normalization->divisor != saved.map_normalization->divisor)
        throw std::invalid_argument("Original map geometry or normalization differs from the saved run.");

    return map;
}

void CheckJointProblem(const JointProblem & problem, const JointAnalysisResult & joint)
{
    const auto & original = problem.OriginalInput();
    if (joint.atom_ids != original.atom_ids || joint.row_ids != original.row_ids ||
        joint.selection_domain != original.selection_domain ||
        joint.fitting_row_ids != problem.Input().row_ids ||
        joint.fitting_to_original_contributors != problem.FittingToOriginalContributors() ||
        joint.fitting_to_original_rows != problem.FittingToOriginalRows() ||
        joint.observation_scale != problem.ObservationScale())
        throw std::invalid_argument("Joint domain or observation scale differs from the saved run.");
    if (joint.metadata.support_sha256 != detail::JointSupportSha256(problem) ||
        joint.original_observations.size() != original.observations.size() ||
        std::memcmp(joint.original_observations.data(), original.observations.data(),
            original.observations.size() * sizeof(double)) != 0)
        throw std::invalid_argument("Joint selection, support or original map observations differ from the saved run.");
}

void ComputeStandardQScores(ModelObject & model, const MapObject & map)
{
#ifdef RHBM_GEM_TEST_INSTRUMENTATION
    ++standard_qscore_calls;
#endif
    const auto [height, offset] = GetReferenceGaussianParameters(map);
    model.SetReferenceHeight(height);
    model.SetReferenceOffset(offset);
    double sum{};
    for (auto * atom : model.GetSelectedAtoms())
    {
        try
        {
            atom->SetStandardQScore(CalculateQScoreForAtom(*atom, map, model, height, offset));
        }
        catch (const std::out_of_range & error)
        {
            Logger::Log(LogLevel::Warning, "[QScore] Standard score unavailable for atom " +
                std::to_string(atom->GetSerialID()) + ": " + error.what());
        }
        sum += atom->GetStandardQScore();
    }
    model.SetStandardAverageQScore(sum / static_cast<double>(model.GetSelectedAtomCount()));
}

} // namespace rhbm_gem::core::command_internal

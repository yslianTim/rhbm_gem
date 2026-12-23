#include "QScoreStorage.hpp"
#include "SimulationBuildInfo.hpp"
#include "core/estimator/joint_component/ContributorReconstruction.hpp"
#include "data/detail/LocalPotentialEntry.hpp"
#include "data/detail/ModelAnalysisData.hpp"
#include "data/detail/PostJointQScoreValidation.hpp"
#include "detail/JointResultJson.hpp"
#include "detail/StageResultJson.hpp"
#include "sqlite/SQLiteWrapper.hpp"
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisEditor.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <boost/hash2/hash_append.hpp>
#include <boost/hash2/sha2.hpp>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace rhbm_gem::qscore_storage {
namespace {
constexpr auto CreateRun=R"sql(CREATE TABLE qscore_run (
    key_tag TEXT PRIMARY KEY NOT NULL, qscore_run_id TEXT UNIQUE NOT NULL,
    parent_joint_run_id TEXT NOT NULL, source_sha256 TEXT NOT NULL,
    parent_sha256 TEXT NOT NULL, map_sha256 TEXT NOT NULL,
    contract TEXT NOT NULL, software_version TEXT NOT NULL,
    reference_height REAL NOT NULL, reference_offset REAL NOT NULL, standard_average_qscore REAL,
    output_count INTEGER NOT NULL, standard_available_count INTEGER NOT NULL,
    paired_available_count INTEGER NOT NULL, reconstruction_json TEXT NOT NULL, payload_sha256 TEXT NOT NULL
))sql";
constexpr auto CreateAtom=R"sql(CREATE TABLE qscore_atom (
    qscore_run_id TEXT NOT NULL REFERENCES qscore_run(qscore_run_id) ON DELETE CASCADE,
    serial_id INTEGER NOT NULL, standard_qscore REAL, post_joint_qscore_json TEXT NOT NULL,
    PRIMARY KEY(qscore_run_id,serial_id)
))sql";

void CheckSchema(SQLiteWrapper & db,bool create)
{
    SQLiteWrapper::StatementGuard guard(db);
    db.Prepare("PRAGMA user_version");
    if (db.StepNext()!=SQLiteWrapper::StepRow()) throw std::runtime_error(db.ErrorMessage());
    const auto version=db.GetColumn<int>(0);
    db.Prepare("SELECT sql FROM sqlite_master WHERE name NOT GLOB 'sqlite_*' ORDER BY name");
    const auto first=db.StepNext();
    if (create && !version && first==SQLiteWrapper::StepDone())
    {
        db.Finalize();
        db.Execute(CreateRun);
        db.Execute(CreateAtom);
        db.Execute("PRAGMA user_version=1");
        return;
    }
    if (version!=1 || first!=SQLiteWrapper::StepRow() || db.GetColumn<std::string>(0)!=CreateAtom ||
        db.StepNext()!=SQLiteWrapper::StepRow() || db.GetColumn<std::string>(0)!=CreateRun ||
        db.StepNext()!=SQLiteWrapper::StepDone())
        throw std::invalid_argument("Expected a dedicated QScore v1 database.");
    db.Prepare("PRAGMA foreign_key_check");
    if (db.StepNext()!=SQLiteWrapper::StepDone())
        throw std::invalid_argument("Invalid QScore foreign key.");
}

const JointAnalysisResult & Parent(const ModelObject & model,const std::string & key)
{
    const auto & data=ModelAnalysisData::Of(model);
    const auto & joint=data.joint_result;
    if (key.empty() || model.GetKeyTag()!=key || data.joint_parent_sha256.empty() || !joint ||
        !IsQualifiedJointAnalysisResult(*joint) || joint->joint_run_id.empty() || !joint->metadata.map_sha256 ||
        !joint->selection_domain || model.GetSelectedAtoms().empty() ||
        model.GetSelectedAtomCount()!=joint->selection_domain->output_indices.size())
        throw std::invalid_argument("QScore requires a matching, qualified Joint publication.");
    return *joint;
}

struct Score
{
    double standard;
    std::string paired;
};
struct Run
{
    std::string id,source,software,reconstruction;
    double height{},offset{},average{};
    std::uint64_t standard_count{},paired_count{};
    std::map<int,Score> scores;
};

std::string Digest(const ModelObject & model,const Run & run)
{
    const auto & data=ModelAnalysisData::Of(model);
    boost::hash2::sha2_256 hash;
    const auto append=[&](const auto &... fields) {
        (boost::hash2::hash_append(hash,boost::hash2::little_endian_flavor{},fields),...);
    };
    // SQLite stores an unavailable Standard score as NULL. Keep a valid zero distinct.
    const auto score=[&](double value) {
        append(std::isnan(value));
        if (!std::isnan(value)) append(value);
    };
    append(model.GetKeyTag(),run.id,data.joint_result->joint_run_id,run.source,data.joint_parent_sha256,
        *data.joint_result->metadata.map_sha256,std::string_view(PostJointQScoreContract),run.software,
        run.height,run.offset,run.standard_count,run.paired_count,run.reconstruction);
    score(run.average);
    for (const auto & [id,row]:run.scores)
    {
        append(id,row.paired);
        score(row.standard);
    }
    return boost::hash2::to_string(hash.result());
}

double Nullable(SQLiteWrapper & db,int column)
{
    return db.IsNull(column) ? std::numeric_limits<double>::quiet_NaN() : db.GetColumn<double>(column);
}

Run Read(SQLiteWrapper & db,const std::string & key,const ModelObject & model,const std::string & expected={})
{
    const auto & joint=Parent(model,key);
    SQLiteWrapper::StatementGuard guard(db);
    db.Prepare("SELECT * FROM qscore_run WHERE key_tag=? "
        "AND typeof(reference_height)='real' AND typeof(reference_offset)='real' "
        "AND typeof(standard_average_qscore) IN ('real','null') AND typeof(output_count)='integer' "
        "AND typeof(standard_available_count)='integer' AND typeof(paired_available_count)='integer'");
    db.Bind(1,key);
    if (db.StepNext()!=SQLiteWrapper::StepRow())
        throw std::invalid_argument("Missing QScore run for key '"+key+"'.");
    Run run;
    run.id=db.GetColumn<std::string>(1);
    run.source=db.GetColumn<std::string>(3);
    run.software=db.GetColumn<std::string>(7);
    run.height=db.GetColumn<double>(8);
    run.offset=db.GetColumn<double>(9);
    run.average=Nullable(db,10);
    run.standard_count=db.GetColumn<std::uint64_t>(12);
    run.paired_count=db.GetColumn<std::uint64_t>(13);
    run.reconstruction=db.GetColumn<std::string>(14);
    const auto payload=db.GetColumn<std::string>(15);
    if (run.id.empty() || run.id==joint.joint_run_id || run.source.size()!=64 ||
        run.source.find_first_not_of("0123456789abcdef")!=std::string::npos || run.software.empty() ||
        db.GetColumn<std::string>(2)!=joint.joint_run_id ||
        db.GetColumn<std::string>(4)!=ModelAnalysisData::Of(model).joint_parent_sha256 ||
        db.GetColumn<std::string>(5)!=*joint.metadata.map_sha256 ||
        db.GetColumn<std::string>(6)!=PostJointQScoreContract ||
        db.GetColumn<std::uint64_t>(11)!=model.GetSelectedAtomCount() ||
        !std::isfinite(run.height) || !std::isfinite(run.offset))
        throw std::invalid_argument("QScore run or parent mismatch for key '"+key+"'.");

    db.Prepare("SELECT serial_id,standard_qscore,post_joint_qscore_json, "
        "typeof(serial_id)='integer' AND typeof(standard_qscore) IN ('real','null') "
        "FROM qscore_atom WHERE qscore_run_id=?");
    db.Bind(1,run.id);
    int rc;
    while ((rc=db.StepNext())==SQLiteWrapper::StepRow())
    {
        const auto id=db.GetColumn<int>(0);
        if (!db.GetColumn<int>(3) || db.GetColumn<std::int64_t>(0)!=id ||
            !run.scores.emplace(id,Score{Nullable(db,1),db.GetColumn<std::string>(2)}).second)
            throw std::invalid_argument("Invalid QScore atom ID.");
    }
    if (rc!=SQLiteWrapper::StepDone()) throw std::runtime_error(db.ErrorMessage());
    if (run.scores.size()!=model.GetSelectedAtomCount() || Digest(model,run)!=payload ||
        (!expected.empty() && payload!=expected))
        throw std::invalid_argument("QScore payload or Output coverage mismatch.");
    return run;
}

std::vector<std::pair<int,PostJointQScoreResult>> Decode(const ModelObject & model,const Run & run)
{
    std::vector<std::pair<int,PostJointQScoreResult>> results;
    std::size_t standard{},paired{};
    double sum{};
    for (const auto * atom:model.GetSelectedAtoms())
    {
        const auto id=atom->GetSerialID();
        const auto & row=run.scores.at(id);
        auto & q=results.emplace_back(id,stage_result_io::DecodeQScore(row.paired)).second;
        if (q.scores) ++paired;
        if (!std::isnan(row.standard)) ++standard;
        if (std::abs(row.standard)>1.0+1.0e-12 || std::isnan(row.standard)!=(q.reason=="sample-outside-map"))
            throw std::invalid_argument("Invalid Standard QScore or missing-data reason.");
        sum+=row.standard;
    }
    const auto average=sum/static_cast<double>(results.size());
    if (standard!=run.standard_count || paired!=run.paired_count ||
        (average!=run.average && !(std::isnan(average) && std::isnan(run.average))))
        throw std::invalid_argument("Invalid QScore summary.");
    return results;
}
} // namespace

void Save(const std::filesystem::path & output,const std::string & key,const ModelObject & model,
    const std::string & source_sha256,const std::string & run_id)
{
    const auto & joint=Parent(model,key);
    const auto & data=ModelAnalysisData::Of(model);
    core::detail::ValidateSavedContributorReconstruction(joint,&model);
    Run run;
    run.id=run_id;
    run.source=source_sha256;
    run.software=RHBM_GEM_SIMULATION_VERSION;
    run.reconstruction=joint_result_io::EncodeReconstruction(joint);
    run.height=model.GetReferenceHeight();
    run.offset=model.GetReferenceOffset();
    run.average=model.GetStandardAverageQScore();
    for (const auto * atom:model.GetSelectedAtoms())
    {
        const auto * entry=data.FindAtomLocalEntry(*atom);
        if (!entry || !entry->PostJointQScore()) throw std::invalid_argument("Missing Output QScore.");
        const auto & q=*entry->PostJointQScore();
        if (q.scores) ++run.paired_count;
        if (std::isfinite(atom->GetStandardQScore())) ++run.standard_count;
        run.scores.emplace(atom->GetSerialID(),Score{atom->GetStandardQScore(),stage_result_io::EncodeQScore(q)});
    }
    const auto payload=Digest(model,run);
    SQLiteWrapper db(output);
    SQLiteWrapper::TransactionGuard transaction(db);
    CheckSchema(db,true);
    {
        SQLiteWrapper::StatementGuard guard(db);
        db.Prepare("DELETE FROM qscore_run WHERE key_tag=?");
        db.Bind(1,key);
        db.StepOnce();
        db.Prepare("INSERT INTO qscore_run VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)");
        db.Bind(1,key); db.Bind(2,run.id); db.Bind(3,joint.joint_run_id); db.Bind(4,run.source);
        db.Bind(5,data.joint_parent_sha256); db.Bind(6,*joint.metadata.map_sha256);
        db.Bind<std::string_view>(7,PostJointQScoreContract); db.Bind(8,run.software);
        db.Bind(9,run.height); db.Bind(10,run.offset); db.Bind(11,run.average);
        db.Bind<std::uint64_t>(12,run.scores.size()); db.Bind(13,run.standard_count);
        db.Bind(14,run.paired_count); db.Bind(15,run.reconstruction); db.Bind(16,payload);
        db.StepOnce();
        db.Prepare("INSERT INTO qscore_atom VALUES (?,?,?,?)");
        for (const auto & [id,row]:run.scores)
        {
            db.Bind(1,run.id); db.Bind(2,id); db.Bind(3,row.standard); db.Bind(4,row.paired);
            db.StepOnce();
            db.Reset();
        }
    }
    const data_internal::PostJointQScoreValidation validation(model);
    for (const auto & [id,q]:Decode(model,Read(db,key,model,payload)))
    {
        const auto & atom=*model.FindAtomPtr(id);
        const auto reason=validation.Validate(q,atom,data.FindAtomLocalEntry(atom)->JointStageEstimate());
        if (!reason.empty()) throw std::invalid_argument(reason);
    }
    transaction.Commit();
}

void Load(const std::filesystem::path & database,const std::string & key,ModelObject & model)
{
    SQLiteWrapper db(database,true);
    SQLiteWrapper::TransactionGuard transaction(db);
    CheckSchema(db,false);
    const auto run=Read(db,key,model);
    auto results=Decode(model,run);
    transaction.Commit();

    auto & joint=*ModelAnalysisData::Of(model).joint_result;
    if (joint.contributor_reconstruction)
    {
        if (joint_result_io::EncodeReconstruction(joint)!=run.reconstruction)
            throw std::invalid_argument("QScore and RHBM contributor reconstruction differ.");
    }
    else
    {
        joint_result_io::DecodeReconstruction(joint,run.reconstruction);
        const auto & saved=*joint.contributor_reconstruction;
        if (!saved.qualified_donor_count && !saved.replacements.empty())
            joint.evidence.push_back({std::string(JointContributorReconstructionEvidenceName),
                JointCheckStatus::Unavailable,JointEvidenceScope::AssembledGlobal,{}, {},
                std::string(NoQualifiedReconstructionDonors)});
    }
    core::detail::ValidateSavedContributorReconstruction(joint,&model);
    model.SetReferenceHeight(run.height);
    model.SetReferenceOffset(run.offset);
    model.EditAnalysis().ApplyPostJointQScoresBatch(std::move(results));
    model.SetStandardAverageQScore(run.average);
    for (auto * atom:model.GetSelectedAtoms()) atom->SetStandardQScore(run.scores.at(atom->GetSerialID()).standard);
}
} // namespace rhbm_gem::qscore_storage

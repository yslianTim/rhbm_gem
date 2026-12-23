#include <gtest/gtest.h>
#include "support/JointQScoreFixture.hpp"
#include "core/painter/detail/PotentialPlotBuilder.hpp"
#include "data/detail/LocalPotentialEntry.hpp"
#include "data/detail/ModelAnalysisData.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#ifdef HAVE_ROOT
#include <TGraphErrors.h>
#endif

namespace {
using namespace qscore_test;
// Scalar oracle uses the mathematical kernel, separate from GaussianModel3D.
double Response(const GaussianModel3D & m,double r)
{
    const double w=m.GetWidth();
    return m.GetAmplitude()*std::exp(-r*r/(2*w*w))/std::pow(2*std::numbers::pi*w*w,1.5)+
        m.GetOffset()*(r==0 ? std::sqrt(2/std::numbers::pi)/w : std::erf(r/(std::sqrt(2.)*w))/r);
}
void ExpectOracle(Fixture & f)
{
    const auto & result=f.results.front().second;
    ASSERT_TRUE(result.scores) << result.reason;
    const auto & target=*f.model->FindAtomPtr(1);
    const auto samples=PrepareQScoreSamples(target,*f.map,*f.model);
    std::vector<double> y,standard,joint;
    std::size_t evaluations{};
    const auto & target_point=AtomLocalPotentialView::For(target).GetJointStageModel();
    for (const auto & sample:samples)
    {
        long double response=sample.response;
        for (const auto & atom:f.model->GetAtomList())
        {
            if (atom.get()==&target || atom->GetElement()==Element::HYDROGEN) continue;
            double square{};
            for (std::size_t axis=0;axis<3;++axis)
            {const double delta=sample.point.position[axis]-atom->GetPositionRef()[axis];square+=delta*delta;}
            if (square>6.25) continue;
            GaussianModel3D point{0,1,0};
            const auto view=AtomLocalPotentialView::For(*atom);
            const auto & replacements=f.snapshot.contributor_reconstruction->replacements;
            const auto replacement=std::find_if(replacements.begin(),replacements.end(),[&](const auto & record) {
                return record.atom_id==std::to_string(atom->GetSerialID());
            });
            if (replacement!=replacements.end())
                point=GaussianModel3D{replacement->amplitude,replacement->width,replacement->charge};
            else if (view.IsAvailable() && view.HasJointStageModel()) point=view.GetJointStageModel();
            else
            {
                const auto median=GeometryLocalFittingMedian(f.halos.donor_index->Query(atom->GetPositionRef()));
                point=GaussianModel3D{median[0],median[1],median[2]};
            }
            response-=Response(point,std::sqrt(square));
            ++evaluations;
        }
        y.push_back(static_cast<double>(response));
        const double r=sample.point.distance;
        standard.push_back(f.model->GetReferenceHeight()*std::exp(-r*r/(2*.6*.6))+f.model->GetReferenceOffset());
        joint.push_back(Response(target_point,r));
    }
    const auto green=CalculateQScoreCorrelation(y,standard),red=CalculateQScoreCorrelation(y,joint);
    ASSERT_TRUE(green.value); ASSERT_TRUE(red.value);
    EXPECT_NEAR(result.scores->standard,*green.value,2e-14);
    EXPECT_NEAR(result.scores->joint,*red.value,2e-14);
    EXPECT_EQ(result.sample_count,samples.size());
    EXPECT_EQ(result.evaluated_contributions,evaluations);
    for (const auto score:{result.scores->standard,result.scores->joint})
    { EXPECT_TRUE(std::isfinite(score));EXPECT_GE(score,-1.-1e-12);EXPECT_LE(score,1.+1e-12); }
}
}

TEST(PostJointQScoreTest, IsolatedAtomPreservesBlueAndEquivalentReferences)
{
    auto f=Make();
    ASSERT_TRUE(f.results.front().second.scores);
    const auto scores=*f.results.front().second.scores;
    EXPECT_EQ(scores.standard,f.model->FindAtomPtr(1)->GetStandardQScore());
    EXPECT_NEAR(scores.standard,scores.joint,1e-12);
    EXPECT_EQ(f.metrics.qscore_contributions,0u);
    EXPECT_EQ(f.metrics.qscore_available,1u);
    ExpectOracle(f);
}

TEST(PostJointQScoreTest, RequiresParentRunAndOriginalObservations)
{
    auto f=Make();
    f.snapshot.joint_run_id="other-run";
    EXPECT_THROW(f.Calculate(),std::invalid_argument);
    f.snapshot.joint_run_id="qscore-test-run";
    f.snapshot.original_observations=f.problem->OriginalInput().observations;
    EXPECT_NO_THROW(f.Calculate());
    f.snapshot.original_observations.front()+=1.;
    EXPECT_THROW(f.Calculate(),std::invalid_argument);
}

TEST(PostJointQScoreTest, OverlappingGaussianAndChargeUseOnePeeledDataset)
{
    for (const double charge:{0.,.35})
    {
        auto f=Make({{{0,0,0},{2,.6,charge}},{{1.2,0,0},{2.3,.55,-charge}}});
        ExpectOracle(f);
        EXPECT_EQ(f.metrics.qscore_available,2u);
        EXPECT_GT(f.metrics.qscore_contributions,0u);
        EXPECT_NE(f.results.front().second.scores->standard,f.model->FindAtomPtr(1)->GetStandardQScore());
    }
}

TEST(PostJointQScoreTest, ScreensDonorWithoutChangingItsChargeProfileOrJointReference)
{
    auto f=Make({{{0,0,0},{2,.6,.1}},{{1.2,0,0},{2.3,.55,-.3}}});
    const auto original=f.results.front().second.scores;
    ASSERT_TRUE(original);
    const auto accepted=AtomLocalPotentialView::For(*f.model->FindAtomPtr(2)).GetJointStageModel().ToVector();
    f.snapshot.contributor_reconstruction.reset();
    f.snapshot.target_evidence->point_atoms.at(1).local_conditioning="Warning";
    f.halos=BuildContributorReconstruction(*f.model,*f.problem,f.snapshot,"qscore-test-run");
    f.snapshot.contributor_reconstruction=f.halos.TakeSnapshot();
    EXPECT_EQ(f.halos.audit.direct_contributor_count,2u);
    EXPECT_EQ(f.halos.audit.qualified_donor_count,1u);
    EXPECT_TRUE(f.snapshot.contributor_reconstruction->replacements.empty());
    f.model->EditAnalysis().ApplyJointResult(f.snapshot,"qscore-test-run");
    f.Calculate();
    ASSERT_TRUE(f.results.front().second.scores);
    EXPECT_EQ(f.results.front().second.scores->standard,original->standard);
    EXPECT_EQ(f.results.front().second.scores->joint,original->joint);
    EXPECT_EQ(f.results.front().second.halo_count,0u);
    EXPECT_EQ(AtomLocalPotentialView::For(*f.model->FindAtomPtr(2)).GetJointStageModel().ToVector(),accepted);
    ExpectOracle(f);
}

TEST(PostJointQScoreTest, ChargeReferenceIsKernelRatherThanConstantOffset)
{
    auto f=Make({{{0,0,0},{2,.6,.8}}});
    ExpectOracle(f);
    const auto original=f.results.front().second;
    ASSERT_TRUE(original.scores);
    EXPECT_GT(std::abs(original.scores->standard-original.scores->joint),1e-4);
    // Change only target reference. With no neighbors the peeled data and count stay fixed.
    auto changed=f.snapshot;
    changed.components.front().state->ac[1]=0;
    f.model->EditAnalysis().ApplyJointResult(changed,"qscore-test-run");
    const auto comparisons=BuildPostJointQScores(*f.map,*f.model,*f.problem,changed,&f.halos,f.metrics);
    ASSERT_TRUE(comparisons.front().second.scores);
    EXPECT_EQ(comparisons.front().second.sample_count,original.sample_count);
    EXPECT_EQ(comparisons.front().second.scores->standard,original.scores->standard);
    EXPECT_NE(comparisons.front().second.scores->joint,original.scores->joint);
}

TEST(PostJointQScoreTest, InclusiveSampleSupportAndDistantNeighborsAndHydrogen)
{
    for (const double z:{2.5,3.5})
    {
        auto f=Make({{{0,0,0},{2,.6,.1}},{{0,0,z},{2,.6,.1},false},
            {{0,0,-3.2},{2,.6,.1},false},{{.8,0,0},{2,.6,10},false,true}});
        ExpectOracle(f);
        EXPECT_EQ(f.results.front().second.contributor_count,2u);
        EXPECT_EQ(f.results.front().second.halo_count,z==2.5 ? 1u : 2u);
        EXPECT_EQ(f.metrics.qscore_targets,1u);
        EXPECT_TRUE(f.results.front().second.extra_halos.empty());
    }
}

TEST(PostJointQScoreTest, MissingOriginalHaloDonorsOnlyDisableAffectedComparisons)
{
    auto f=Make({{{-3.,0,0}},{{3.,0,0}},{{-3.,0,3.5},{2,.6,0},false}});
    ASSERT_EQ(f.results.size(),2u);
    const auto standard=f.model->FindAtomPtr(1)->GetStandardQScore();
    const auto unaffected=f.results.back().second.scores;
    ASSERT_TRUE(unaffected);
    f.snapshot.joint_run_id="qscore-test-run";
    f.snapshot.contributor_reconstruction.reset();
    for (auto & point:f.snapshot.target_evidence->point_atoms) point.local_conditioning="Warning";
    f.halos=AttachContributorReconstruction(*f.model,*f.problem,f.snapshot);
    EXPECT_EQ(f.halos.published_snapshot,&f.snapshot);
    EXPECT_EQ(f.halos.audit.unavailable,1u);
    EXPECT_TRUE(HasUnavailableJointContributorReconstruction(f.snapshot));
    f.model->EditAnalysis().ApplyJointResult(f.snapshot,f.snapshot.joint_run_id);
    f.Calculate();
    EXPECT_EQ(f.model->FindAtomPtr(1)->GetStandardQScore(),standard);
    EXPECT_FALSE(f.results.front().second.scores);
    EXPECT_EQ(f.results.front().second.reason,"contributor-unavailable");
    ASSERT_TRUE(f.results.back().second.scores);
    EXPECT_EQ(f.results.back().second.scores->standard,unaffected->standard);
    EXPECT_EQ(f.results.back().second.scores->joint,unaffected->joint);
}

TEST(PostJointQScoreTest, ExtraDomainHaloUsesQualifiedLocalDonorsWithoutChangingSnapshot)
{
    auto f=Make({{{0,0,0},{2,.6,.2}},{{3.5,0,0},{2,.6,.2},false}},true);
    ASSERT_EQ(f.snapshot.atom_ids.size(),1u);
    ASSERT_TRUE(f.results.front().second.scores);
    const auto & extra=f.results.front().second.extra_halos;
    ASSERT_EQ(extra.size(),1u); EXPECT_EQ(extra.front().atom_id,2);
    EXPECT_EQ(extra.front().donor_atom_ids,std::vector<std::string>{"1"});
    EXPECT_TRUE(f.snapshot.contributor_reconstruction->replacements.empty());
    EXPECT_FALSE(AtomLocalPotentialView::For(*f.model->FindAtomPtr(2)).IsAvailable());
    ExpectOracle(f);
    ContributorReconstructionBuildResult stale;
    auto donors=f.halos.donor_index->Donors();
    donors.front().point[2]+=1;
    stale.donor_index=std::make_unique<ReconstructionDonorIndex>(std::move(donors));
    stale.published_snapshot=&f.snapshot;
    const auto missing=BuildPostJointQScores(*f.map,*f.model,*f.problem,f.snapshot,&stale,f.metrics);
    EXPECT_FALSE(missing.front().second.scores);
    EXPECT_EQ(missing.front().second.reason,"contributor-unavailable");

    f.snapshot.contributor_reconstruction.reset();
    f.snapshot.target_evidence->point_atoms.front().local_conditioning="Warning";
    f.halos=BuildContributorReconstruction(*f.model,*f.problem,f.snapshot,"qscore-test-run");
    EXPECT_EQ(f.halos.audit.direct_contributor_count,1u);
    EXPECT_EQ(f.halos.audit.unavailable,0u);
    EXPECT_EQ(f.halos.audit.qualified_donor_count,0u);
    f.snapshot.contributor_reconstruction=f.halos.TakeSnapshot();
    f.model->EditAnalysis().ApplyJointResult(f.snapshot,"qscore-test-run");
    f.Calculate();
    EXPECT_TRUE(f.snapshot.contributor_reconstruction->replacements.empty());
    EXPECT_FALSE(HasUnavailableJointContributorReconstruction(f.snapshot));
    EXPECT_FALSE(f.results.front().second.scores);
    EXPECT_EQ(f.results.front().second.reason,"contributor-unavailable");
    EXPECT_EQ(f.results.front().second.missing_contributor_count,1u);
}

TEST(PostJointQScoreTest, MissingInvalidAndBoundaryDataHaveExplicitReasons)
{
    auto f=Make({{{0,0,0},{2,.6,.1}},{{1.2,0,0},{2,.6,.1}}});
    auto & entry=*ModelAnalysisData::Of(*f.model).FindAtomLocalEntry(*f.model->FindAtomPtr(2));
    const auto original=entry.JointStageEstimate();
    auto missing=original;missing.point.reset();entry.SetJointStageEstimate(missing);
    f.Calculate();
    EXPECT_FALSE(f.results.front().second.scores);
    EXPECT_EQ(f.results.front().second.reason,"contributor-unavailable");
    EXPECT_EQ(f.results.front().second.missing_contributor_count,1u);
    missing=original;missing.source.run_id="other-run";entry.SetJointStageEstimate(missing);
    f.Calculate();EXPECT_FALSE(f.results.front().second.scores);
    entry.SetJointStageEstimate(original);
    auto invalid_snapshot=f.snapshot;
    invalid_snapshot.components.front().state->ac[2]=std::numeric_limits<double>::max();
    invalid_snapshot.components.front().state->tau[1]=.01;
    invalid_snapshot.components.front().state->log_tau[1]=std::log(.01);
    f.model->EditAnalysis().ApplyJointResult(invalid_snapshot,"qscore-test-run");
    const auto results=BuildPostJointQScores(*f.map,*f.model,*f.problem,invalid_snapshot,&f.halos,f.metrics);
    EXPECT_FALSE(results.front().second.scores);
    EXPECT_EQ(results.front().second.reason,"nonfinite-contribution");
    auto boundary=Make({Atom{}},false,true);
    EXPECT_EQ(boundary.results.front().second.reason,"sample-outside-map");
    EXPECT_FALSE(boundary.results.front().second.scores);
    auto coarse=Make({Atom{}},true);
    const auto size=coarse.map->GetMapValueArraySize();
    auto values=std::make_unique<double[]>(size);
    std::copy_n(coarse.map->GetMapValueArray(),size,values.get());
    // x=3 is outside the Original support, but enters QScore trilinear stencils.
    for (std::size_t grid=0;grid<size;++grid)
        if (coarse.map->GetGridPosition(grid)[0]==3) values[grid]=std::numeric_limits<double>::quiet_NaN();
    MapObject nonfinite(coarse.map->GetGridSize(),coarse.map->GetGridSpacing(),coarse.map->GetOrigin(),std::move(values));
    const auto invalid=BuildPostJointQScores(nonfinite,*coarse.model,*coarse.problem,coarse.snapshot,&coarse.halos,coarse.metrics);
    EXPECT_FALSE(invalid.front().second.scores);
    EXPECT_EQ(invalid.front().second.reason,"nonfinite-response");
    EXPECT_THROW(BuildPostJointQScores(nonfinite,*f.model,*f.problem,f.snapshot,&f.halos,f.metrics),std::invalid_argument);
}

TEST(QScorePainterTest, UsesPersistedScoresSortedResidueAveragesAndMissingRecords)
{
    auto f=Make({{{0,0,0}},{{1.2,0,0}}});
    f.results.front().second.scores=PostJointQScoreValues{-.7,-.2};
    f.model->EditAnalysis().ApplyPostJointQScoresBatch(f.results);
    f.model->FindAtomPtr(1)->SetSequenceID(20);f.model->FindAtomPtr(2)->SetSequenceID(3);
    f.model->FindAtomPtr(1)->SetStandardQScore(.25);f.model->FindAtomPtr(2)->SetStandardQScore(.75);
    const auto blue=CollectResidueQScores(*f.model,QScoreMode::Standard);
    const auto green=CollectResidueQScores(*f.model,QScoreMode::JointPeeledStandard);
    const auto red=CollectResidueQScores(*f.model,QScoreMode::JointPeeledModel);
    EXPECT_EQ(blue.at("A").begin()->first,3);
    EXPECT_EQ(blue.at("A").at(20),.25);
    EXPECT_EQ(green.at("A").at(20),f.results.front().second.scores->standard);
    EXPECT_EQ(red.at("A").at(20),f.results.front().second.scores->joint);
#ifdef HAVE_ROOT
    auto sorted=PotentialPlotBuilder(f.model.get()).CreateAverageQScoreToSequenceIDGraphMap(QScoreMode::Standard);
    ASSERT_EQ(sorted.at("A")->GetN(),2);
    EXPECT_EQ(sorted.at("A")->GetPointX(0),3);
    EXPECT_EQ(sorted.at("A")->GetPointX(1),20);
#endif
    f.model->FindAtomPtr(2)->SetSequenceID(20);
    for (const auto mode:{QScoreMode::JointPeeledStandard,QScoreMode::JointPeeledModel})
    {
        const auto paired=CollectResidueQScores(*f.model,mode);
        const auto & first=*f.results.front().second.scores;
        const auto & second=*f.results.back().second.scores;
        const double expected=mode==QScoreMode::JointPeeledStandard ?
            (first.standard+second.standard)/2 : (first.joint+second.joint)/2;
        EXPECT_EQ(paired.at("A").at(20),expected);
    }
    const auto average=CollectResidueQScores(*f.model,QScoreMode::Standard);
    EXPECT_EQ(average.at("A").at(20),.5);
    f.model->FindAtomPtr(2)->SetChainID("B");
    ModelAnalysisData::Of(*f.model).FindAtomLocalEntry(*f.model->FindAtomPtr(2))->ClearPostJointQScore();
    const auto missing=CollectResidueQScores(*f.model,QScoreMode::JointPeeledStandard);
    EXPECT_FALSE(missing.contains("B"));
    EXPECT_EQ(missing.at("A").at(20),f.results.front().second.scores->standard);
#ifdef HAVE_ROOT
    PotentialPlotBuilder builder(f.model.get());
    auto graphs=builder.CreateAverageQScoreToSequenceIDGraphMap(QScoreMode::JointPeeledModel);
    EXPECT_FALSE(graphs.contains("B"));
    EXPECT_EQ(graphs.at("A")->GetPointY(0),f.results.front().second.scores->joint);
#endif
    const auto range=QScoreDisplayRange({-.7,.1,1});
    EXPECT_LE(range.first,-.7);EXPECT_EQ(range.second,1);
    EXPECT_EQ(QScoreDisplayRange({}),std::make_pair(-1.,1.));
    EXPECT_EQ(QScoreMethodLabels.size(),3u);
    EXPECT_NE(std::string(QScoreMethodLabels[2]).find("Joint model"),std::string::npos);
    f.model->SelectAtoms([](const auto &){return false;});
    EXPECT_TRUE(CollectResidueQScores(*f.model,QScoreMode::Standard).empty());
}

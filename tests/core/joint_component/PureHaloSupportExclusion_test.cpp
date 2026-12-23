#include <gtest/gtest.h>
#include <rhbm_gem/data/io/DataRepository.hpp>
#include "support/CommandTestHelpers.hpp"
#include "io/sqlite/SQLiteWrapper.hpp"
#include <boost/json.hpp>
#include <boost/system/system_error.hpp>

#include "core/estimator/gaussian_fit/PreparedLocalGaussianFit.hpp"
#include "core/sampling/MapInterpolation.hpp"
#include "core/estimator/joint_component/ContributorReconstruction.hpp"
#include "core/estimator/GroupingStage.hpp"
#include "core/estimator/joint_component/PostFitPeeling.hpp"
#include "core/estimator/joint_component/OriginalJointGrid.hpp"
#include "support/JointPostprocessingTestHelpers.hpp"
#include "core/estimator/PotentialFittingWorkflow.hpp"
#include "core/estimator/joint_component/Problem.hpp"
#include "core/estimator/joint_component/GaussSeidelBcd.hpp"
#include "core/estimator/joint_component/WidthCalibration.hpp"
#include "core/command/detail/SimulationGeometry.hpp"
#include "data/detail/AtomClassifier.hpp"
#include "data/detail/JointStageAdapter.hpp"
#include "data/io/detail/JointResultJson.hpp"
#include "data/io/detail/StageResultJson.hpp"
#include "core/estimator/joint_component/JointComponentEstimator.hpp"
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisEditor.hpp>
#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/math/GaussianModel3D.hpp>
#include <rhbm_gem/utils/math/ArrayHelper.hpp>

#ifdef HAVE_ROOT
#include "core/painter/detail/PotentialPlotBuilder.hpp"
#include <TF1.h>
#endif

#include <Eigen/QR>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace rhbm_gem;
using namespace rhbm_gem::core;
namespace core=rhbm_gem::core;
namespace postprocessing_test=joint_component_test::postprocessing;

JointProblemInput PureInput()
{
    JointProblemInput input;
    input.atom_ids={"1"};
    input.row_ids={"0","1","2","3","4","5","6","7","8"};
    input.support.resize(1);
    for (std::size_t row=0;row<input.row_ids.size();++row)
    {
        const auto basis=core::joint_component::EvaluateKernel(.04*static_cast<double>(row*row),.65,2.5);
        input.support[0].push_back({row,.04*static_cast<double>(row*row)});
        input.observations.push_back(2.0*basis.gaussian-.2*basis.charge);
    }
    input.selection_domain.emplace();
    input.selection_domain->contributor_policy=std::string(BufferExpansionContributorPolicy);
    input.selection_domain->output_indices={0};
    input.selection_domain->buffer_expansion=JointBufferExpansionProvenance{
        input.observations.size(),input.observations.size(),0,0,0,0};
    return input;
}

JointInitialization TargetInitialization()
{
    JointInitialization initialization;
    initialization.valid=true;
    initialization.tau={.65};
    JointInitializationAtom atom;
    atom.id="1";
    atom.role=rhbm_gem::FittingRole::OutputTarget;
    atom.reason="valid-width";
    atom.used_tau=.65;
    atom.original_tau=.65;
    initialization.atoms.push_back(std::move(atom));
    initialization.reason="valid-widths";
    return initialization;
}

JointAnalysisResult PurePeelingSnapshot(const JointProblem & problem,const ModelObject & model)
{
    (void)model;
    JointAnalysisResult result;
    result.parameterization_contract=std::string(JointBufferExpansionParameterizationContract);
    result.atom_ids=problem.OriginalInput().atom_ids;
    result.row_ids=problem.OriginalInput().row_ids;
    result.fitting_row_ids=problem.Input().row_ids;
    result.fitting_to_original_contributors=problem.FittingToOriginalContributors();
    result.fitting_to_original_rows=problem.FittingToOriginalRows();
    result.selection_domain=problem.OriginalInput().selection_domain;
    result.available_row_mask.assign(result.row_ids.size(),false);
    for (const auto row:problem.FittingToOriginalRows()) result.available_row_mask[row]=true;
    result.runtime_convergence=JointCheckStatus::Passed;
    result.target_runtime_convergence=JointCheckStatus::Passed;
    JointAnalysisComponent component;
    component.id="pure-component";
    component.atoms={0};
    component.rows=problem.FittingToOriginalRows();
    component.runtime_convergence=JointCheckStatus::Passed;
    component.target_runtime_convergence=JointCheckStatus::Passed;
    component.state=JointState{{1.0,0.0},{1.0},{0.0},{0.0},0.0};
    result.components.push_back(component);
    result.assembled_state=component.state;
    result.evidence.push_back({"global-width-calibration",JointCheckStatus::Passed,
        JointEvidenceScope::AssembledGlobal,.65,2.6,"global-initial-stage-q50-k4; qualified-donors=1/1"});
    result.evidence.push_back({"qualified-initial-stage-donor-coverage",JointCheckStatus::Passed,
        JointEvidenceScope::AssembledGlobal,1.0,.95,"output-only-qualified-initial-stage-widths"});
    result.target_evidence=JointTargetEvidence{};
    result.target_evidence->original_rows=result.row_ids.size();
    result.target_evidence->point_atoms.push_back({0,JointCheckStatus::Passed,JointCheckStatus::Passed,
        "Adequate","Available",{},"test-qualified-point"});
    return result;
}

struct MapFixture
{
    ModelObject model;
    MapObject map;
};

MapFixture BoundaryFixture()
{
    auto target=std::make_unique<AtomObject>();
    target->SetSerialID(1);
    target->SetElement(Element::CARBON);
    target->SetPosition(0,0,0);
    auto halo=std::make_unique<AtomObject>();
    halo->SetSerialID(2);
    halo->SetElement(Element::CARBON);
    halo->SetPosition(5,0,0);
    std::vector<std::unique_ptr<AtomObject>> atoms;
    atoms.push_back(std::move(target));
    atoms.push_back(std::move(halo));
    ModelObject model(std::move(atoms));
    model.SelectAtoms([](const auto & atom){return atom.GetSerialID()==1;});
    auto values=std::make_unique<double[]>(11);
    for (std::size_t row=0;row<11;++row) values[row]=static_cast<double>(row+1);
    MapObject map({11,1,1},{.5,.5,.5},{-2.5,0,0},std::move(values));
    return {std::move(model),std::move(map)};
}

MapFixture MultipleHaloBoundaryFixture()
{
    std::vector<std::unique_ptr<AtomObject>> atoms;
    const auto add_atom=[&](int serial,double x) {
        auto atom=std::make_unique<AtomObject>();
        atom->SetSerialID(serial);
        atom->SetElement(Element::CARBON);
        atom->SetPosition(x,0,0);
        atoms.push_back(std::move(atom));
    };
    add_atom(30,0.0);
    add_atom(10,4.5);
    add_atom(20,5.0);
    add_atom(40,20.0);
    ModelObject model(std::move(atoms));
    model.SelectAtoms([](const auto & atom){return atom.GetSerialID()==30;});
    auto values=std::make_unique<double[]>(11);
    for(std::size_t row=0;row<11;++row) values[row]=static_cast<double>(row+1);
    MapObject map({11,1,1},{.5,.5,.5},{-2.5,0,0},std::move(values));
    return {std::move(model),std::move(map)};
}

MapFixture WorkflowFixture(bool qualified_donors=false,bool coupled_targets=false)
{
    std::vector<std::unique_ptr<AtomObject>> atoms;
    const auto add_atom=[&](int serial,const std::array<double,3> & position,int component,int atom_key,
        const char * atom_id) {
        auto atom=std::make_unique<AtomObject>();
        atom->SetSerialID(serial);
        atom->SetElement(Element::CARBON);
        atom->SetComponentKey(static_cast<ComponentKey>(component));
        atom->SetAtomKey(static_cast<AtomKey>(atom_key));
        atom->SetChainID("A");
        atom->SetComponentID("ALA");
        atom->SetAtomID(atom_id);
        atom->SetPosition(position);
        atoms.push_back(std::move(atom));
    };
    struct Profile
    {
        std::array<double,3> position;
        double amplitude,width,charge;
    };
    std::vector<Profile> profiles{
        {{0,0,0},2.0,.65,-.2},{{4.5,0,0},.4,.8,.1},{{4.8,0,0},.3,.9,-.1}};
    if(coupled_targets) profiles[0]={{0,0,0},2.0,.5,.2};
    add_atom(1,profiles[0].position,1,7,"CA");
    add_atom(2,profiles[1].position,1,7,"CB");
    add_atom(3,profiles[2].position,3,8,"CG");
    if(qualified_donors)
    {
        std::vector<std::array<double,3>> candidates;
        for(double x:{-6.,0.,6.}) for(double y:{-6.,0.,6.}) for(double z:{-6.,0.,6.})
        {
            const std::array<double,3> position{x,y,z};
            if(position==std::array<double,3>{0,0,0} || position==std::array<double,3>{6,0,0}) continue;
            candidates.push_back(position);
        }
        for(std::size_t donor=0;donor<19;++donor)
        {
            profiles.push_back({candidates[donor],2.0,.65,-.2});
            add_atom(static_cast<int>(4+donor),candidates[donor],10+static_cast<int>(donor),
                100+static_cast<int>(donor),"CA");
        }
    }
    if(coupled_targets)
    {
        profiles.push_back({{1,0,0},2.0,.5,.2});
        add_atom(23,profiles.back().position,23,123,"CA");
    }
    ModelObject model(std::move(atoms));
    model.SelectAtoms([qualified_donors](const auto & atom) {
        return atom.GetSerialID()==1 || (qualified_donors && atom.GetSerialID()>=4);
    });

    const std::array<int,3> dimensions=qualified_donors ? std::array<int,3>{61,61,61} :
        std::array<int,3>{45,45,45};
    constexpr std::array<double,3> spacing{.3,.3,.3};
    const std::array<double,3> origin=qualified_donors ? std::array<double,3>{-9.,-9.,-9.} :
        std::array<double,3>{-6.6,-6.6,-6.6};
    auto values=std::make_unique<double[]>(static_cast<std::size_t>(dimensions[0])*
        static_cast<std::size_t>(dimensions[1])*static_cast<std::size_t>(dimensions[2]));
    for (int z=0;z<dimensions[2];++z) for (int y=0;y<dimensions[1];++y) for (int x=0;x<dimensions[0];++x)
    {
        const auto position=core::simulation::GridPosition({x,y,z},spacing,origin);
        double value{};
        for (const auto & profile:profiles)
        {
            const auto square=core::simulation::SupportSquare(position,profile.position);
            if (square>6.25) continue;
            const auto basis=core::joint_component::EvaluateKernel(square,profile.width,2.5);
            value+=profile.amplitude*basis.gaussian+profile.charge*basis.charge;
        }
        const auto index=static_cast<std::size_t>(x)+static_cast<std::size_t>(dimensions[0]) *
            (static_cast<std::size_t>(y)+static_cast<std::size_t>(dimensions[1])*static_cast<std::size_t>(z));
        values[index]=value;
    }
    MapObject map(dimensions,spacing,origin,std::move(values));
    return {std::move(model),std::move(map)};
}

MapFixture MultiTargetHaloWorkflowFixture()
{
    std::vector<std::unique_ptr<AtomObject>> atoms;
    const auto add_atom=[&](int serial,double x,int component,int atom_key,
        const char * atom_id) {
        auto atom=std::make_unique<AtomObject>();
        atom->SetSerialID(serial);
        atom->SetElement(Element::CARBON);
        atom->SetComponentKey(static_cast<ComponentKey>(component));
        atom->SetAtomKey(static_cast<AtomKey>(atom_key));
        atom->SetChainID("A");
        atom->SetComponentID("ALA");
        atom->SetAtomID(atom_id);
        atom->SetPosition(x,0,0);
        atoms.push_back(std::move(atom));
    };
    add_atom(1,0.0,1,7,"CA");
    add_atom(2,3.5,1,7,"C");
    add_atom(3,7.0,1,7,"N");
    add_atom(4,10.0,1,7,"O");
    add_atom(5,-4.5,3,8,"CB");
    ModelObject model(std::move(atoms));
    model.SelectAtoms([](const auto & atom){return atom.GetSerialID()<=3;});

    constexpr std::array<int,3> dimensions{70,25,25};
    constexpr std::array<double,3> spacing{.3,.3,.3};
    constexpr std::array<double,3> origin{-7.5,-3.75,-3.75};
    const std::array<std::array<double,3>,5> positions{{
        {0,0,0},{3.5,0,0},{7.0,0,0},{10.0,0,0},{-4.5,0,0}}};
    const std::array<double,5> amplitudes{{2.0,1.6,1.2,.5,.3}};
    const std::array<double,5> widths{{.65,.75,.85,.8,1.0}};
    const std::array<double,5> charges{{-.2,.15,-.1,.3,-.25}};
    auto values=std::make_unique<double[]>(static_cast<std::size_t>(dimensions[0])*dimensions[1]*dimensions[2]);
    for (int z=0;z<dimensions[2];++z) for (int y=0;y<dimensions[1];++y) for (int x=0;x<dimensions[0];++x)
    {
        const auto position=core::simulation::GridPosition({x,y,z},spacing,origin);
        double value{};
        for (std::size_t atom=0;atom<positions.size();++atom)
        {
            const auto square=core::simulation::SupportSquare(position,positions[atom]);
            if (square>6.25) continue;
            const auto basis=core::joint_component::EvaluateKernel(square,widths[atom],2.5);
            value+=amplitudes[atom]*basis.gaussian+charges[atom]*basis.charge;
        }
        const auto index=static_cast<std::size_t>(x)+static_cast<std::size_t>(dimensions[0]) *
            (static_cast<std::size_t>(y)+static_cast<std::size_t>(dimensions[1])*static_cast<std::size_t>(z));
        values[index]=value;
    }
    MapObject map(dimensions,spacing,origin,std::move(values));
    return {std::move(model),std::move(map)};
}

MapFixture ReconstructionOnlyFixture()
{
    constexpr std::array<double,3> target_position{0.0,0.0,0.0};
    constexpr std::array<double,3> other_target_position{-4.5,-4.5,-4.5};
    constexpr std::array<std::array<double,3>,2> halo_positions{{
        {4.72,1.18,1.18},{4.72,-1.18,1.18}}};
    const GaussianModel3D point{2.0,.65,-.2};
    const GaussianModel3D other_target_point{10.0,1.1,.4};
    std::vector<std::unique_ptr<AtomObject>> atoms;
    const auto add_atom=[&](int serial,const std::array<double,3> & position,
        ComponentKey component,AtomKey atom_key) {
        auto atom=std::make_unique<AtomObject>();
        atom->SetSerialID(serial);
        atom->SetElement(Element::CARBON);
        atom->SetComponentKey(component);
        atom->SetAtomKey(atom_key);
        atom->SetChainID("A");
        atom->SetComponentID("ALA");
        atom->SetAtomID("CA");
        atom->SetPosition(position);
        atoms.push_back(std::move(atom));
    };
    add_atom(1,target_position,static_cast<ComponentKey>(1),static_cast<AtomKey>(7));
    add_atom(2,halo_positions[0],static_cast<ComponentKey>(1),static_cast<AtomKey>(7));
    add_atom(3,halo_positions[1],static_cast<ComponentKey>(1),static_cast<AtomKey>(7));
    add_atom(4,other_target_position,static_cast<ComponentKey>(2),static_cast<AtomKey>(9));
    ModelObject model(std::move(atoms));
    model.SelectAtoms([](const auto & atom){return atom.GetSerialID()==1 || atom.GetSerialID()==4;});

    constexpr std::array<int,3> dimensions{45,45,45};
    constexpr std::array<double,3> spacing{.3,.3,.3};
    constexpr std::array<double,3> origin{-6.6,-6.6,-6.6};
    auto values=std::make_unique<double[]>(static_cast<std::size_t>(dimensions[0])*dimensions[1]*dimensions[2]);
    for (int z=0;z<dimensions[2];++z) for (int y=0;y<dimensions[1];++y) for (int x=0;x<dimensions[0];++x)
    {
        const auto position=core::simulation::GridPosition({x,y,z},spacing,origin);
        double value{};
        const auto add_profile=[&](const auto & center,const GaussianModel3D & profile) {
            const double square=core::simulation::SupportSquare(position,center);
            if (square>6.25) return;
            const auto basis=core::joint_component::EvaluateKernel(square,profile.GetWidth(),2.5);
            value+=profile.GetAmplitude()*basis.gaussian+profile.GetOffset()*basis.charge;
        };
        add_profile(target_position,point);
        for (const auto & halo:halo_positions) add_profile(halo,point);
        add_profile(other_target_position,other_target_point);
        const auto index=static_cast<std::size_t>(x)+static_cast<std::size_t>(dimensions[0]) *
            (static_cast<std::size_t>(y)+static_cast<std::size_t>(dimensions[1])*static_cast<std::size_t>(z));
        values[index]=value;
    }
    MapObject map(dimensions,spacing,origin,std::move(values));
    return {std::move(model),std::move(map)};
}

JointAnalysisResult QualifiedReconstructionSnapshot(const JointProblem & problem,const ModelObject & model)
{
    auto result=PurePeelingSnapshot(problem,model);
    result.contributor_reconstruction.reset();
    result.initialization=TargetInitialization();
    result.search_completed=true;
    const auto targets=problem.OriginalInput().selection_domain->output_indices;
    result.components.front().atoms={targets.front()};
    result.components.front().state->ac={2.0,-.2};
    result.components.front().state->tau={.65};
    result.components.front().state->log_tau={std::log(.65)};
    result.components.front().search_completed=true;
    result.components.front().stop_reason="converged";
    result.assembled_state=result.components.front().state;
    result.objective=0.0;
    if (targets.size()>1)
    {
        JointAnalysisComponent component;
        component.id="second-target-component";
        component.atoms={targets[1]};
        component.rows=problem.FittingToOriginalRows();
        component.runtime_convergence=JointCheckStatus::Passed;
        component.target_runtime_convergence=JointCheckStatus::Passed;
        component.search_completed=true;
        component.stop_reason="converged";
        component.state=JointState{{10.0,.4},{1.1},{std::log(1.1)},{0.0},0.0};
        result.components.push_back(std::move(component));
    }
    result.target_evidence.emplace();
    result.target_evidence->contract=std::string(JointTargetPointValidationContractVersion);
    result.target_evidence->original_rows=problem.OriginalInput().row_ids.size();
    result.target_evidence->point_atoms.clear();
    for (const auto target:targets)
    {
        JointAtomPointValidation point;
        point.atom=target;
        point.component_convergence=JointCheckStatus::Passed;
        point.parameter_validity=JointCheckStatus::Passed;
        point.local_conditioning="Adequate";
        point.point_quality="NotAssessed";
        point.reason="test-qualified-point";
        result.target_evidence->point_atoms.push_back(std::move(point));
    }
    auto medians=core::detail::BuildContributorReconstruction(
        model,problem,result,"reconstruction-only-run");
    if (problem.OriginalInput().atom_ids.size()>targets.size())
        result.contributor_reconstruction=medians.TakeSnapshot();
    return result;
}

;


double ReferenceContribution(double square,const GaussianModel3D & point,bool charge_only=false)
{
    if (square>6.25) return 0.0;
    const double tau=point.GetWidth();
    const double r=std::sqrt(square);
    const double charge=r<1e-5 ? std::sqrt(2.0/std::acos(-1.0))/tau : std::erf(r/(std::sqrt(2.0)*tau))/r;
    const double gaussian=std::pow(2.0*std::acos(-1.0)*tau*tau,-1.5)*std::exp(-square/(2.0*tau*tau));
    return point.GetOffset()*charge+(charge_only ? 0.0 : point.GetAmplitude()*gaussian);
}
}


TEST(PureHaloSupportExclusionTest, ExcludesExactBoundarySupportAndPreservesOriginalDomain)
{
    auto fixture=BoundaryFixture();
    const auto problem=BuildJointProblem(fixture.map,fixture.model);
    const auto & fitting=problem.Input();
    const auto & original=problem.OriginalInput();
    ASSERT_TRUE(fitting.selection_domain);
    EXPECT_EQ(fitting.selection_domain->contributor_policy,BufferExpansionContributorPolicy);
    EXPECT_EQ(original.row_ids.size(),11u);
    EXPECT_EQ(fitting.row_ids.size(),10u);
    EXPECT_EQ(fitting.row_ids.back(),"9");
    EXPECT_EQ(original.row_ids.back(),"10");
    EXPECT_EQ(problem.FittingToOriginalRows(),(std::vector<std::size_t>{0,1,2,3,4,5,6,7,8,9}));
    EXPECT_EQ(problem.FittingToOriginalContributors(),(std::vector<std::size_t>{0}));
    ASSERT_TRUE(original.selection_domain->buffer_expansion);
    const auto & provenance=*original.selection_domain->buffer_expansion;
    EXPECT_EQ(provenance.original_rows,11u);
    EXPECT_EQ(provenance.fit_rows,10u);
    EXPECT_EQ(provenance.excluded_rows,1u);
    EXPECT_EQ(provenance.non_output_candidates,1u);
    EXPECT_EQ(provenance.external_halos,1u);
    EXPECT_EQ(provenance.zero_support_halos,0u);
    double norm{};
    for (const double value:original.observations) norm+=value*value;
    EXPECT_DOUBLE_EQ(problem.ObservationScale(),std::max(1.0,std::sqrt(norm)));
    for (const auto & support:fitting.support)
        for (const auto & entry:support) EXPECT_LT(entry.row,fitting.row_ids.size());
}

TEST(PureHaloSupportExclusionTest, BuildsFromSharedGeometryWithOverlappingHaloRowsAndStableMappings)
{
    auto fixture=MultipleHaloBoundaryFixture();
    const auto problem=BuildJointProblem(fixture.map,fixture.model);
    const auto & original=problem.OriginalInput();
    const auto & fitting=problem.Input();
    ASSERT_TRUE(original.selection_domain);
    EXPECT_EQ(original.selection_domain->contributor_policy,BufferExpansionContributorPolicy);
    EXPECT_EQ(original.atom_ids,(std::vector<std::string>{"10","20","30"}));
    EXPECT_EQ(original.selection_domain->output_indices,(std::vector<std::size_t>{2}));
    EXPECT_EQ(fitting.atom_ids,(std::vector<std::string>{"30"}));
    EXPECT_EQ(fitting.row_ids,(std::vector<std::string>{"0","1","2","3","4","5","6","7","8"}));
    EXPECT_EQ(problem.FittingToOriginalContributors(),(std::vector<std::size_t>{2}));
    EXPECT_EQ(problem.FittingToOriginalRows(),(std::vector<std::size_t>{0,1,2,3,4,5,6,7,8}));
    ASSERT_TRUE(original.selection_domain->buffer_expansion);
    const auto & provenance=*original.selection_domain->buffer_expansion;
    EXPECT_EQ(provenance.original_rows,11u);
    EXPECT_EQ(provenance.fit_rows,9u);
    EXPECT_EQ(provenance.excluded_rows,2u);
    EXPECT_EQ(provenance.non_output_candidates,3u);
    EXPECT_EQ(provenance.external_halos,2u);
    EXPECT_EQ(provenance.zero_support_halos,1u);
    EXPECT_EQ(original.support[0].size(),2u);
    EXPECT_EQ(original.support[1].size(),1u);
    EXPECT_EQ(original.support[0][1].row,10u);
    EXPECT_EQ(original.support[1][0].row,10u);
    EXPECT_EQ(fitting.support[0].size(),9u);
    EXPECT_DOUBLE_EQ(problem.ObservationScale(),std::sqrt(506.0));
}

TEST(PureHaloSupportExclusionTest, NoHaloKeepsTheWholeSelectedObservationClosure)
{
    auto fixture=BoundaryFixture();
    fixture.model.SelectAllAtoms();
    const auto problem=BuildJointProblem(fixture.map,fixture.model);
    ASSERT_TRUE(problem.OriginalInput().selection_domain);
    const auto & provenance=*problem.OriginalInput().selection_domain->buffer_expansion;
    EXPECT_EQ(provenance.non_output_candidates,0u);
    EXPECT_EQ(provenance.external_halos,0u);
    EXPECT_EQ(provenance.zero_support_halos,0u);
    EXPECT_EQ(problem.Input().row_ids,problem.OriginalInput().row_ids);
    EXPECT_EQ(problem.FittingToOriginalRows(),(std::vector<std::size_t>{0,1,2,3,4,5,6,7,8,9,10}));
}

TEST(PureHaloSupportExclusionTest, RejectsEmptyFitAndTargetWithoutRetainedSupport)
{
    auto empty=MultipleHaloBoundaryFixture();
    empty.model.FindAtomPtr(10)->SetPosition(0,0,0);
    empty.model.FindAtomPtr(20)->SetPosition(0,0,0);
    EXPECT_THROW(BuildJointProblem(empty.map,empty.model),std::invalid_argument);

    auto target_lost=MultiTargetHaloWorkflowFixture();
    target_lost.model.FindAtomPtr(5)->SetPosition(0,0,0);
    target_lost.model.FindAtomPtr(4)->SetPosition(0,0,0);
    EXPECT_THROW(BuildJointProblem(target_lost.map,target_lost.model),std::invalid_argument);
}

TEST(PureHaloSupportExclusionTest, ProductionInitializedEntryRejectsUnavailableCalibrationWithoutFallback)
{
    const JointProblem problem(PureInput());
    const auto fit=FitJointComponentsInitialized(problem,TargetInitialization());
    EXPECT_FALSE(fit.assembled_state);
    EXPECT_FALSE(fit.search_completed);
    EXPECT_NE(fit.RuntimeConvergence(),JointCheckStatus::Passed);
    EXPECT_TRUE(fit.available_row_mask==std::vector<bool>(problem.Input().row_ids.size(),false));
    const auto calibration=std::find_if(fit.evidence.begin(),fit.evidence.end(),[](const auto & check) {
        return check.name=="global-width-calibration";
    });
    ASSERT_NE(calibration,fit.evidence.end());
    EXPECT_EQ(calibration->status,JointCheckStatus::Unavailable);
    EXPECT_EQ(calibration->reason,"calibration-unavailable:no-qualified-initial-stage-target-widths");
    EXPECT_TRUE(std::none_of(fit.evidence.begin(),fit.evidence.end(),[](const auto & check) {
        return check.name=="active-set-lm-subproblems";
    }));
    const auto saved=core::CaptureJointAnalysisResult(fit);
    const auto decoded=joint_result_io::Decode(joint_result_io::Encode(saved));
    ASSERT_TRUE(decoded.metadata.solver);
    EXPECT_EQ(decoded.metadata.solver->search_method,"gauss-seidel-bcd");
    EXPECT_EQ(decoded.metadata.solver->contract_version,"joint-solver-provenance-v6");
    EXPECT_EQ(decoded.metadata.solver->bcd_policy_version,"gauss-seidel-bcd-production-v3");
    EXPECT_FALSE(IsQualifiedJointAnalysisResult(decoded));
    const auto saved_calibration=std::find_if(decoded.evidence.begin(),decoded.evidence.end(),[](const auto & check) {
        return check.name=="global-width-calibration";
    });
    ASSERT_NE(saved_calibration,decoded.evidence.end());
    EXPECT_EQ(saved_calibration->status,JointCheckStatus::Unavailable);
}

TEST(PureHaloSupportExclusionTest, PeelingUsesOriginalRowsAndReconstructedHalo)
{
    auto fixture=BoundaryFixture();
    const auto problem=BuildJointProblem(fixture.map,fixture.model);
    auto snapshot=QualifiedReconstructionSnapshot(problem,fixture.model);
    fixture.model.EditAnalysis().ApplyJointStageEstimates(
        data_internal::BuildJointStageEstimates(snapshot, "reconstruction-only-run"));
    const SamplingPointList points{{2.5,{2.5,0,0},true}};
    fixture.model.EditAnalysis().SetAtomLocalSamplingEntries(*fixture.model.FindAtomPtr(1),
        core::detail::BuildInterpolatedSamplingEntries(fixture.map,points));
    const auto context=postprocessing_test::MakeJointPostprocessingContext(
        fixture.map,fixture.model,problem,snapshot);
    const auto peelings=postprocessing_test::BuildPostFitPeelingSamples(context, std::vector<std::size_t>{0});
    ASSERT_TRUE(peelings.contains(1));
    ASSERT_FALSE(peelings.at(1).samples.empty());
    EXPECT_TRUE(peelings.at(1).samples.front().response);
    EXPECT_TRUE(peelings.at(1).samples.front().reason.empty());
    const auto prepared=context.BuildPostJointLocalSamples(1,peelings.at(1));
    ASSERT_EQ(prepared.samples.size(),peelings.at(1).samples.size());
    EXPECT_TRUE(prepared.samples.front().fixed_charge_response);
    EXPECT_TRUE(prepared.samples.front().gaussian_response);
}

TEST(PureHaloSupportExclusionTest, GridPeelingAndOwnChargeMatchIndependentDirectReference)
{
    auto fixture=ReconstructionOnlyFixture();
    const auto problem=BuildJointProblem(fixture.map,fixture.model);
    ASSERT_EQ(problem.OriginalInput().atom_ids,(std::vector<std::string>{"1","4"}));
    auto snapshot=QualifiedReconstructionSnapshot(problem,fixture.model);
    fixture.model.EditAnalysis().ApplyJointStageEstimates(
        data_internal::BuildJointStageEstimates(snapshot, "reconstruction-only-run"));
    const std::array<double,3> other_target_position{-4.5,-4.5,-4.5};
    const std::array<std::array<double,3>,2> halo_positions{{
        {4.72,1.18,1.18},{4.72,-1.18,1.18}}};
    const GaussianModel3D point{2.0,.65,-.2};
    const GaussianModel3D other_target_point{10.0,1.1,.4};
    const GaussianModel3D reconstructed_halo{6.0,.875,.1};
    const SamplingPointList points{
        {1.6,{1.6,0.0,0.0},true},
        {1.9,{1.9,0.0,0.0},true}};
    const auto raw=core::detail::BuildInterpolatedSamplingEntries(fixture.map,points);
    fixture.model.EditAnalysis().SetAtomLocalSamplingEntries(*fixture.model.FindAtomPtr(1),raw);

    core::detail::JointPostprocessingMetrics metrics;
    const auto context=postprocessing_test::MakeJointPostprocessingContext(
        fixture.map,fixture.model,problem,snapshot,&metrics);
    const auto peelings=postprocessing_test::BuildPostFitPeelingSamples(context, std::vector<std::size_t>{0});
    const auto & peeling=peelings.at(1);
    ASSERT_FALSE(peeling.samples.empty());
    for (const auto & sample:peeling.samples)
    {
        const auto & observation=sample.observation;
        ASSERT_TRUE(sample.response) << sample.reason;
        double neighbor_prediction=ReferenceContribution(core::simulation::SupportSquare(
            observation.position,other_target_position),other_target_point);
        for(const auto & center:halo_positions)
            neighbor_prediction+=ReferenceContribution(core::simulation::SupportSquare(
                observation.position,center),reconstructed_halo);
        EXPECT_NEAR(*sample.response,observation.map_value-neighbor_prediction,1e-12);
    }
    EXPECT_EQ(metrics.available_peeling_sample_count,peeling.samples.size());
    const auto local=context.BuildPostJointLocalSamples(1,peeling);
    ASSERT_EQ(local.samples.size(),peeling.samples.size());
    for(std::size_t i=0;i<local.samples.size();++i)
    {
        const auto & sample=local.samples[i];
        ASSERT_TRUE(sample.fixed_charge_response); ASSERT_TRUE(sample.gaussian_response);
        const double charge=ReferenceContribution(sample.squared_distance,point,true);
        EXPECT_NEAR(*sample.fixed_charge_response,charge,1e-12);
        EXPECT_NEAR(*sample.gaussian_response,*peeling.samples[i].response-charge,1e-12);
    }
}

TEST(PureHaloSupportExclusionTest, PeelingIsInvariantToExtraContributorChemicalLabels)
{
    const auto peel_sample=[](MapFixture & fixture) {
        const auto problem=BuildJointProblem(fixture.map,fixture.model);
        auto snapshot=QualifiedReconstructionSnapshot(problem,fixture.model);
        fixture.model.EditAnalysis().ApplyJointStageEstimates(
            data_internal::BuildJointStageEstimates(snapshot, "reconstruction-only-run"));
        const SamplingPointList points{{1.5,{1.5,0.0,0.0},true},{2.8,{2.8,0.0,0.0},true}};
        fixture.model.EditAnalysis().SetAtomLocalSamplingEntries(*fixture.model.FindAtomPtr(1),
            core::detail::BuildInterpolatedSamplingEntries(fixture.map,points));
        const auto context=postprocessing_test::MakeJointPostprocessingContext(
            fixture.map,fixture.model,problem,snapshot);
        const auto peeling=postprocessing_test::BuildPostFitPeelingSamples(context, std::vector<std::size_t>{0}).at(1);
        fixture.model.EditAnalysis().ApplyPostFitPeelingsBatch({{1,peeling}});
        return context.BuildPostJointLocalSamples(1,peeling);
    };
    auto baseline=ReconstructionOnlyFixture();
    auto relabeled=ReconstructionOnlyFixture();
    for (const int id:{2,3})
    {
        relabeled.model.FindAtomPtr(id)->SetComponentKey(2);
        relabeled.model.FindAtomPtr(id)->SetAtomKey(9);
        relabeled.model.FindAtomPtr(id)->SetElement(Element::OXYGEN);
        relabeled.model.FindAtomPtr(id)->SetComponentID("GLY");
        relabeled.model.FindAtomPtr(id)->SetResidue(Residue::GLY);
        relabeled.model.FindAtomPtr(id)->SetSpot(Spot::O);
    }

    const auto original=peel_sample(baseline);
    const auto changed=peel_sample(relabeled);
    const auto & peeling=AtomLocalPotentialView::For(*baseline.model.FindAtomPtr(1)).GetPostFitPeeling();
    ASSERT_TRUE(peeling);
    postprocessing_test::ExpectSameGridPeeling(*peeling,AtomLocalPotentialView::For(*relabeled.model.FindAtomPtr(1)));
    ASSERT_EQ(original.samples.size(),peeling->samples.size());
    ASSERT_EQ(original.samples.size(),changed.samples.size());
    for (std::size_t sample=0;sample<original.samples.size();++sample)
    {
        const auto & left=original.samples[sample];
        const auto & right=changed.samples[sample];
        EXPECT_DOUBLE_EQ(left.map_value,right.map_value);
        EXPECT_EQ(left.peeled_response.has_value(),right.peeled_response.has_value());
        if (left.peeled_response) EXPECT_DOUBLE_EQ(*left.peeled_response,*right.peeled_response);
        EXPECT_EQ(left.fixed_charge_response.has_value(),right.fixed_charge_response.has_value());
        if (left.fixed_charge_response)
            EXPECT_DOUBLE_EQ(*left.fixed_charge_response,*right.fixed_charge_response);
        EXPECT_EQ(left.gaussian_response.has_value(),right.gaussian_response.has_value());
        if (left.gaussian_response) EXPECT_DOUBLE_EQ(*left.gaussian_response,*right.gaussian_response);
        EXPECT_EQ(left.reason,right.reason);
    }
}

TEST(PureHaloSupportExclusionTest, RejectsReconstructionMedianFromDifferentJointEndpoint)
{
    auto fixture=BoundaryFixture();
    const auto problem=BuildJointProblem(fixture.map,fixture.model);
    auto snapshot=QualifiedReconstructionSnapshot(problem,fixture.model);
    snapshot.contributor_reconstruction=core::detail::BuildContributorReconstruction(
        fixture.model,problem,snapshot,"reconstruction-only-run").TakeSnapshot();
    ASSERT_FALSE(snapshot.contributor_reconstruction->replacements.empty());
    snapshot.contributor_reconstruction->replacements.front().amplitude+=1.0;
    fixture.model.EditAnalysis().ApplyJointStageEstimates(
        data_internal::BuildJointStageEstimates(snapshot, "reconstruction-only-run"));
    const auto context=postprocessing_test::MakeJointPostprocessingContext(
        fixture.map,fixture.model,problem,snapshot);
    EXPECT_THROW(postprocessing_test::BuildPostFitPeelingSamples(context, std::vector<std::size_t>{0}),std::invalid_argument);
}

TEST(PureHaloSupportExclusionTest, HaloSnapshotTransferKeepsDonorWorkspaceAlive)
{
    auto fixture=ReconstructionOnlyFixture();
    const auto problem=BuildJointProblem(fixture.map,fixture.model);
    const auto source=QualifiedReconstructionSnapshot(problem,fixture.model);
    auto build=core::detail::BuildContributorReconstruction(
        fixture.model,problem,source,"reconstruction-only-run");
    ASSERT_TRUE(build.snapshot);
    const auto expected=*build.snapshot;
    const auto donor_count=build.donor_index->Donors().size();

    const auto transferred=build.TakeSnapshot();

    EXPECT_EQ(transferred,expected);
    EXPECT_FALSE(build.snapshot);
    EXPECT_EQ(build.donor_index->Donors().size(),donor_count);
}

TEST(PureHaloSupportExclusionTest, PersistsVersionedDualDomainAndMedianProvenance)
{
    auto fixture=BoundaryFixture();
    const auto problem=BuildJointProblem(fixture.map,fixture.model);
    auto snapshot=PurePeelingSnapshot(problem,fixture.model);
    snapshot.initialization=TargetInitialization();
    snapshot.search_completed=true;
    snapshot.objective=0.0;
    snapshot.components.front().search_completed=true;
    snapshot.metadata.solver=JointSolverProvenance{};
    auto & solver=*snapshot.metadata.solver;
    solver.search_method="gauss-seidel-bcd";
    solver.contract_version=std::string(JointSolverProvenanceContractVersion);
    solver.sparse_backend="EIGEN";
    solver.bcd_core_atoms=12;
    solver.bcd_policy_version=std::string(BcdPolicyContractVersion);
    solver.bcd_maximum_sweeps=1000;
    solver.bcd_order="forward";
    solver.bcd_local_search=std::string(BcdBoundedLocalSearchName);
    snapshot.contributor_reconstruction=core::detail::BuildContributorReconstruction(
        fixture.model,problem,snapshot,"pure-peeling-run").TakeSnapshot();
    const auto encoded=joint_result_io::Encode(snapshot);
    EXPECT_EQ(boost::json::parse(encoded).at("schema_version").as_int64(),29);
    const auto encoded_root=boost::json::parse(encoded).as_object();
    const auto & median_json=encoded_root.at("contributor_reconstruction").as_object();
    EXPECT_EQ(median_json.at("neighbor_count").as_int64(),4);
    EXPECT_EQ(median_json.at("donor_policy").as_string(),ContributorReconstructionDonorPolicy);
    const auto & halo_json=median_json.at("replacements").as_array().front().as_object();
    EXPECT_FALSE(halo_json.contains("group_key"));
    EXPECT_TRUE(halo_json.contains("donor_atom_ids"));
    const auto decoded=joint_result_io::Decode(encoded);
    EXPECT_EQ(decoded.parameterization_contract,JointBufferExpansionParameterizationContract);
    EXPECT_EQ(decoded.fitting_to_original_contributors,problem.FittingToOriginalContributors());
    ASSERT_TRUE(decoded.contributor_reconstruction);
    EXPECT_EQ(decoded.contributor_reconstruction->replacements,snapshot.contributor_reconstruction->replacements);
}

TEST(PureHaloSupportExclusionTest, RunsFullPureWorkflowWithGeometryLocalHaloSources)
{
    auto fixture=WorkflowFixture(true);
    FitOptions options;
    options.quiet_mode=true;
    options.thread_size=1;
    core::detail::JointPostprocessingMetrics metrics;
    ASSERT_NO_THROW(core::detail::RunPotentialFittingWorkflowForSelection(
        fixture.map,fixture.model,options,&metrics));
    const auto result=fixture.model.GetAnalysisView().GetJointResult();
    ASSERT_TRUE(result);
    EXPECT_EQ(result->parameterization_contract,JointBufferExpansionParameterizationContract);
    ASSERT_TRUE(result->selection_domain);
    EXPECT_EQ(result->selection_domain->output_indices.size(),20u);
    EXPECT_TRUE(IsQualifiedJointAnalysisResult(*result));
    const auto calibration=std::find_if(result->evidence.begin(),result->evidence.end(),[](const auto & item) {
        return item.name=="global-width-calibration";
    });
    ASSERT_NE(calibration,result->evidence.end());
    EXPECT_EQ(calibration->status,JointCheckStatus::Passed);
    EXPECT_NE(calibration->reason.find("qualified-donors=20/20"),std::string::npos);
    const auto donor_coverage=std::find_if(result->evidence.begin(),result->evidence.end(),[](const auto & item) {
        return item.name=="qualified-initial-stage-donor-coverage";
    });
    ASSERT_NE(donor_coverage,result->evidence.end());
    ASSERT_TRUE(donor_coverage->value && donor_coverage->threshold);
    EXPECT_GE(*donor_coverage->value,*donor_coverage->threshold);
    ASSERT_TRUE(result->contributor_reconstruction);
    EXPECT_EQ(result->contributor_reconstruction->replacements.size(),2u);
    EXPECT_EQ(result->contributor_reconstruction->qualified_donor_count,20u);
    EXPECT_EQ(std::count_if(result->contributor_reconstruction->replacements.begin(),
        result->contributor_reconstruction->replacements.end(),
        [](const auto & record){return record.role==FittingRole::ExternalHalo;}),2);
    EXPECT_FALSE(HasUnavailableJointContributorReconstruction(*result));
    for (const auto & halo_result:result->contributor_reconstruction->replacements)
    {
        EXPECT_EQ(halo_result.source,ReconstructionSource::GeometryLocalFittingMedian);
        EXPECT_EQ(halo_result.donor_count,4u);
        EXPECT_EQ(halo_result.donor_atom_ids,(std::vector<std::string>{"1","22","14","16"}));
    }
    const auto target=AtomLocalPotentialView::For(*fixture.model.FindAtomPtr(1));
    ASSERT_TRUE(target.GetPostFitPeeling());
    auto archive=*result;
    archive.original_observations.clear();
    archive.metadata.grid_size=fixture.map.GetGridSize();
    archive.metadata.origin=fixture.map.GetOrigin();
    archive.metadata.grid_spacing=fixture.map.GetGridSpacing();
    archive.metadata.geometry_sha256.clear();
    const auto legacy=core::detail::OriginalJointGrid(archive,&fixture.model).Collect(
        fixture.model.FindAtomPtr(1)->GetPosition());
    ASSERT_EQ(legacy.size(),target.GetPostFitPeeling()->samples.size());
    for (const auto & sample:legacy)
        EXPECT_EQ(sample.map_value,result->original_observations.at(sample.original_row_index));
    archive.metadata.geometry_sha256=std::string(64,'a');
    EXPECT_THROW(core::detail::OriginalJointGrid(archive,&fixture.model),std::invalid_argument);
    EXPECT_TRUE(target.GetPostJointLocalResult());
    EXPECT_EQ(target.GetJointStageEstimate().source.role,FittingRole::OutputTarget);
    const auto halo=AtomLocalPotentialView::For(*fixture.model.FindAtomPtr(2));
    EXPECT_EQ(halo.GetJointStageEstimate().source.role,FittingRole::ExternalHalo);
    EXPECT_FALSE(halo.GetJointStageEstimate().point);

    boost::json::array local_evidence;
    for (const auto * atom : fixture.model.GetSelectedAtoms())
    {
        const auto view=AtomLocalPotentialView::For(*atom);
        const auto & local_result=view.GetPostJointLocalResult();
        if (!local_result) continue;
        const auto & r=*local_result;
        boost::json::object row{{"atom",atom->GetSerialID()},{"samples",r.sample_count},
            {"retained",r.effective_sample_count},{"corrected",r.corrected_sample_count},{"positive",r.positive_sample_count},
            {"radius",r.fitting_radius},{"reason",r.reason},{"alpha",r.fit.alpha_r},
            {"ols_A",r.fit.ols.GetModel().GetAmplitude()},{"ols_tau",r.fit.ols.GetModel().GetWidth()},
            {"mdpde_A",r.fit.mdpde.GetModel().GetAmplitude()},{"mdpde_tau",r.fit.mdpde.GetModel().GetWidth()}};
        if (r.information)
        {
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> spectrum(r.information->precision);
            row["information_condition"]=spectrum.eigenvalues().maxCoeff()/spectrum.eigenvalues().minCoeff();
        }
        local_evidence.push_back(std::move(row));
    }
    RecordProperty("local_evidence",boost::json::serialize(local_evidence));
    boost::json::array group_evidence;
    for (const auto key:fixture.model.GetAnalysisView().CollectAtomGroupKeys())
    {
        const auto & summary=fixture.model.GetAnalysisView().GetGroupParameterSummary(key);
        if (!summary) continue;
        boost::json::object row{{"eligible",summary->eligible_count},{"reason",summary->reason}};
        if (summary->inference)
        {
            const auto & g=*summary->inference;
            row["alpha"]=g.alpha_g;
            row["mean_A"]=g.mean.GetAmplitude(); row["mean_tau"]=g.mean.GetWidth();
            row["mdpde_A"]=g.mdpde.GetAmplitude(); row["mdpde_tau"]=g.mdpde.GetWidth();
        }
        group_evidence.push_back(std::move(row));
    }
    RecordProperty("group_evidence",boost::json::serialize(group_evidence));
    const boost::json::object timings{{"context",metrics.context_construction_seconds},
        {"peeling",metrics.peeling_seconds},{"charge",metrics.charge_correction_seconds},
        {"local_alpha",metrics.local_alpha_training_seconds},{"local_fit",metrics.local_mdpde_fitting_seconds},
        {"group_alpha",metrics.group_alpha_training_seconds},{"web",metrics.group_web_seconds},
        {"total",metrics.total_postprocessing_seconds},{"available",metrics.available_peeling_sample_count},
        {"unavailable",metrics.unavailable_peeling_sample_count}};
    RecordProperty("postprocessing",boost::json::serialize(timings));

    EXPECT_GT(metrics.estimated_context_lookup_bytes,0u);
    EXPECT_GT(metrics.estimated_peeling_result_bytes,0u);
    EXPECT_GE(metrics.estimated_peak_postprocessing_payload_bytes,metrics.estimated_peeling_result_bytes);
    RecordProperty("estimated_context_lookup_bytes",
        static_cast<long long>(metrics.estimated_context_lookup_bytes));
    RecordProperty("estimated_peeling_workspace_bytes",
        static_cast<long long>(metrics.estimated_peeling_workspace_bytes));
    RecordProperty("estimated_peeling_result_bytes",
        static_cast<long long>(metrics.estimated_peeling_result_bytes));
    RecordProperty("estimated_peak_postprocessing_payload_bytes",
        static_cast<long long>(metrics.estimated_peak_postprocessing_payload_bytes));
    if (metrics.rss_before_postprocessing_bytes)
        RecordProperty("rss_before_postprocessing_bytes",
            static_cast<long long>(*metrics.rss_before_postprocessing_bytes));
    if (metrics.rss_after_context_bytes)
        RecordProperty("rss_after_context_bytes",static_cast<long long>(*metrics.rss_after_context_bytes));
    if (metrics.rss_after_peeling_bytes)
        RecordProperty("rss_after_peeling_bytes",static_cast<long long>(*metrics.rss_after_peeling_bytes));
    if (metrics.rss_after_local_bytes)
        RecordProperty("rss_after_local_bytes",static_cast<long long>(*metrics.rss_after_local_bytes));
    if (metrics.rss_after_group_bytes)
        RecordProperty("rss_after_group_bytes",static_cast<long long>(*metrics.rss_after_group_bytes));
}

TEST(PureHaloSupportExclusionTest, RunsPureWorkflowWithoutHalos)
{
    auto fixture=WorkflowFixture(true);
    fixture.model.SelectAllAtoms();
    FitOptions options;
    options.quiet_mode=true;
    options.thread_size=1;
    core::detail::JointPostprocessingMetrics metrics;
    ASSERT_NO_THROW(core::detail::RunPotentialFittingWorkflowForSelection(
        fixture.map,fixture.model,options,&metrics));
    const auto result=fixture.model.GetAnalysisView().GetJointResult();
    ASSERT_TRUE(result);
    ASSERT_TRUE(result->selection_domain);
    EXPECT_EQ(result->selection_domain->output_indices.size(),result->atom_ids.size());
    ASSERT_TRUE(result->contributor_reconstruction);
    EXPECT_TRUE(result->contributor_reconstruction->replacements.empty());
}

TEST(PureHaloSupportExclusionTest, QualifiedAssemblyFeedsEveryDownstreamStage)
{
    auto fixture=WorkflowFixture(true,true);
    namespace n=core::joint_component;
    FitOptions options;
    options.quiet_mode=true; options.thread_size=1;
    fixture.model.EditAnalysis().InitializeFromSelection();
    const auto fit=core::EstimateJointComponents(fixture.map,fixture.model);
    ASSERT_TRUE(fit.problem);
    ASSERT_TRUE(fit.initialization.valid)<<fit.initialization.reason;

    auto initialization=fit.initialization;
    std::fill(initialization.tau.begin(),initialization.tau.end(),1.5);
    const auto calibration=n::CalibrateGlobalWidth(initialization);
    const auto bounded=n::MakeBoundedInitialization(initialization,calibration);
    ASSERT_TRUE(bounded.available)<<bounded.reason;
    n::BcdExecutionPolicy policy; policy.width_bounds.upper=calibration.eta_max4;
    n::BcdSearchPolicy search;
    search.core_atoms=1; search.maximum_sweeps=100;
    policy.search_policy_for_testing=&search;
    auto bounded_fit=n::FitBcdComponents(*fit.problem,bounded.tau_values,policy);
    bounded_fit.initialization=std::move(initialization);
    for(const auto & check:fit.evidence)
        if(check.name=="global-width-calibration" || check.name=="qualified-initial-stage-donor-coverage")
            bounded_fit.evidence.push_back(check);
    bounded_fit.evidence.push_back({"bounded-initialization-projection",JointCheckStatus::Passed,
        JointEvidenceScope::AssembledGlobal,static_cast<double>(bounded.projection_count),{},"test-start-projection"});

    auto snapshot=core::CaptureJointAnalysisResult(std::move(bounded_fit));
    ASSERT_TRUE(IsQualifiedJointAnalysisResult(snapshot));
    core::detail::JointPostprocessingMetrics metrics;
    const auto keys=fixture.model.GetAnalysisView().CollectAtomGroupKeys();
    ASSERT_FALSE(keys.empty());
    for(auto key:keys) fixture.model.EditAnalysis().SetAtomGroupAlphaG(key,.25);
    ASSERT_NO_THROW(core::detail::CompletePotentialFittingWorkflow(
        fixture.map,fixture.model,*fit.problem,std::move(snapshot),options,metrics));
    const auto result=fixture.model.GetAnalysisView().GetJointResult();
    ASSERT_TRUE(result);
    std::size_t maximum_sweeps{};
    for(const auto & component:result->components)
        maximum_sweeps=std::max(maximum_sweeps,component.search_sweeps);
    ASSERT_GT(maximum_sweeps,35u);
    ASSERT_LE(maximum_sweeps,100u);
    ASSERT_TRUE(IsQualifiedJointAnalysisResult(*result));
    ASSERT_TRUE(result->assembled_state);
    ASSERT_TRUE(result->contributor_reconstruction);
    EXPECT_EQ(std::count_if(result->contributor_reconstruction->replacements.begin(),
        result->contributor_reconstruction->replacements.end(),
        [](const auto & record){return record.role==FittingRole::ExternalHalo;}),2);
    for(int serial:{1,23})
    {
        const auto target=AtomLocalPotentialView::For(*fixture.model.FindAtomPtr(serial));
        EXPECT_TRUE(target.GetJointStageEstimate().point);
        EXPECT_TRUE(target.GetPostFitPeeling());
        EXPECT_TRUE(target.GetPostJointLocalResult());
    }
    EXPECT_GT(metrics.local_mdpde_fitting_seconds,0.0);
    // No group qualifies for training, so the default alpha can return within one clock tick.
    EXPECT_TRUE(std::isfinite(metrics.group_alpha_training_seconds));
    EXPECT_GE(metrics.group_alpha_training_seconds,0.0);
    for(auto key:keys)
    {
        EXPECT_EQ(fixture.model.GetAnalysisView().GetAtomAlphaG(key),0.0);
        EXPECT_TRUE(fixture.model.GetAnalysisView().GetGroupParameterSummary(key));
    }
}

TEST(PureHaloSupportExclusionTest, SkipsDownstreamWhenJointQualificationFails)
{
    auto fixture=WorkflowFixture();
    fixture.map.ClearMapValueArray();
    FitOptions options;
    options.quiet_mode=true;
    options.thread_size=1;
    core::detail::JointPostprocessingMetrics metrics;
    ASSERT_NO_THROW(core::detail::RunPotentialFittingWorkflowForSelection(
        fixture.map,fixture.model,options,&metrics));
    const auto result=fixture.model.GetAnalysisView().GetJointResult();
    ASSERT_TRUE(result);
    EXPECT_FALSE(result->initialization.valid);
    ASSERT_FALSE(IsQualifiedJointAnalysisResult(*result));
    EXPECT_FALSE(result->contributor_reconstruction);
    const auto target=AtomLocalPotentialView::For(*fixture.model.FindAtomPtr(1));
    EXPECT_FALSE(target.GetPostFitPeeling());
    EXPECT_FALSE(target.GetPostJointLocalResult());
}

TEST(PureHaloSupportExclusionTest, ProductionWorkflowUsesBoundedPureExclusionAndStopsWhenCalibrationIsUnavailable)
{
    auto fixture=WorkflowFixture();
    FitOptions options;
    options.quiet_mode=true;
    options.thread_size=1;
    ASSERT_NO_THROW(core::RunPotentialFittingWorkflow(fixture.map,fixture.model,options));
    const auto result=fixture.model.GetAnalysisView().GetJointResult();
    ASSERT_TRUE(result);
    EXPECT_EQ(result->parameterization_contract,JointBufferExpansionParameterizationContract);
    ASSERT_TRUE(result->selection_domain);
    EXPECT_EQ(result->selection_domain->contributor_policy,BufferExpansionContributorPolicy);
    EXPECT_FALSE(IsQualifiedJointAnalysisResult(*result));
    EXPECT_FALSE(result->contributor_reconstruction);
    const auto calibration=std::find_if(result->evidence.begin(),result->evidence.end(),[](const auto & check) {
        return check.name=="global-width-calibration";
    });
    ASSERT_NE(calibration,result->evidence.end());
    EXPECT_EQ(calibration->status,JointCheckStatus::Unavailable);
    const auto target=AtomLocalPotentialView::For(*fixture.model.FindAtomPtr(1));
    EXPECT_FALSE(target.GetJointStageEstimate().point);
    EXPECT_FALSE(target.GetPostFitPeeling());
    EXPECT_FALSE(target.GetPostJointLocalResult());
}

TEST(PureHaloSupportExclusionTest, PublicEstimatorUsesPureExclusion)
{
    auto production_fixture=WorkflowFixture();
    const auto production=EstimateJointComponents(production_fixture.map,production_fixture.model);
    ASSERT_TRUE(production.problem);
    ASSERT_TRUE(production.problem->Input().selection_domain);
    EXPECT_EQ(production.problem->Input().selection_domain->contributor_policy,
        BufferExpansionContributorPolicy);
    EXPECT_EQ(production.problem->Input().atom_ids.size(),1u);
    EXPECT_TRUE(std::any_of(production.evidence.begin(),production.evidence.end(),[](const auto & check) {
        return check.name=="global-width-calibration";
    }));

}

TEST(PostJointGridContractTest, SelectsOriginalVoxelsAtInclusiveRadiusWithStableIdentity)
{
    for (const auto spacing : {std::array<double,3>{.5,.5,.5}, std::array<double,3>{.4,.7,1.0}})
    for (const auto center : {std::array<double,3>{0.,0.,0.}, std::array<double,3>{.13,.21,-.17}})
    {
        std::vector<std::unique_ptr<AtomObject>> atoms;
        for (int id=1;id<=2;++id)
        {
            auto atom=std::make_unique<AtomObject>();
            atom->SetSerialID(id); atom->SetElement(Element::CARBON);
            atom->SetPosition(id==1 ? center : std::array<double,3>{3.25,0.,0.});
            atoms.push_back(std::move(atom));
        }
        ModelObject model(std::move(atoms));
        model.SelectAtoms([](const auto & atom){return atom.GetSerialID()==1;});
        auto values=std::make_unique<double[]>(9*9*5);
        for(std::size_t grid=0;grid<9*9*5;++grid) values[grid]=static_cast<double>(grid)+.25;
        MapObject map({9,9,5},spacing,{-2.,-2.,-1.},std::move(values));
        const auto problem=BuildJointProblem(map,model);
        const auto & input=problem.OriginalInput();
        const auto collect=[&] { return core::detail::CollectPostJointGridObservations(map,input,0,center); };
        const auto samples=collect();
        const auto repeated=collect();
        JointAnalysisResult snapshot;
        snapshot.row_ids=input.row_ids;
        snapshot.original_observations=input.observations;
        snapshot.metadata.grid_size=map.GetGridSize();
        snapshot.metadata.origin=map.GetOrigin();
        snapshot.metadata.grid_spacing=map.GetGridSpacing();
        const auto saved=core::detail::OriginalJointGrid(snapshot).Collect(center);
        const auto restored=BuildJointProblem(snapshot,model);
        EXPECT_EQ(core::detail::JointSupportSha256(restored),core::detail::JointSupportSha256(problem));
        const auto replay=core::detail::CollectPostJointGridObservations(snapshot,restored.OriginalInput(),0,center);
        ASSERT_EQ(replay.size(),samples.size());
        ASSERT_EQ(saved.size(),samples.size());
        std::set<std::size_t> expected,actual;
        for(std::size_t grid=0;grid<map.GetMapValueArraySize();++grid)
            if(core::simulation::SupportSquare(map.GetGridPosition(grid),center)<=4.0) expected.insert(grid);
        std::size_t last{}; bool first=true; bool outside_fitting=false;
        for(std::size_t i=0;i<samples.size();++i)
        {
            const auto & sample=samples[i];
            EXPECT_TRUE(first || last<sample.original_row_index);
            first=false; last=sample.original_row_index;
            EXPECT_TRUE(actual.insert(sample.global_grid_index).second);
            EXPECT_EQ(input.row_ids.at(sample.original_row_index),std::to_string(sample.global_grid_index));
            EXPECT_EQ(sample.position,map.GetGridPosition(sample.global_grid_index));
            EXPECT_EQ(replay[i].position,sample.position);
            EXPECT_EQ(replay[i].original_row_index,sample.original_row_index);
            EXPECT_EQ(replay[i].global_grid_index,sample.global_grid_index);
            EXPECT_EQ(replay[i].squared_distance,sample.squared_distance);
            EXPECT_EQ(replay[i].map_value,sample.map_value);
            EXPECT_DOUBLE_EQ(sample.map_value,map.GetMapValue(sample.global_grid_index));
            EXPECT_DOUBLE_EQ(sample.squared_distance,core::simulation::SupportSquare(sample.position,center));
            EXPECT_EQ(sample.global_grid_index,repeated[i].global_grid_index);
            EXPECT_EQ(saved[i].original_row_index,sample.original_row_index);
            EXPECT_EQ(saved[i].global_grid_index,sample.global_grid_index);
            EXPECT_EQ(saved[i].squared_distance,sample.squared_distance);
            EXPECT_EQ(saved[i].map_value,sample.map_value);
            if(std::find(problem.FittingToOriginalRows().begin(),problem.FittingToOriginalRows().end(),
                    sample.original_row_index)==problem.FittingToOriginalRows().end()) outside_fitting=true;
        }
        EXPECT_EQ(actual,expected); EXPECT_TRUE(outside_fitting);
        auto malformed=input;
        malformed.support[0].push_back(malformed.support[0].front());
        EXPECT_THROW(core::detail::CollectPostJointGridObservations(map,malformed,0,center),std::invalid_argument);
        malformed=input; malformed.row_ids[samples.front().original_row_index]="999999";
        EXPECT_THROW(core::detail::CollectPostJointGridObservations(map,malformed,0,center),std::invalid_argument);
        malformed=input; malformed.observations[samples.front().original_row_index]=std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(core::detail::CollectPostJointGridObservations(map,malformed,0,center),std::invalid_argument);
    }
}

TEST(PureHaloSupportExclusionTest, GridSubtractionCoversOverlapsHalosChargesAndSupportBoundaries)
{
    for (bool halos:{false,true}) for (double width:{.01,.4,.9})
    for (const auto center:{std::array<double,3>{0.,0.,0.},std::array<double,3>{.13,.21,-.07}})
    {
        const std::array<std::array<double,3>,3> centers{center,{1.5,0.,0.},{4.75,0.,0.}};
        const std::array<GaussianModel3D,3> points{
            GaussianModel3D{2.,width,-.3},GaussianModel3D{3.,.8,.2},
            GaussianModel3D{2.5,(width+.8)/2.,-.05}};
        std::vector<std::unique_ptr<AtomObject>> atoms;
        for(int id=1;id<=(halos ? 3:2);++id)
        {
            auto atom=std::make_unique<AtomObject>();
            atom->SetSerialID(id); atom->SetElement(Element::CARBON);
            atom->SetPosition(centers[static_cast<std::size_t>(id-1)]);
            atoms.push_back(std::move(atom));
        }
        auto hydrogen=std::make_unique<AtomObject>();
        hydrogen->SetSerialID(4); hydrogen->SetElement(Element::HYDROGEN); hydrogen->SetPosition(center);
        atoms.push_back(std::move(hydrogen));
        ModelObject model(std::move(atoms));
        model.SelectAtoms([](const auto & atom){return atom.GetSerialID()<=2;});
        MapObject map({19,13,11},{.5,.4,.6},{-3.,-2.4,-3.});
        auto values=std::make_unique<double[]>(map.GetMapValueArraySize());
        for(std::size_t grid=0;grid<map.GetMapValueArraySize();++grid)
            for(std::size_t atom=0;atom<(halos ? 3u:2u);++atom)
                values[grid]+=ReferenceContribution(core::simulation::SupportSquare(map.GetGridPosition(grid),centers[atom]),points[atom]);
        map.SetMapValueArray(std::move(values));
        const auto problem=BuildJointProblem(map,model);
        auto snapshot=PurePeelingSnapshot(problem,model);
        snapshot.initialization.valid=true;
        snapshot.search_completed=true;
        snapshot.components.clear();
        snapshot.target_evidence->point_atoms.clear();
        for (const auto i:problem.FittingToOriginalContributors())
        {
            auto & component=snapshot.components.emplace_back();
            component.id=std::to_string(i+1);
            component.atoms={i};
            component.runtime_convergence=component.target_runtime_convergence=JointCheckStatus::Passed;
            const auto & p=points.at(i);
            component.state=JointState{{p.GetAmplitude(),p.GetOffset()},{p.GetWidth()},
                {std::log(p.GetWidth())},{0.0},0.0};
            JointAtomPointValidation evidence{i,JointCheckStatus::Passed,JointCheckStatus::Passed,
                "Adequate","Available",{},"analytic-grid-qualifying-endpoint"};
            snapshot.target_evidence->point_atoms.push_back(evidence);
            component.target_evidence.emplace().point_atoms.push_back(evidence);
        }
        snapshot.contributor_reconstruction=core::detail::BuildContributorReconstruction(
            model,problem,snapshot,"grid-reference").TakeSnapshot();
        model.EditAnalysis().ApplyJointStageEstimates(
            data_internal::BuildJointStageEstimates(snapshot, "grid-reference"));
        auto uncertified=snapshot; uncertified.search_completed=false;
        EXPECT_THROW(postprocessing_test::MakeJointPostprocessingContext(map,model,problem,uncertified),std::invalid_argument);
        const auto context=postprocessing_test::MakeJointPostprocessingContext(map,model,problem,snapshot);
        const auto batch=context.BuildPostFitPeelingBatch(problem.OriginalInput().selection_domain->output_indices);
        ASSERT_EQ(batch.size(),2u);
        for(const auto & [id,peeling]:batch)
        {
            const auto target=static_cast<std::size_t>(id-1);
            const auto local=context.BuildPostJointLocalSamples(id,peeling);
            ASSERT_EQ(local.samples.size(),peeling.samples.size());
            EXPECT_GT(local.samples.size(),10u);
            for(std::size_t row=0;row<local.samples.size();++row)
            {
                const auto & sample=local.samples[row];
                ASSERT_TRUE(sample.gaussian_response) << sample.reason;
                long double neighbor{}; long double total{};
                for(std::size_t atom=0;atom<(halos ? 3u:2u);++atom)
                {
                    const double value=ReferenceContribution(core::simulation::SupportSquare(sample.position,centers[atom]),points[atom]);
                    total+=value; if(atom!=target) neighbor+=value;
                }
                const double charge=ReferenceContribution(sample.squared_distance,points[target],true);
                const double expected=static_cast<double>(static_cast<long double>(sample.map_value)-neighbor-charge);
                EXPECT_NEAR(*sample.gaussian_response,expected,1e-10*std::max(1.,std::abs(expected)));
                const double gaussian=ReferenceContribution(sample.squared_distance,points[target])-charge;
                const double alternative=static_cast<double>(sample.map_value-total+gaussian);
                EXPECT_NEAR(*sample.gaussian_response,alternative,1e-10*std::max(1.,std::abs(expected)));
            }
        }
        if(!halos)
        {
            auto corrupted=snapshot;
            corrupted.components[1].state.reset();
            EXPECT_THROW(postprocessing_test::MakeJointPostprocessingContext(map,model,problem,corrupted)
                .BuildPostFitPeelingBatch(std::vector<std::size_t>{0}),std::invalid_argument);

            snapshot.contributor_reconstruction.reset();
            // Numerically valid fits may be excluded from donation on both
            // conditioning and a width face. The ground-truth profile still
            // uses their own Gaussian and signed charge.
            for (auto & check:snapshot.evidence)
                if (check.name=="global-width-calibration") check.threshold=std::max(width,.8);
            for (auto & point:snapshot.target_evidence->point_atoms) point.local_conditioning="Warning";
            auto direct=core::detail::BuildContributorReconstruction(model,problem,snapshot,"grid-reference");
            EXPECT_EQ(direct.audit.direct_contributor_count,2u);
            EXPECT_EQ(direct.audit.upper_bound,1u);
            EXPECT_EQ(direct.audit.qualified_donor_count,0u);
            EXPECT_EQ(direct.audit.unavailable,0u);
            snapshot.contributor_reconstruction=direct.TakeSnapshot();
            EXPECT_TRUE(snapshot.contributor_reconstruction->replacements.empty());
            EXPECT_NO_THROW(core::detail::ValidateSavedContributorReconstruction(snapshot,&model));
            const auto screened=postprocessing_test::MakeJointPostprocessingContext(map,model,problem,snapshot)
                .BuildPostFitPeelingBatch(problem.OriginalInput().selection_domain->output_indices);
            ASSERT_EQ(screened.size(),batch.size());
            for (std::size_t i=0;i<screened.size();++i)
            {
                const auto & actual=screened[i].second.samples;
                const auto & expected=batch[i].second.samples;
                ASSERT_EQ(actual.size(),expected.size());
                EXPECT_GT(actual.size(),10u);
                for (std::size_t row=0;row<actual.size();++row)
                {
                    ASSERT_TRUE(actual[row].response) << actual[row].reason;
                    EXPECT_EQ(actual[row].response,expected[row].response);
                }
            }
        }
        else
        {
            snapshot.contributor_reconstruction.reset();
            for (auto & point:snapshot.target_evidence->point_atoms) point.local_conditioning="Warning";
            snapshot.contributor_reconstruction=core::detail::BuildContributorReconstruction(
                model,problem,snapshot,"grid-reference").TakeSnapshot();
            snapshot.evidence.push_back({std::string(JointContributorReconstructionEvidenceName),
                JointCheckStatus::Unavailable,JointEvidenceScope::AssembledGlobal,{},{},
                std::string(NoQualifiedReconstructionDonors)});
            const auto incomplete=postprocessing_test::MakeJointPostprocessingContext(map,model,problem,snapshot)
                .BuildPostFitPeelingBatch(problem.OriginalInput().selection_domain->output_indices);
            const auto & affected=incomplete.back().second.samples;
            EXPECT_TRUE(std::any_of(affected.begin(),affected.end(),
                [](const auto & sample){return !sample.response && sample.reason=="missing-contributor-state";}));
        }
    }
}


TEST(PureHaloSupportExclusionTest, PostJointLocalUsesProductionDatasetForAlphaFitAndInformation)
{
    auto fixture=ReconstructionOnlyFixture();
    const auto center=fixture.model.FindAtomPtr(1)->GetPosition();
    auto values=std::make_unique<double[]>(fixture.map.GetMapValueArraySize());
    for(std::size_t grid=0;grid<fixture.map.GetMapValueArraySize();++grid)
        values[grid]=core::simulation::SupportSquare(fixture.map.GetGridPosition(grid),center)<=.1 ? -1. :
            fixture.map.GetMapValue(grid)+.001*std::sin(static_cast<double>(grid));
    fixture.map.SetMapValueArray(std::move(values));
    const auto problem=BuildJointProblem(fixture.map,fixture.model);
    const auto snapshot=QualifiedReconstructionSnapshot(problem,fixture.model);
    fixture.model.EditAnalysis().ApplyJointStageEstimates(
        data_internal::BuildJointStageEstimates(snapshot, "range-dataset"));
    const auto context=postprocessing_test::MakeJointPostprocessingContext(fixture.map,fixture.model,problem,snapshot);
    const auto peeling=context.BuildPostFitPeelingBatch(std::vector<std::size_t>{0}).front().second;
    const auto prepared=context.BuildPostJointLocalSamples(1,peeling);
    const auto samples=prepared.BuildGaussianSamples();
    FitOptions options; options.quiet_mode=true;
    RHBMMemberDataset dataset;
    dataset.X=RHBMDesignMatrix::Zero(static_cast<Eigen::Index>(samples.size()),2);
    dataset.y=RHBMResponseVector::Zero(static_cast<Eigen::Index>(samples.size()));
    Eigen::Index retained{};
    std::size_t positive{},nonpositive{};
    for(const auto & sample:samples)
    {
        ASSERT_TRUE(std::isfinite(sample.response));
        if(sample.response<=0.) { ++nonpositive; continue; }
        ++positive;
        if(sample.point.distance>1.0) continue;
        dataset.X(retained,0)=1.;
        dataset.X(retained,1)=-.5*sample.point.distance*sample.point.distance;
        dataset.y(retained)=std::log(sample.response);
        ++retained;
    }
    dataset.X.conservativeResize(retained,2);
    dataset.y.conservativeResize(retained);
    ASSERT_GT(nonpositive,0u);
    ASSERT_GT(retained,2);
    ASSERT_EQ(Eigen::ColPivHouseholderQR<RHBMDesignMatrix>(dataset.X).rank(),2);
    const double alpha=core::detail::TrainLocalGaussianAlpha(dataset,1);
    const auto reference=core::detail::EstimateLocalGaussianDataset(dataset,alpha,1,0.);
    core::detail::JointPostprocessingMetrics metrics;
    const auto result=core::detail::FitPostJointLocalTarget(context,fixture.model,1,peeling,options,metrics);
    ASSERT_EQ(result.status,EvidenceStatus::Available) << result.reason;
    EXPECT_DOUBLE_EQ(result.fitting_radius,1.0);
    EXPECT_EQ(result.sample_count,peeling.samples.size());
    EXPECT_EQ(result.corrected_sample_count,samples.size());
    EXPECT_EQ(result.positive_sample_count,positive);
    EXPECT_TRUE(result.sample_failures.empty());
    EXPECT_EQ(result.effective_sample_count,static_cast<std::size_t>(dataset.y.size()));
    EXPECT_LT(result.effective_sample_count,result.positive_sample_count);
    EXPECT_DOUBLE_EQ(result.fit.alpha_r,alpha);
    EXPECT_EQ(result.fit.ols.GetModel().ToVector(),reference.ols.GetModel().ToVector());
    EXPECT_EQ(result.fit.mdpde.GetModel().ToVector(),reference.mdpde.GetModel().ToVector());
    const auto inverse=reference.fit_result->data_covariance.diagonal().cwiseInverse().eval();
    const Eigen::Matrix2d precision=dataset.X.transpose()*inverse.asDiagonal()*dataset.X;
    const Eigen::Vector2d moment=dataset.X.transpose()*(inverse.array()*dataset.y.array()).matrix();
    ASSERT_TRUE(result.information);
    EXPECT_TRUE(result.information->precision.isApprox(precision,1e-12));
    EXPECT_TRUE(result.information->moment.isApprox(moment,1e-12));
}

TEST(PureHaloSupportExclusionTest, GridEvidenceTracksMapRevisionGeometryAndSnapshotLifetime)
{
    for(int mutation=0;mutation<5;++mutation)
    {
        auto fixture=WorkflowFixture(true);
        FitOptions options; options.quiet_mode=true;
        core::detail::RunPotentialFittingWorkflowForSelection(fixture.map,fixture.model,options);
        auto * target=fixture.model.FindAtomPtr(1);
        const auto view=AtomLocalPotentialView::For(*target);
        ASSERT_TRUE(view.GetPostJointLocalResult());
        ASSERT_TRUE(view.GetPostFitPeeling());
        const auto count=view.GetPostFitPeeling()->samples.size();
        auto foreign_metadata=fixture.model.GetAnalysisView().GetJointResult()->metadata;
        foreign_metadata.origin[0]+=1.;
        EXPECT_THROW(fixture.model.EditAnalysis().UpdateJointMetadata(foreign_metadata),std::invalid_argument);
        EXPECT_TRUE(view.GetPostFitPeeling());
        fixture.model.EditAnalysis().SetAtomLocalSamplingEntries(*target,{});
        EXPECT_EQ(view.GetPostFitPeeling()->samples.size(),count);
        EXPECT_TRUE(view.GetPostJointLocalResult());
        MapObject independent_map(fixture.map);
        independent_map.ClearMapValueArray();
        EXPECT_TRUE(view.GetPostJointLocalResult());
        ModelObject copy(fixture.model);
        if(mutation==0) fixture.map.ClearMapValueArray();
        else if(mutation==1) fixture.map.MapValueArrayNormalization();
        else if(mutation==2)
        {
            auto values=std::make_unique<double[]>(fixture.map.GetMapValueArraySize());
            fixture.map.SetMapValueArray(std::move(values));
        }
        else if(mutation==3)
        {
            auto position=target->GetPosition(); position[0]+=.1; target->SetPosition(position);
        }
        else fixture.model.EditAnalysis().SetJointResult(*fixture.model.GetAnalysisView().GetJointResult());
        EXPECT_FALSE(fixture.model.GetAnalysisView().GetJointResult().has_value() &&
            AtomLocalPotentialView::For(*target).GetPostFitPeeling().has_value());
        if(mutation<=2)
        {
            EXPECT_FALSE(view.IsAvailable());
            EXPECT_FALSE(copy.GetAnalysisView().GetJointResult());
            EXPECT_FALSE(AtomLocalPotentialView::For(*copy.FindAtomPtr(1)).IsAvailable());
        }
        else EXPECT_FALSE(view.IsAvailable() && view.GetPostJointLocalResult().has_value());
    }
}

TEST(PureHaloSupportExclusionTest, GridPersistenceRejectsForeignIdentitiesAndInvalidPairings)
{
    auto fixture=WorkflowFixture(true);
    for(auto * atom:fixture.model.GetSelectedAtoms())
    {
        atom->SetComponentKey(1); atom->SetAtomKey(7);
    }
    auto values=std::make_unique<double[]>(fixture.map.GetMapValueArraySize());
    for(std::size_t grid=0;grid<fixture.map.GetMapValueArraySize();++grid)
    {
        const auto position=fixture.map.GetGridPosition(grid);
        for(const auto & atom:fixture.model.GetAtomList())
        {
            const int id=atom->GetSerialID();
            const auto point=id==2 ? GaussianModel3D{.4,.8,.1} : id==3 ? GaussianModel3D{.3,.9,-.1} :
                GaussianModel3D{2.+.2*std::sin(static_cast<double>(id)),.65+.05*std::cos(static_cast<double>(id)),-.2};
            values[grid]+=ReferenceContribution(core::simulation::SupportSquare(position,atom->GetPosition()),point);
        }
    }
    fixture.map.SetMapValueArray(std::move(values));
    FitOptions options; options.quiet_mode=true;
    core::detail::RunPotentialFittingWorkflowForSelection(fixture.map,fixture.model,options);
    const auto keys=fixture.model.GetAnalysisView().CollectAtomGroupKeys();
    ASSERT_EQ(keys.size(),1u);
    const auto & group=fixture.model.GetAnalysisView().GetGroupParameterSummary(keys.front());
    ASSERT_TRUE(group && group->inference) << (group ? group->reason:"no group");
    EXPECT_GE(group->eligible_count,18u);
    std::vector<double> charges;
    for(const auto id:group->member_ids)
        charges.push_back(AtomLocalPotentialView::For(*fixture.model.FindAtomPtr(id))
            .GetPostJointLocalResult()->fixed_charge.coefficient);
    const double median=array_helper::ComputeMedian(charges);
    ASSERT_NE(median,0.0);
    EXPECT_DOUBLE_EQ(*group->descriptive_charge_median,median);
    for(const auto * point:{&*group->descriptive_mean,&group->inference->mean,
            &group->inference->mdpde,&group->inference->prior.GetModel()})
        EXPECT_DOUBLE_EQ(point->GetOffset(),median);
    const auto text=stage_result_io::Encode(fixture.model);
    const auto original=boost::json::parse(text);
    std::size_t voxel_observation_count=0;
    for(const auto & atom:original.at("atoms").as_array())
    {
        if(atom.at("peeling").is_null()) continue;
        for(const auto & sample:atom.at("peeling").at("samples").as_array())
        {
            EXPECT_TRUE(sample.as_object().contains("response"));
            EXPECT_FALSE(sample.as_object().contains("map_value"));
            EXPECT_DOUBLE_EQ(sample.at("raw_response").to_number<double>(),
                fixture.map.GetMapValue(sample.at("grid").to_number<std::size_t>()));
            ++voxel_observation_count;
        }
    }
    EXPECT_GT(voxel_observation_count,0u);

    for(int mutation=0;mutation<7;++mutation)
    {
        auto document=original;
        auto & atoms=document.at("atoms").as_array();
        auto found=std::find_if(atoms.begin(),atoms.end(),[](const auto & atom){return !atom.at("peeling").is_null();});
        ASSERT_NE(found,atoms.end());
        auto & sample=found->at("peeling").at("samples").as_array().front();
        if(mutation==0) sample.at("grid")=999999999;
        else if(mutation==1) sample.at("original_row")=999999999;
        else if(mutation==2) sample.at("squared_distance")=4.0001;
        else if(mutation==3) sample.at("position").as_array()[0]=9999.;
        else if(mutation==4) sample.at("reason")="unavailable-with-response";
        else if(mutation==5) found->at("post_joint_local").at("samples")=1;
        else found->at("post_joint_local").at("fixed_charge").as_array()[1]=100.;
        ModelObject rejected(fixture.model);
        EXPECT_THROW(stage_result_io::Decode(rejected,boost::json::serialize(document)),std::invalid_argument);
    }
    auto old=original; old.at("version")=4;
    ModelObject rejected(fixture.model);
    EXPECT_THROW(stage_result_io::Decode(rejected,boost::json::serialize(old)),std::invalid_argument);
    ModelObject restored(fixture.model);
    ASSERT_NO_THROW(stage_result_io::Decode(restored,text));
    const auto round_trip=stage_result_io::Encode(restored);
    auto expected=boost::json::parse(text),actual=boost::json::parse(round_trip);
    const auto sort_groups=[](auto & document) {
        auto & groups=document.at("groups").as_array();
        std::sort(groups.begin(),groups.end(),[](const auto & left,const auto & right) {
            return boost::json::value_to<std::uint64_t>(left.at("key"))<boost::json::value_to<std::uint64_t>(right.at("key"));
        });
    };
    sort_groups(expected); sort_groups(actual);
    EXPECT_TRUE(expected==actual);
    const command_test::ScopedTempDir directory{"grid_group_roundtrip"};
    DataRepository repository(directory.path()/"model.sqlite");
    ASSERT_NO_THROW(repository.SaveModel(fixture.model,"grid-group"));
    const auto loaded=repository.LoadModel("grid-group");
    const auto & loaded_group=loaded->GetAnalysisView().GetGroupParameterSummary(keys.front());
    ASSERT_TRUE(loaded_group && loaded_group->inference);
    EXPECT_EQ(loaded_group->member_ids,group->member_ids);
    EXPECT_EQ(loaded_group->descriptive_charge_median,group->descriptive_charge_median);
    const auto loaded_view=loaded->GetAnalysisView();
    EXPECT_EQ(loaded_view.GetAtomGroupMean(keys.front()).ToVector(),group->descriptive_mean->ToVector());
    EXPECT_EQ(loaded_view.GetAtomGroupMDPDE(keys.front()).ToVector(),group->inference->mdpde.ToVector());
    EXPECT_EQ(loaded_view.GetAtomGroupPrior(keys.front()).ToVector(),group->inference->prior.GetModel().ToVector());
    EXPECT_DOUBLE_EQ(loaded_view.GetAtomGroupPriorWithUncertainty(keys.front()).GetModel().GetOffset(),median);
    EXPECT_TRUE(std::isnan(loaded_view.GetAtomGroupPriorWithUncertainty(keys.front()).GetStandardDeviationModel().GetOffset()));
    for(std::size_t i=0;i<group->inference->member_results.size();++i)
    {
        const auto & reference=group->inference->member_results[i];
        const auto & saved=loaded_group->inference->member_results[i];
        EXPECT_EQ(saved.posterior.GetModel().ToVector(),reference.posterior.GetModel().ToVector());
        EXPECT_EQ(*saved.parameter_covariance,*reference.parameter_covariance);
        ASSERT_TRUE(saved.fixed_charge); ASSERT_TRUE(reference.fixed_charge);
        EXPECT_DOUBLE_EQ(saved.fixed_charge->coefficient,reference.fixed_charge->coefficient);
        EXPECT_DOUBLE_EQ(saved.fixed_charge->width,reference.fixed_charge->width);
    }

#ifdef HAVE_ROOT
    PotentialPlotBuilder plot(loaded.get());
    const auto mean_curve=plot.CreateAtomGroupGausFunctionMean(keys.front());
    const auto prior_curve=plot.CreateAtomGroupGausFunctionPrior(keys.front());
    const auto average_curve=plot.CreateComponentAtomAverageGausFunctionPrior(loaded->FindAtomPtr(1)->GetAtomKey());
    ASSERT_TRUE(mean_curve); ASSERT_TRUE(prior_curve); ASSERT_TRUE(average_curve);
    for(double distance:{0.,.5,1.2,2.5})
    {
        EXPECT_DOUBLE_EQ(mean_curve->Eval(distance),loaded_group->descriptive_mean->ResponseAtDistance(distance));
        const auto & prior=loaded_group->inference->prior.GetModel();
        EXPECT_DOUBLE_EQ(prior_curve->Eval(distance),prior.ResponseAtDistance(distance));
        EXPECT_DOUBLE_EQ(average_curve->Eval(distance),prior.ResponseAtDistance(distance));
        EXPECT_NE(prior_curve->Eval(distance),prior.WithOffset(0.).ResponseAtDistance(distance));
        prior_curve->SetParameter(2,0.);
        EXPECT_DOUBLE_EQ(prior_curve->Eval(distance),prior.SignalAtDistance(distance));
        prior_curve->SetParameter(2,median);
    }
    // Creating and evaluating curves must leave the recorded peeling and Local evidence intact.
    EXPECT_EQ(stage_result_io::Encode(*loaded),round_trip);
#endif

    for(int mutation=0;mutation<36;++mutation)
    {
        SCOPED_TRACE(mutation);
        auto document=original;
        auto & saved_group=document.at("groups").as_array().front();
        auto & summary=saved_group.at("summary");
        auto & inference=summary.at("inference");
        auto & atoms=document.at("atoms").as_array();
        const int id=boost::json::value_to<int>(summary.at("ids").as_array().front());
        auto & atom=*std::find_if(atoms.begin(),atoms.end(),[&](const auto & item){return item.at("id")==id;});
        auto & local=atom.at("post_joint_local");
        if(mutation==0) summary.at("charge_median")=median+1.;
        else if(mutation==1) summary.at("mean").as_array()[2]=median+1.;
        else if(mutation==2) inference.at("mean").as_array()[2]=median+1.;
        else if(mutation==3) inference.at("mdpde").as_array()[2]=median+1.;
        else if(mutation==4) inference.at("prior").at("point").as_array()[2]=median+1.;
        else if(mutation==5 || mutation==31)
        {
            const double wrong=mutation==5 ? median+1. : 0.;
            summary.at("charge_median")=wrong;
            summary.at("mean").as_array()[2]=wrong;
            inference.at("mean").as_array()[2]=wrong;
            inference.at("mdpde").as_array()[2]=wrong;
            inference.at("prior").at("point").as_array()[2]=wrong;
        }
        else if(mutation==6) summary.at("charge_median")=nullptr;
        else if(mutation==7) summary.at("mean")=nullptr;
        else if(mutation==8 || mutation==10)
        {
            const int removed=boost::json::value_to<int>(summary.at("ids").as_array().back());
            summary.at("ids").as_array().pop_back();
            summary.at("eligible")=summary.at("points")=group->eligible_count-1;
            summary.at("excluded")=group->excluded_count+1;
            if(mutation==10)
            {
                auto & ids=saved_group.at("members").as_array();
                ids.erase(std::find(ids.begin(),ids.end(),boost::json::value(removed)));
            }
        }
        else if(mutation==9) summary.at("ids").as_array().front()=summary.at("ids").as_array().back();
        else if(mutation==11) summary.at("source")="foreign-run";
        else if(mutation==12) local.at("fixed_charge").as_array()[0]=median+1.;
        else if(mutation==13) local.at("fixed_charge").as_array()[1]=100.;
        else if(mutation==14) local.at("source").at("run")="foreign-run";
        else if(mutation==15) atom.at("joint").at("point").as_array()[2]=median+1.;
        else if(mutation==16) local.at("fixed_charge").as_array()[0]="nan";
        else if(mutation==17) local.at("fixed_charge").as_array()[0]="+inf";
        else if(mutation==18) local.as_object().erase("fixed_charge");
        else if(mutation==19) atom.at("joint").at("point")=nullptr;
        else if(mutation==20) summary.at("status")=static_cast<int>(EvidenceStatus::Unavailable);
        else if(mutation==21) summary.at("eligible")=0;
        else if(mutation==22) summary.at("excluded")=group->excluded_count+1;
        else if(mutation==23) summary.at("points")=0;
        else if(mutation==24) saved_group.at("key")=0;
        else if(mutation==25) atom.at("posterior").at("posterior").at("point").as_array()[2]=median;
        else if(mutation==26) atom.at("posterior").at("charge_inferred")=true;
        else if(mutation==27) atom.at("posterior").at("fixed_charge").as_array()[0]=median+1.;
        else if(mutation==28) atom.at("posterior").at("posterior").at("sd").as_array()[2]=0.;
        else if(mutation==29) inference.at("prior").at("sd").as_array()[2]=0.;
        else if(mutation==30)
        {
            local.at("status")=static_cast<int>(EvidenceStatus::Unavailable);
            local.at("reason")="test-ineligible"; local.at("information")=nullptr;
        }
        else if(mutation==32) local.at("source").at("atom")="foreign-atom";
        else if(mutation==33) local.at("source").at("component")="foreign-component";
        else if(mutation==34) summary.at("inference")=nullptr;
        else inference.at("mean").as_array()[0]=0.;
        const auto invalid=boost::json::serialize(document);
        ModelObject invalid_model(fixture.model);
        EXPECT_ANY_THROW(stage_result_io::Decode(invalid_model,invalid));
        SQLiteWrapper database(directory.path()/"model.sqlite");
        database.Prepare("UPDATE model_stage_result SET result_json=? WHERE key_tag=?");
        database.Bind(1,invalid); database.Bind(2,std::string("grid-group"));
        database.StepOnce(); database.Finalize();
        EXPECT_ANY_THROW(repository.LoadModel("grid-group"));
    }

    // A saved posterior cannot make a non-production Local radius eligible.
    for(const auto & radius:boost::json::array{1.5,2.0,0.0,-1.0,std::nextafter(1.0,2.0),"nan","+inf","-inf"})
    {
        auto document=original;
        auto & atoms=document.at("atoms").as_array();
        const auto found=std::find_if(atoms.begin(),atoms.end(),[](const auto & atom) {
            return !atom.at("post_joint_local").is_null();
        });
        ASSERT_NE(found,atoms.end());
        found->at("post_joint_local").at("fitting_radius")=radius;
        const auto invalid=boost::json::serialize(document);
        ModelObject invalid_model(fixture.model);
        if(radius.is_string())
            EXPECT_THROW(stage_result_io::Decode(invalid_model,invalid),boost::system::system_error);
        else
            EXPECT_THROW(stage_result_io::Decode(invalid_model,invalid),std::invalid_argument);
        SQLiteWrapper database(directory.path()/"model.sqlite");
        database.Prepare("UPDATE model_stage_result SET result_json=? WHERE key_tag=?");
        database.Bind(1,invalid);
        database.Bind(2,std::string("grid-group"));
        database.StepOnce();
        database.Finalize();
        if(radius.is_string())
            EXPECT_THROW(repository.LoadModel("grid-group"),boost::system::system_error);
        else
            EXPECT_THROW(repository.LoadModel("grid-group"),std::invalid_argument);
    }
}

TEST(PureHaloSupportExclusionTest, SingletonAndEmptyChargeSummariesRoundTripWithoutInference)
{
    auto fixture=WorkflowFixture(true);
    FitOptions options; options.quiet_mode=true;
    core::detail::RunPotentialFittingWorkflowForSelection(fixture.map,fixture.model,options);
    const auto keys=fixture.model.GetAnalysisView().CollectAtomGroupKeys();
    const command_test::ScopedTempDir directory{"unavailable_group_charge"};
    DataRepository repository(directory.path()/"model.sqlite");
    for(int mode=0;mode<3;++mode)
    {
        if(mode)
        {
            std::vector<std::pair<int,PostJointLocalResult>> locals;
            for(const auto * atom:fixture.model.GetSelectedAtoms())
            {
                auto local=*AtomLocalPotentialView::For(*atom).GetPostJointLocalResult();
                local.status=mode==1 ? EvidenceStatus::Unavailable : EvidenceStatus::Ineligible;
                local.reason="test-no-group-measurement"; local.information.reset();
                locals.emplace_back(atom->GetSerialID(),std::move(local));
            }
            fixture.model.EditAnalysis().ApplyPostJointLocalResultsBatch(std::move(locals));
            core::detail::RunGroupingStage(fixture.model,options);
        }
        if(mode==2)
            for(const auto key:keys)
            {
                auto summary=*fixture.model.GetAnalysisView().GetGroupParameterSummary(key);
                summary.status=EvidenceStatus::Ineligible;
                fixture.model.EditAnalysis().ApplyAtomGroupParameterSummary(key,std::move(summary));
            }
        ASSERT_NO_THROW(repository.SaveModel(fixture.model,"unavailable"));
        const auto loaded=repository.LoadModel("unavailable");
        for(const auto key:keys)
        {
            const auto summary=loaded->GetAnalysisView().GetGroupParameterSummary(key);
            ASSERT_TRUE(summary); EXPECT_FALSE(summary->inference);
            EXPECT_FALSE(loaded->GetAnalysisView().HasAtomGroupPrior(key));
            if(mode==0 && summary->eligible_count==1)
            {
                ASSERT_TRUE(summary->descriptive_mean); ASSERT_TRUE(summary->descriptive_charge_median);
                const auto id=summary->member_ids.front();
                const auto & joint=AtomLocalPotentialView::For(*loaded->FindAtomPtr(id)).GetJointStageModel();
                EXPECT_DOUBLE_EQ(*summary->descriptive_charge_median,joint.GetOffset());
                EXPECT_DOUBLE_EQ(summary->descriptive_mean->GetOffset(),joint.GetOffset());
                EXPECT_EQ(summary->reason,"single-member");
            }
            else
            {
                EXPECT_EQ(summary->eligible_count,0u);
                EXPECT_FALSE(summary->descriptive_charge_median); EXPECT_FALSE(summary->descriptive_mean);
                EXPECT_EQ(summary->reason,"no-eligible-post-joint-local-results");
            }
            EXPECT_EQ(summary->status,mode==2 ? EvidenceStatus::Ineligible : EvidenceStatus::Unavailable);
        }
    }
}

TEST(PureHaloSupportExclusionTest, NonpositiveGridCorrectionsAreNotFailuresOrPhantomSolverRows)
{
    auto fixture=BoundaryFixture();
    auto values=std::make_unique<double[]>(fixture.map.GetMapValueArraySize());
    std::fill_n(values.get(),fixture.map.GetMapValueArraySize(),-1.);
    fixture.map.SetMapValueArray(std::move(values));
    const auto problem=BuildJointProblem(fixture.map,fixture.model);
    const auto snapshot=QualifiedReconstructionSnapshot(problem,fixture.model);
    fixture.model.EditAnalysis().ApplyJointStageEstimates(
        data_internal::BuildJointStageEstimates(snapshot, "reconstruction-only-run"));
    const auto context=postprocessing_test::MakeJointPostprocessingContext(fixture.map,fixture.model,problem,snapshot);
    const auto peeling=context.BuildPostFitPeelingBatch(std::vector<std::size_t>{0}).front().second;
    FitOptions options; options.quiet_mode=true;
    core::detail::JointPostprocessingMetrics metrics;
    const auto result=core::detail::FitPostJointLocalTarget(context,fixture.model,1,peeling,options,metrics);
    EXPECT_EQ(result.status,EvidenceStatus::Unavailable);
    EXPECT_EQ(result.reason,"insufficient-positive-responses");
    EXPECT_EQ(result.corrected_sample_count,peeling.samples.size());
    EXPECT_EQ(result.positive_sample_count,0u);
    EXPECT_EQ(result.effective_sample_count,0u);
    EXPECT_TRUE(result.sample_failures.empty());
    EXPECT_FALSE(result.information);
    auto editor=fixture.model.EditAnalysis();
    const auto & atom=*fixture.model.FindAtomPtr(1);
    const auto view=AtomLocalPotentialView::For(atom);
    editor.SetAtomPostFitPeeling(atom,peeling);
    EXPECT_NO_THROW(editor.SetAtomPostJointLocalResult(atom,result));
    postprocessing_test::ExpectSameGridPeeling(peeling,view);

    // Exercise a failed own-charge correction with the same qualified peeling pairs.
    auto endpoint=view.GetJointStageEstimate();
    endpoint.point=endpoint.point->WithOffset(std::numeric_limits<double>::max());
    editor.SetAtomJointStageEstimate(atom,endpoint);
    editor.SetAtomPostFitPeeling(atom,peeling);
    const auto failed=core::detail::FitPostJointLocalTarget(context,fixture.model,1,peeling,options,metrics);
    EXPECT_EQ(failed.status,EvidenceStatus::Unavailable);
    EXPECT_TRUE(std::any_of(failed.sample_failures.begin(),failed.sample_failures.end(),[](const auto & sample) {
        return sample.reason=="nonfinite-fixed-charge-response";
    }));
    EXPECT_NO_THROW(editor.SetAtomPostJointLocalResult(atom,failed));
    postprocessing_test::ExpectSameGridPeeling(peeling,view);
}

TEST(PureHaloSupportExclusionTest, CoarseGridEqualRadiusObservationsFailIndependentLocalRank)
{
    auto fixture=BoundaryFixture();
    MapObject map({2,2,2},{1.,1.,1.},{-.5,-.5,-.5});
    auto values=std::make_unique<double[]>(8);
    std::fill_n(values.get(),8,1.);
    map.SetMapValueArray(std::move(values));
    const auto problem=BuildJointProblem(map,fixture.model);
    // Controlled endpoint evidence isolates Local qualification from the JCE solver.
    const auto snapshot=QualifiedReconstructionSnapshot(problem,fixture.model);
    fixture.model.EditAnalysis().ApplyJointStageEstimates(
        data_internal::BuildJointStageEstimates(snapshot, "coarse-grid"));
    const auto context=postprocessing_test::MakeJointPostprocessingContext(map,fixture.model,problem,snapshot);
    const auto peeling=context.BuildPostFitPeelingBatch(std::vector<std::size_t>{0}).front().second;
    FitOptions options; options.quiet_mode=true;
    core::detail::JointPostprocessingMetrics metrics;
    const auto result=core::detail::FitPostJointLocalTarget(context,fixture.model,1,peeling,options,metrics);
    EXPECT_EQ(result.sample_count,8u); EXPECT_EQ(result.effective_sample_count,8u);
    EXPECT_EQ(result.status,EvidenceStatus::Unavailable);
    EXPECT_EQ(result.reason,"rank-deficient-local-design");
    EXPECT_FALSE(result.information);
}

TEST(PureHaloSupportExclusionTest, TransferredHaloWorkspaceCannotHideForeignReconstruction)
{
    auto fixture=BoundaryFixture();
    const auto problem=BuildJointProblem(fixture.map,fixture.model);
    auto snapshot=QualifiedReconstructionSnapshot(problem,fixture.model);
    auto workspace=core::detail::BuildContributorReconstruction(fixture.model,problem,snapshot,"reconstruction-only-run");
    snapshot.contributor_reconstruction=workspace.TakeSnapshot();
    snapshot.contributor_reconstruction->replacements.front().amplitude+=1.;
    fixture.model.EditAnalysis().ApplyJointStageEstimates(
        data_internal::BuildJointStageEstimates(snapshot, "reconstruction-only-run"));
    const auto context=postprocessing_test::MakeJointPostprocessingContext(
        fixture.map,fixture.model,problem,snapshot,nullptr,&workspace);
    EXPECT_THROW(context.BuildPostFitPeelingBatch(std::vector<std::size_t>{0}),std::invalid_argument);
}

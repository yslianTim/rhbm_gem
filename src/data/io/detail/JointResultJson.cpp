#include "JointResultJson.hpp"
#include "PersistenceSchema.hpp"
#include "core/estimator/joint_component/ConvergenceCriteria.hpp"
#include "core/estimator/joint_component/TargetEvidence.hpp"
#include "core/estimator/joint_component/WidthBounds.hpp"
#include "core/estimator/joint_component/ContributorReconstruction.hpp"
#include <boost/json.hpp>
#include <rhbm_gem/utils/hrl/RHBMTypes.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace rhbm_gem::joint_result_io {
namespace j = boost::json;
std::string_view StatusText(JointCheckStatus status)
{
    switch (status)
    {
    case JointCheckStatus::Passed: return "passed";
    case JointCheckStatus::Failed: return "failed";
    case JointCheckStatus::Unavailable: return "unavailable";
    case JointCheckStatus::NotRun: return "not-run";
    }
    throw std::invalid_argument("Invalid joint check status.");
}
namespace {
using Object = j::object;
void RequireOnlyKeys(const Object &,std::initializer_list<const char *>,const char *,
    std::initializer_list<const char *> optional_keys={});
template<class T> T Read(const Object & o, const char * key) {return j::value_to<T>(o.at(key));}
JointCheckStatus Status(const j::value & v)
{
    const auto text=j::value_to<std::string>(v);
    for (auto status:{JointCheckStatus::Passed,JointCheckStatus::Failed,JointCheckStatus::Unavailable,JointCheckStatus::NotRun})
        if (StatusText(status)==text) return status;
    throw std::invalid_argument("Invalid saved joint check status: "+text);
}
const char * ScopeText(JointEvidenceScope scope)
{
    switch (scope)
    {
    case JointEvidenceScope::ComponentLocal: return "component-local";
    case JointEvidenceScope::AssembledGlobal: return "assembled-global";
    }
    throw std::invalid_argument("Invalid joint evidence scope.");
}
JointEvidenceScope Scope(const Object & o)
{
    const auto s=Read<std::string>(o,"scope");
    if(s=="component-local") return JointEvidenceScope::ComponentLocal;
    if(s=="assembled-global") return JointEvidenceScope::AssembledGlobal;
    throw std::invalid_argument("Invalid saved joint evidence scope: "+s);
}
const char * ReconstructionSourceText(ReconstructionSource source)
{
    if(source==ReconstructionSource::GeometryLocalFittingMedian) return "geometry-local-fitting-median";
    if(source==ReconstructionSource::Unavailable) return "unavailable";
    throw std::invalid_argument("Invalid contributor replacement source.");
}
ReconstructionSource ReconstructionSourceValue(const j::value & value)
{
    const auto text=j::value_to<std::string>(value);
    if(text=="unavailable") return ReconstructionSource::Unavailable;
    if(text=="geometry-local-fitting-median")
        return ReconstructionSource::GeometryLocalFittingMedian;
    throw std::invalid_argument("Invalid contributor replacement source.");
}
j::value Number(std::optional<double> x)
{
    if(x && !std::isfinite(*x)) throw std::invalid_argument("Nonfinite joint result number.");
    return x ? j::value(*x) : j::value(nullptr);
}
std::optional<double> OptionalNumber(const j::value & v)
{return v.is_null() ? std::nullopt : std::optional<double>(j::value_to<double>(v));}
j::value OptionalBoolean(std::optional<bool> value)
{return value ? j::value(*value) : j::value(nullptr);}
std::optional<bool> ReadOptionalBoolean(const j::value & value)
{return value.is_null() ? std::nullopt : std::optional<bool>(j::value_to<bool>(value));}
const char * QualificationText(RHBMSolveQualification qualification)
{
    switch(qualification)
    {
    case RHBMSolveQualification::NativeSuccess: return "NativeSuccess";
    case RHBMSolveQualification::RefinedSuccess: return "RefinedSuccess";
    case RHBMSolveQualification::Unqualified: return "Unqualified";
    }
    throw std::invalid_argument("Invalid InitialStage solve qualification.");
}
RHBMSolveQualification Qualification(const j::value & value)
{
    const auto text=j::value_to<std::string>(value);
    if(text=="NativeSuccess") return RHBMSolveQualification::NativeSuccess;
    if(text=="RefinedSuccess") return RHBMSolveQualification::RefinedSuccess;
    if(text=="Unqualified") return RHBMSolveQualification::Unqualified;
    throw std::invalid_argument("Invalid saved InitialStage solve qualification.");
}
j::value EndpointRefinement(const RHBMEndpointRefinementDiagnostics & r)
{
    j::value coordinates=nullptr;
    if(r.relative_coordinate_difference)
        coordinates=j::array{(*r.relative_coordinate_difference)[0],(*r.relative_coordinate_difference)[1],
            (*r.relative_coordinate_difference)[2]};
    return Object{{"accepted",r.accepted},{"reason",r.reason},
        {"candidate_equation_evaluations",r.candidate_equation_evaluations},
        {"reference_updates",r.reference_updates},{"reference_stop",r.reference_stop},
        {"original_residual",Number(r.original_residual)},{"candidate_residual",Number(r.candidate_residual)},
        {"reference_residual",Number(r.reference_residual)},{"relative_coordinate_difference",std::move(coordinates)},
        {"weight_max_difference",Number(r.weight_max_difference)},
        {"floor_masks_equal",OptionalBoolean(r.floor_masks_equal)}};
}
RHBMEndpointRefinementDiagnostics ReadEndpointRefinement(const j::value & value)
{
    const auto & o=value.as_object(); RHBMEndpointRefinementDiagnostics r;
    r.accepted=Read<bool>(o,"accepted"); r.reason=Read<std::string>(o,"reason");
    r.candidate_equation_evaluations=Read<int>(o,"candidate_equation_evaluations");
    r.reference_updates=Read<int>(o,"reference_updates"); r.reference_stop=Read<std::string>(o,"reference_stop");
    r.original_residual=OptionalNumber(o.at("original_residual"));
    r.candidate_residual=OptionalNumber(o.at("candidate_residual"));
    r.reference_residual=OptionalNumber(o.at("reference_residual"));
    if(!o.at("relative_coordinate_difference").is_null())
    {
        const auto & a=o.at("relative_coordinate_difference").as_array();
        if(a.size()!=3) throw std::invalid_argument("Invalid endpoint refinement coordinate shape.");
        r.relative_coordinate_difference=std::array<double,3>{j::value_to<double>(a[0]),
            j::value_to<double>(a[1]),j::value_to<double>(a[2])};
    }
    r.weight_max_difference=OptionalNumber(o.at("weight_max_difference"));
    r.floor_masks_equal=ReadOptionalBoolean(o.at("floor_masks_equal"));
    return r;
}
j::value FailedOnlyRecovery(const RHBMFailedOnlyRecoveryDiagnostics & r)
{
    j::value endpoint=nullptr, retry=nullptr;
    if(r.endpoint_refinement) endpoint=EndpointRefinement(*r.endpoint_refinement);
    if(r.bounded_native_retry)
    {
        const auto & value=*r.bounded_native_retry;
        retry=Object{{"max_iterations",value.max_iterations},{"native_status",value.native_status ? j::value(*value.native_status) : j::value(nullptr)},
            {"iterations",value.iterations},{"squared_beta_change",Number(value.squared_beta_change)},
            {"relative_variance_change",Number(value.relative_variance_change)},
            {"equation_residual",Number(value.equation_residual)},{"seconds",value.seconds}};
    }
    return Object{{"accepted",r.accepted},{"reason",r.reason},
        {"endpoint_refinement_seconds",r.endpoint_refinement_seconds},
        {"endpoint_refinement",std::move(endpoint)},{"bounded_native_retry",std::move(retry)}};
}
RHBMFailedOnlyRecoveryDiagnostics ReadFailedOnlyRecovery(const j::value & value)
{
    const auto & o=value.as_object(); RHBMFailedOnlyRecoveryDiagnostics r;
    r.accepted=Read<bool>(o,"accepted"); r.reason=Read<std::string>(o,"reason");
    r.endpoint_refinement_seconds=Read<double>(o,"endpoint_refinement_seconds");
    if(!o.at("endpoint_refinement").is_null()) r.endpoint_refinement=ReadEndpointRefinement(o.at("endpoint_refinement"));
    if(!o.at("bounded_native_retry").is_null())
    {
        const auto & retry=o.at("bounded_native_retry").as_object(); RHBMNativeRetryDiagnostics x;
        x.max_iterations=Read<int>(retry,"max_iterations");
        if(!retry.at("native_status").is_null()) x.native_status=Read<int>(retry,"native_status");
        x.iterations=Read<int>(retry,"iterations"); x.squared_beta_change=OptionalNumber(retry.at("squared_beta_change"));
        x.relative_variance_change=OptionalNumber(retry.at("relative_variance_change"));
        x.equation_residual=OptionalNumber(retry.at("equation_residual")); x.seconds=Read<double>(retry,"seconds");
        r.bounded_native_retry=std::move(x);
    }
    return r;
}
// Initialization diagnostics may contain failed/nonfinite estimates. These are
// explicitly null on disk; a decoded null remains unavailable (NaN), never zero.
template<class Range> j::array Diagnostics(const Range & values)
{
    j::array out;
    for(double x:values) out.push_back(std::isfinite(x) ? j::value(x) : j::value(nullptr));
    return out;
}
std::vector<double> DiagnosticValues(const j::value & v)
{
    std::vector<double> out;
    for(const auto & x:v.as_array()) out.push_back(x.is_null() ? std::numeric_limits<double>::quiet_NaN() : j::value_to<double>(x));
    return out;
}
Object State(const JointState & x)
{
    return {{"ac",j::value_from(x.ac)},{"tau",j::value_from(x.tau)},{"log_tau",j::value_from(x.log_tau)},
        {"eta_gradient",j::value_from(x.eta_gradient)},{"objective",x.objective}};
}
JointState ReadState(const j::value & v)
{
    const auto & o=v.as_object();
    return {Read<std::vector<double>>(o,"ac"),Read<std::vector<double>>(o,"tau"),
        Read<std::vector<double>>(o,"log_tau"),Read<std::vector<double>>(o,"eta_gradient"),
        Read<double>(o,"objective")};
}
j::value OptionalState(const std::optional<JointState> & x) {return x ? j::value(State(*x)) : j::value(nullptr);}
const char * CandidateStatusText(const JointCandidateDiagnostic & x)
{return x.certification_status==JointCheckStatus::Passed ? "certified" : "uncertified";}
Object CandidateDiagnostic(const JointCandidateDiagnostic & x)
{
    const auto & strict=core::joint_component::StrictJointConvergenceCriteria;
    Object out{{"candidate_status",CandidateStatusText(x)},
        {"candidate_available",x.candidate_available},
        {"candidate_eta",j::value_from(x.candidate_eta)},
        {"candidate_ac",j::value_from(x.candidate_ac)},
        {"candidate_objective",Number(x.candidate_objective)},
        {"candidate_ac_kkt",Number(x.candidate_ac_kkt)},
        {"candidate_eta_gradient_inf_norm",Number(x.candidate_eta_gradient_inf_norm)},
        {"convergence_criteria_id",x.convergence_criteria_id.empty() ? "strict-v2" : x.convergence_criteria_id},
        {"global_ac_kkt_threshold",x.global_ac_kkt_threshold.value_or(strict.global_ac_kkt)},
        {"global_eta_gradient_threshold",x.global_eta_gradient_threshold.value_or(strict.global_eta_gradient)},
        {"candidate_feasible",x.candidate_feasible ? j::value(*x.candidate_feasible) : j::value(nullptr)},
        {"certification_status",StatusText(x.certification_status)},
        {"endpoint_verification_status",StatusText(x.endpoint_verification_status)},
        {"numerical_qualification_status",StatusText(x.numerical_qualification_status)},
        {"verification_reason",x.verification_reason},
        {"resource_limit_reason",x.resource_limit_reason}};
    return out;
}
std::optional<JointCandidateDiagnostic> ReadCandidateDiagnostic(const j::value & value)
{
    if(value.is_null()) return {};
    const auto & o=value.as_object(); JointCandidateDiagnostic x;
    x.candidate_available=Read<bool>(o,"candidate_available");
    x.candidate_eta=Read<std::vector<double>>(o,"candidate_eta");
    x.candidate_ac=Read<std::vector<double>>(o,"candidate_ac");
    x.candidate_objective=OptionalNumber(o.at("candidate_objective"));
    x.candidate_ac_kkt=OptionalNumber(o.at("candidate_ac_kkt"));
    x.candidate_eta_gradient_inf_norm=OptionalNumber(o.at("candidate_eta_gradient_inf_norm"));
    x.convergence_criteria_id=Read<std::string>(o,"convergence_criteria_id");
    x.global_ac_kkt_threshold=Read<double>(o,"global_ac_kkt_threshold");
    x.global_eta_gradient_threshold=Read<double>(o,"global_eta_gradient_threshold");
    x.candidate_feasible=o.at("candidate_feasible").is_null() ? std::nullopt :
        std::optional<bool>(Read<bool>(o,"candidate_feasible"));
    x.certification_status=Status(o.at("certification_status"));
    x.endpoint_verification_status=Status(o.at("endpoint_verification_status"));
    x.numerical_qualification_status=Status(o.at("numerical_qualification_status"));
    x.verification_reason=Read<std::string>(o,"verification_reason");
    x.resource_limit_reason=Read<std::string>(o,"resource_limit_reason");
    const auto candidate_status=Read<std::string>(o,"candidate_status");
    if(candidate_status!=CandidateStatusText(x))
        throw std::invalid_argument("Invalid saved joint candidate status: "+candidate_status);
    return x;
}

j::array Checks(const std::vector<JointCheck> & values)
{
    j::array out;
    for(const auto & x:values) out.emplace_back(Object{{"name",x.name},{"scope",ScopeText(x.scope)},
        {"status",StatusText(x.status)},{"value",Number(x.value)},{"threshold",Number(x.threshold)},{"reason",x.reason}});
    return out;
}
std::vector<JointCheck> ReadChecks(const j::value & v)
{
    std::vector<JointCheck> out;
    for(const auto & item:v.as_array())
    {
        const auto & o=item.as_object();
        RequireOnlyKeys(o,{"name","scope","status","value","threshold","reason"},
            "unknown current Joint evidence field");
        out.push_back({Read<std::string>(o,"name"),Status(o.at("status")),Scope(o),OptionalNumber(o.at("value")),
            OptionalNumber(o.at("threshold")),Read<std::string>(o,"reason")});
    }
    return out;
}


Object Initialization(const JointInitialization & x)
{
    j::array atoms;
    for(const auto & a:x.atoms) atoms.emplace_back(Object{{"id",a.id},{"ols",Diagnostics(a.ols)},{"mdpde",Diagnostics(a.mdpde)},
        {"alpha",std::isfinite(a.alpha) ? j::value(a.alpha) : j::value(nullptr)},{"sample_count",a.sample_count},
        { "native_status",a.native_status ? j::value(*a.native_status) : j::value(nullptr)},{"reason",a.reason},
        {"original_tau",Number(a.original_tau)},{"used_tau",Number(a.used_tau)},{"seed_source",a.seed_source},{"donor_count",a.donor_count},
        {"initial_stage_fit_qualified",a.initial_stage_fit_qualified},
        {"initial_stage_qualification",a.initial_stage_qualification ?
            j::value(QualificationText(*a.initial_stage_qualification)) : j::value(nullptr)},
        {"initial_stage_recovery",a.initial_stage_recovery ?
            FailedOnlyRecovery(*a.initial_stage_recovery) : j::value(nullptr)}});
    return {{"valid",x.valid},{"reason",x.reason},{"tau",Diagnostics(x.tau)},{"atoms",std::move(atoms)},{"data_scope",x.data_scope}};
}
JointInitialization ReadInitialization(const j::value & v)
{
    const auto & o=v.as_object(); JointInitialization x;
    RequireOnlyKeys(o,{"valid","reason","tau","atoms","data_scope"},"unknown current Joint initialization field");
    x.valid=Read<bool>(o,"valid"); x.reason=Read<std::string>(o,"reason"); x.tau=DiagnosticValues(o.at("tau"));
    x.data_scope=Read<std::string>(o,"data_scope");
    for(const auto & item:o.at("atoms").as_array())
    {
        const auto & a=item.as_object(); JointInitializationAtom atom;
        RequireOnlyKeys(a,{"id","ols","mdpde","alpha","sample_count","native_status","reason","original_tau",
            "used_tau","seed_source","donor_count","initial_stage_fit_qualified","initial_stage_qualification",
            "initial_stage_recovery"},"unknown current InitialStage initialization field");
        atom.id=Read<std::string>(a,"id"); atom.reason=Read<std::string>(a,"reason");
        const auto ols=DiagnosticValues(a.at("ols")),mdpde=DiagnosticValues(a.at("mdpde"));
        if(ols.size()!=3 || mdpde.size()!=3) throw std::invalid_argument("Invalid joint initialization dimensions.");
        std::copy(ols.begin(),ols.end(),atom.ols.begin()); std::copy(mdpde.begin(),mdpde.end(),atom.mdpde.begin());
        atom.alpha=OptionalNumber(a.at("alpha")).value_or(std::numeric_limits<double>::quiet_NaN());
        atom.sample_count=Read<std::size_t>(a,"sample_count");
        atom.initial_stage_fit_qualified=Read<bool>(a,"initial_stage_fit_qualified");
        if(!a.at("initial_stage_qualification").is_null())
            atom.initial_stage_qualification=Qualification(a.at("initial_stage_qualification"));
        if(!a.at("initial_stage_recovery").is_null())
            atom.initial_stage_recovery=ReadFailedOnlyRecovery(a.at("initial_stage_recovery"));
        atom.original_tau=OptionalNumber(a.at("original_tau")); atom.used_tau=OptionalNumber(a.at("used_tau"));
        atom.seed_source=Read<std::string>(a,"seed_source"); atom.donor_count=Read<std::size_t>(a,"donor_count");
        if(!a.at("native_status").is_null()) atom.native_status=Read<int>(a,"native_status");
        x.atoms.push_back(std::move(atom));
    }
    return x;
}
void Require(bool condition, const char * message)
{if(!condition) throw std::invalid_argument(std::string("Invalid joint result: ")+message);}
void RequireOnlyKeys(const Object & object,std::initializer_list<const char *> keys,const char * message,
    std::initializer_list<const char *> optional_keys)
{
    for(const auto key:keys) Require(object.contains(key),message);
    for(auto it=object.begin();it!=object.end();++it)
        Require(std::find(keys.begin(),keys.end(),it->key())!=keys.end() ||
            std::find(optional_keys.begin(),optional_keys.end(),it->key())!=optional_keys.end(),message);
}
bool IsSha256(const std::string & value)
{
    return value.size()==64 && std::all_of(value.begin(),value.end(),[](char c) {
        return (c>='0' && c<='9') || (c>='a' && c<='f');
    });
}
j::value OptionalText(const std::optional<std::string> & value)
{return value ? j::value(*value) : j::value(nullptr);}
std::optional<std::string> ReadOptionalText(const j::value & value)
{return value.is_null() ? std::nullopt : std::optional<std::string>(j::value_to<std::string>(value));}
j::value OptionalSize(std::optional<std::size_t> value)
{return value ? j::value(*value) : j::value(nullptr);}
std::optional<std::size_t> ReadOptionalSize(const j::value & value)
{return value.is_null() ? std::nullopt : std::optional<std::size_t>(j::value_to<std::size_t>(value));}
j::array BlockConditioning(const std::vector<JointBlockConditioning> & values)
{
    j::array out;
    for(const auto & x:values) out.emplace_back(Object{{"block_id",x.block_id},{"status",x.status},{"reason",x.reason},
        {"conditioning_classification",x.conditioning_classification},
        {"core_atoms",j::value_from(x.core_atoms)},{"core_atom_count",x.core_atom_count},
        {"affected_row_count",x.affected_row_count},{"free_ac_columns",x.free_ac_columns},
        {"active_amplitude_count",x.active_amplitude_count},{"free_ac_rank",OptionalSize(x.free_ac_rank)},
        {"projected_width_rank",OptionalSize(x.projected_width_rank)},{"profile_rank",OptionalSize(x.profile_rank)},
        {"active_width_bound_targets",OptionalSize(x.active_width_bound_targets)},
        {"workspace_peak_memory_estimate_bytes",OptionalSize(x.workspace_peak_memory_estimate_bytes)},
        {"free_ac_sigma_min",Number(x.free_ac_sigma_min)},{"free_ac_sigma_max",Number(x.free_ac_sigma_max)},
        {"free_ac_rank_threshold",Number(x.free_ac_rank_threshold)},
        {"free_ac_rank_threshold_margin_relative",Number(x.free_ac_rank_threshold_margin_relative)},
        {"local_ac_projected_kkt",Number(x.local_ac_projected_kkt)},
        {"local_projected_width_kkt",Number(x.local_projected_width_kkt)},
        {"free_ac_threshold_sensitive",OptionalBoolean(x.free_ac_threshold_sensitive)},
        {"free_ac_condition",Number(x.free_ac_condition)},{"projected_width_condition",Number(x.projected_width_condition)},
        {"projected_width_sigma_min",Number(x.projected_width_sigma_min)},
        {"projected_width_sigma_max",Number(x.projected_width_sigma_max)},
        {"projected_width_rank_threshold",Number(x.projected_width_rank_threshold)},
        {"projected_width_rank_threshold_margin_relative",Number(x.projected_width_rank_threshold_margin_relative)},
        {"projected_width_threshold_sensitive",OptionalBoolean(x.projected_width_threshold_sensitive)},
        {"profile_sigma_min",Number(x.profile_sigma_min)},{"profile_sigma_max",Number(x.profile_sigma_max)},
        {"profile_rank_threshold",Number(x.profile_rank_threshold)},
        {"profile_rank_threshold_margin_relative",Number(x.profile_rank_threshold_margin_relative)},
        {"profile_threshold_sensitive",OptionalBoolean(x.profile_threshold_sensitive)},
        {"profile_condition",Number(x.profile_condition)},{"free_ac_status",x.free_ac_status},
        {"free_ac_reason",x.free_ac_reason},{"projected_width_status",x.projected_width_status},
        {"projected_width_reason",x.projected_width_reason},{"free_ac_conditioning",x.free_ac_conditioning},
        {"projected_width_conditioning",x.projected_width_conditioning},{"profile_conditioning",x.profile_conditioning},
        {"profile_status",x.profile_status},
        {"profile_reason",x.profile_reason}});
    return out;
}
std::vector<JointBlockConditioning> ReadBlockConditioning(const j::value & value)
{
    std::vector<JointBlockConditioning> out;
    for(const auto & item:value.as_array())
    {
        const auto & o=item.as_object(); JointBlockConditioning x;
        x.block_id=Read<std::string>(o,"block_id"); x.status=Read<std::string>(o,"status");
        x.reason=Read<std::string>(o,"reason"); x.conditioning_classification=Read<std::string>(o,"conditioning_classification");
        x.core_atoms=Read<std::vector<std::size_t>>(o,"core_atoms");
        x.core_atom_count=Read<std::size_t>(o,"core_atom_count");
        x.affected_row_count=Read<std::size_t>(o,"affected_row_count");
        x.free_ac_columns=Read<std::size_t>(o,"free_ac_columns");
        x.active_amplitude_count=Read<std::size_t>(o,"active_amplitude_count");
        x.free_ac_rank=ReadOptionalSize(o.at("free_ac_rank"));
        x.projected_width_rank=ReadOptionalSize(o.at("projected_width_rank"));
        x.profile_rank=ReadOptionalSize(o.at("profile_rank"));
        x.active_width_bound_targets=ReadOptionalSize(o.at("active_width_bound_targets"));
        x.workspace_peak_memory_estimate_bytes=ReadOptionalSize(o.at("workspace_peak_memory_estimate_bytes"));
        x.free_ac_sigma_min=OptionalNumber(o.at("free_ac_sigma_min"));
        x.free_ac_sigma_max=OptionalNumber(o.at("free_ac_sigma_max"));
        x.free_ac_condition=OptionalNumber(o.at("free_ac_condition"));
        x.free_ac_rank_threshold=OptionalNumber(o.at("free_ac_rank_threshold"));
        x.free_ac_rank_threshold_margin_relative=OptionalNumber(o.at("free_ac_rank_threshold_margin_relative"));
        x.local_ac_projected_kkt=OptionalNumber(o.at("local_ac_projected_kkt"));
        x.local_projected_width_kkt=OptionalNumber(o.at("local_projected_width_kkt"));
        x.free_ac_threshold_sensitive=ReadOptionalBoolean(o.at("free_ac_threshold_sensitive"));
        x.projected_width_condition=OptionalNumber(o.at("projected_width_condition"));
        x.projected_width_sigma_min=OptionalNumber(o.at("projected_width_sigma_min"));
        x.projected_width_sigma_max=OptionalNumber(o.at("projected_width_sigma_max"));
        x.projected_width_rank_threshold=OptionalNumber(o.at("projected_width_rank_threshold"));
        x.projected_width_rank_threshold_margin_relative=OptionalNumber(o.at("projected_width_rank_threshold_margin_relative"));
        x.projected_width_threshold_sensitive=ReadOptionalBoolean(o.at("projected_width_threshold_sensitive"));
        x.profile_condition=OptionalNumber(o.at("profile_condition"));
        x.profile_sigma_min=OptionalNumber(o.at("profile_sigma_min"));
        x.profile_sigma_max=OptionalNumber(o.at("profile_sigma_max"));
        x.profile_rank_threshold=OptionalNumber(o.at("profile_rank_threshold"));
        x.profile_rank_threshold_margin_relative=OptionalNumber(o.at("profile_rank_threshold_margin_relative"));
        x.profile_threshold_sensitive=ReadOptionalBoolean(o.at("profile_threshold_sensitive"));
        x.free_ac_status=Read<std::string>(o,"free_ac_status"); x.free_ac_reason=Read<std::string>(o,"free_ac_reason");
        x.projected_width_status=Read<std::string>(o,"projected_width_status");
        x.projected_width_reason=Read<std::string>(o,"projected_width_reason");
        x.free_ac_conditioning=Read<std::string>(o,"free_ac_conditioning");
        x.projected_width_conditioning=Read<std::string>(o,"projected_width_conditioning");
        x.profile_conditioning=Read<std::string>(o,"profile_conditioning");
        x.profile_status=Read<std::string>(o,"profile_status"); x.profile_reason=Read<std::string>(o,"profile_reason");
        out.push_back(std::move(x));
    }
    return out;
}
j::value ContributorReconstructionSnapshot(const std::optional<JointContributorReconstructionSnapshot> & value)
{
    if(!value) return nullptr;
    const auto & snapshot=*value;
    j::array replacements;
    for(const auto & replacement:snapshot.replacements)
    {
        const bool available=replacement.source==ReconstructionSource::GeometryLocalFittingMedian;
        replacements.emplace_back(Object{{"contributor_index",replacement.contributor_index},
            {"atom_id",replacement.atom_id},{"role",static_cast<int>(replacement.role)},
            {"rejection_reasons",replacement.rejection_reasons},
            {"amplitude",available ? Number(replacement.amplitude) : j::value(nullptr)},
            {"width",available ? Number(replacement.width) : j::value(nullptr)},
            {"charge",available ? Number(replacement.charge) : j::value(nullptr)},
            {"source",ReconstructionSourceText(replacement.source)},
            {"donor_count",replacement.donor_count},{"joint_run_id",replacement.joint_run_id},
            {"contract",replacement.contract},{"donor_atom_ids",j::value_from(replacement.donor_atom_ids)}});
    }
    return Object{{"contract",snapshot.contract},{"joint_run_id",snapshot.joint_run_id},
        {"qualified_donor_count",snapshot.qualified_donor_count},{"replacements",std::move(replacements)},
        {"neighbor_count",snapshot.neighbor_count},{"donor_policy",snapshot.donor_policy}};
}

std::optional<JointContributorReconstructionSnapshot> ReadContributorReconstructionSnapshot(const j::value & value)
{
    if(value.is_null()) return std::nullopt;
    const auto & object=value.as_object();
    JointContributorReconstructionSnapshot snapshot;
    RequireOnlyKeys(object,{"contract","joint_run_id","qualified_donor_count","replacements",
        "neighbor_count","donor_policy"},"unknown contributor reconstruction field");
    snapshot.contract=Read<std::string>(object,"contract");
    snapshot.joint_run_id=Read<std::string>(object,"joint_run_id");
    snapshot.qualified_donor_count=Read<std::size_t>(object,"qualified_donor_count");
    snapshot.neighbor_count=Read<std::size_t>(object,"neighbor_count");
    snapshot.donor_policy=Read<std::string>(object,"donor_policy");
    for(const auto & item:object.at("replacements").as_array())
    {
        const auto & record=item.as_object();
        RequireOnlyKeys(record,{"contributor_index","atom_id","role","rejection_reasons","amplitude","width","charge",
            "source","donor_count","joint_run_id","contract","donor_atom_ids"},"unknown contributor replacement field");
        JointContributorReplacement decoded;
        decoded.contributor_index=Read<std::size_t>(record,"contributor_index");
        decoded.atom_id=Read<std::string>(record,"atom_id");
        decoded.role=static_cast<FittingRole>(Read<int>(record,"role"));
        decoded.rejection_reasons=Read<unsigned>(record,"rejection_reasons");
        decoded.source=ReconstructionSourceValue(record.at("source"));
        if(decoded.source==ReconstructionSource::GeometryLocalFittingMedian)
        {
            decoded.amplitude=Read<double>(record,"amplitude");
            decoded.width=Read<double>(record,"width");
            decoded.charge=Read<double>(record,"charge");
        }
        else if(!record.at("amplitude").is_null() || !record.at("width").is_null() || !record.at("charge").is_null())
            throw std::invalid_argument("Unavailable contributor replacement contains parameters.");
        decoded.donor_count=Read<std::size_t>(record,"donor_count");
        decoded.joint_run_id=Read<std::string>(record,"joint_run_id");
        decoded.contract=Read<std::string>(record,"contract");
        decoded.donor_atom_ids=Read<std::vector<std::string>>(record,"donor_atom_ids");
        snapshot.replacements.push_back(std::move(decoded));
    }
    return snapshot;
}
Object Units()
{
    return {{"contract","joint-kernel-map-units-v2"},{"map_value","fit-map-unit"},
        {"geometry","angstrom"},{"A","fit-map-unit*angstrom^3"},{"tau","angstrom"},
        {"C","fit-map-unit*angstrom"}};
}
} // namespace

Object Metadata(const JointAnalysisMetadata & m)
{
    j::value normalization=nullptr,software=nullptr,solver=nullptr;
    if(m.map_normalization)
    {
        const auto & n=*m.map_normalization;
        normalization=Object{{"requested",n.requested},{"applied",n.applied},{"divisor",n.divisor}};
    }
    if(m.software)
    {
        const auto & p=*m.software;
        software=Object{{"version",p.version},{"source_sha256",p.source_sha256},
            {"configuration_sha256",p.configuration_sha256},{"build_sha256",p.build_sha256}};
    }
    {
        const auto & p=*m.solver;
        solver=Object{{"search_method",p.search_method},
            {"contract_version",OptionalText(p.contract_version)},
            {"sparse_backend",OptionalText(p.sparse_backend)},
            {"bcd_core_atoms",OptionalSize(p.bcd_core_atoms)},
            {"bcd_policy_version",OptionalText(p.bcd_policy_version)},
            {"bcd_maximum_sweeps",OptionalSize(p.bcd_maximum_sweeps)},
            {"bcd_order",OptionalText(p.bcd_order)},
            {"bcd_local_search",OptionalText(p.bcd_local_search)}};
    }
    return {{"model_path",m.model_path},{"map_path",m.map_path},
        {"geometry_sha256",m.geometry_sha256},{"selection_sha256",m.selection_sha256},
        {"support_sha256",m.support_sha256},
        {"grid_size",j::value_from(m.grid_size)},{"grid_spacing",j::value_from(m.grid_spacing)},
        {"origin",j::value_from(m.origin)},{"simulation",m.simulation},
        {"map_normalization",std::move(normalization)},{"model_sha256",OptionalText(m.model_sha256)},
        {"map_sha256",OptionalText(m.map_sha256)},{"software",std::move(software)},
        {"solver",std::move(solver)},{"units",Units()}};
}
namespace {
JointAnalysisMetadata ReadMetadata(const Object & m)
{
    JointAnalysisMetadata out;
    out.model_path=Read<std::string>(m,"model_path"); out.map_path=Read<std::string>(m,"map_path");
    out.geometry_sha256=Read<std::string>(m,"geometry_sha256");
    out.selection_sha256=Read<std::string>(m,"selection_sha256");
    out.support_sha256=Read<std::string>(m,"support_sha256");
    out.grid_size=Read<std::array<int,3>>(m,"grid_size");
    out.grid_spacing=Read<std::array<double,3>>(m,"grid_spacing");
    out.origin=Read<std::array<double,3>>(m,"origin"); out.simulation=Read<bool>(m,"simulation");
    out.model_sha256=ReadOptionalText(m.at("model_sha256")); out.map_sha256=ReadOptionalText(m.at("map_sha256"));
    Require(m.at("units")==Units(),"unsupported unit contract");
    if(!m.at("map_normalization").is_null())
    {
        const auto & n=m.at("map_normalization").as_object();
        RequireOnlyKeys(n,{"requested","applied","divisor"},"unknown current map normalization field");
        out.map_normalization=JointMapNormalization{Read<bool>(n,"requested"),Read<bool>(n,"applied"),Read<double>(n,"divisor")};
    }
    if(!m.at("software").is_null())
    {
        const auto & p=m.at("software").as_object();
        RequireOnlyKeys(p,{"version","source_sha256","configuration_sha256","build_sha256"},
            "unknown current software provenance field");
        out.software=JointSoftwareProvenance{Read<std::string>(p,"version"),Read<std::string>(p,"source_sha256"),
            Read<std::string>(p,"configuration_sha256"),Read<std::string>(p,"build_sha256")};
    }
    {
        const auto & p=m.at("solver").as_object();
        RequireOnlyKeys(p,{"search_method","contract_version","sparse_backend","bcd_core_atoms",
            "bcd_policy_version","bcd_maximum_sweeps","bcd_order",
            "bcd_local_search"},"unknown current solver provenance field");
        JointSolverProvenance solver;
        solver.search_method=Read<std::string>(p,"search_method");
        solver.contract_version=ReadOptionalText(p.at("contract_version"));
        solver.sparse_backend=ReadOptionalText(p.at("sparse_backend"));
        solver.bcd_core_atoms=ReadOptionalSize(p.at("bcd_core_atoms"));
        solver.bcd_policy_version=ReadOptionalText(p.at("bcd_policy_version"));
        solver.bcd_maximum_sweeps=ReadOptionalSize(p.at("bcd_maximum_sweeps"));
        solver.bcd_order=ReadOptionalText(p.at("bcd_order"));
        solver.bcd_local_search=ReadOptionalText(p.at("bcd_local_search"));
        out.solver=std::move(solver);
    }
    return out;
}
void ValidateMetadata(const JointAnalysisMetadata & m)
{
    for(const auto * hash:{&m.model_sha256,&m.map_sha256})
        Require(!*hash || IsSha256(**hash),"invalid input SHA-256");
    for(const auto * hash:{&m.geometry_sha256,&m.selection_sha256,&m.support_sha256})
        Require(hash->empty() || IsSha256(*hash),"invalid Joint geometry or support SHA-256");
    if(m.software)
    {
        const auto & p=*m.software;
        Require(!p.version.empty() && IsSha256(p.source_sha256) && IsSha256(p.configuration_sha256) &&
            IsSha256(p.build_sha256),"invalid software provenance");
    }
    Require(m.solver.has_value(),"missing current BCD solver provenance");
    {
        const auto & p=*m.solver;
        Require(p.search_method=="gauss-seidel-bcd" &&
            p.contract_version==std::optional<std::string>{std::string(JointSolverProvenanceContractVersion)} &&
            p.sparse_backend==std::optional<std::string>{"EIGEN"} &&
            p.bcd_core_atoms==std::optional<std::size_t>{12} &&
            HasSupportedBcdSweepPolicy(p) &&
            p.bcd_order==std::optional<std::string>{"forward"} &&
            p.bcd_local_search==std::optional<std::string>{std::string(BcdBoundedLocalSearchName)},
            "invalid current BCD provenance");
    }
    if(m.map_normalization)
    {
        const auto & n=*m.map_normalization;
        Require(std::isfinite(n.divisor) && n.divisor>0,"invalid normalization divisor");
        Require(n.applied ? n.requested && !m.simulation : n.divisor==1,"inconsistent normalization");
    }
}
void ValidateState(const JointState & x,std::size_t atoms)
{
    Require(x.ac.size()==2*atoms && x.tau.size()==atoms && x.log_tau.size()==atoms && x.eta_gradient.size()==atoms,"state dimensions");
    for(const auto * values:{&x.ac,&x.tau,&x.log_tau,&x.eta_gradient})
        for(double value:*values) Require(std::isfinite(value),"nonfinite state");
    for(std::size_t atom=0;atom<atoms;++atom)
        Require(x.ac[2*atom]>=0 && x.tau[atom]>0,"infeasible target parameters");
    Require(std::isfinite(x.objective),"nonfinite objective");
}
void ValidateCandidateDiagnostic(const JointCandidateDiagnostic & x,std::size_t atoms,bool trusted_state)
{
    const auto & strict=core::joint_component::StrictJointConvergenceCriteria;
    const auto & practical=core::joint_component::PracticalJointConvergenceCriteria;
    const bool default_criteria=x.convergence_criteria_id.empty() && !x.global_ac_kkt_threshold &&
        !x.global_eta_gradient_threshold;
    const bool complete_criteria=!x.convergence_criteria_id.empty() && x.global_ac_kkt_threshold &&
        x.global_eta_gradient_threshold;
    Require(default_criteria || complete_criteria,"incomplete convergence criteria provenance");
    const auto & criteria_id=default_criteria ? std::string_view{"strict-v2"} :
        std::string_view{x.convergence_criteria_id};
    const auto ac_threshold=default_criteria ? strict.global_ac_kkt : *x.global_ac_kkt_threshold;
    const auto width_threshold=default_criteria ? strict.global_eta_gradient : *x.global_eta_gradient_threshold;
    const bool current_criteria=criteria_id=="strict-v2" || criteria_id=="practical-v2";
    Require(current_criteria,
        "invalid convergence criteria identifier");
    Require(std::isfinite(ac_threshold) && ac_threshold>0 && std::isfinite(width_threshold) && width_threshold>0,
        "invalid convergence criteria thresholds");
    if(criteria_id=="strict-v2")
        Require(ac_threshold==strict.global_ac_kkt && width_threshold==strict.global_eta_gradient,
            "strict convergence criteria do not match their identifier");
    if(criteria_id=="practical-v2")
        Require(ac_threshold==practical.global_ac_kkt && width_threshold==practical.global_eta_gradient,
            "practical convergence criteria do not match their identifier");
    Require(atoms<=std::numeric_limits<std::size_t>::max()/2,"candidate dimensions");
    if(x.candidate_available)
    {
        Require(x.candidate_eta.size()==atoms && x.candidate_ac.size()==2*atoms && x.candidate_objective,
            "candidate dimensions");
        for(double eta:x.candidate_eta)
            Require(std::isfinite(eta) && std::isfinite(std::exp(eta)) && std::exp(eta)>0,"invalid candidate width");
        for(std::size_t atom=0;atom<atoms;++atom)
            Require(std::isfinite(x.candidate_ac[2*atom]) && x.candidate_ac[2*atom]>=0 &&
                std::isfinite(x.candidate_ac[2*atom+1]),"infeasible candidate A/C");
        Require(std::isfinite(*x.candidate_objective),"nonfinite candidate objective");
    }
    else Require(x.candidate_eta.empty() && x.candidate_ac.empty() && !x.candidate_objective,
        "unavailable candidate contains parameters");
    for(const auto * value:{&x.candidate_ac_kkt,&x.candidate_eta_gradient_inf_norm})
        Require(!*value || (std::isfinite(**value) && **value>=0),"invalid candidate diagnostic value");
    Require((x.certification_status==JointCheckStatus::Passed)==trusted_state,
        "candidate certification disagrees with trusted state");
    Require((x.numerical_qualification_status==JointCheckStatus::Passed)==trusted_state,
        "candidate numerical qualification disagrees with trusted state");
    Require(x.certification_status!=JointCheckStatus::Passed || x.candidate_available,
        "certified candidate is unavailable");
    Require(x.numerical_qualification_status!=JointCheckStatus::Passed || x.candidate_available,
        "qualified candidate is unavailable");
    Require(x.endpoint_verification_status!=JointCheckStatus::Passed || x.candidate_available,
        "verified candidate is unavailable");
}
void ValidateBlockConditioning(const JointBlockConditioning & x)
{
    Require(!x.block_id.empty() && !x.status.empty() && !x.free_ac_status.empty() &&
        !x.projected_width_status.empty() && !x.profile_status.empty(),"local conditioning identity/status");
    const auto valid_conditioning_class=[](const std::string & value) {
        return value=="WellConditioned" || value=="IllConditioned" || value=="Singular" ||
            value=="ActiveFace" || value=="Unavailable" || value=="NotAssessed";
    };
    Require(valid_conditioning_class(x.conditioning_classification) &&
        valid_conditioning_class(x.free_ac_conditioning) &&
        valid_conditioning_class(x.projected_width_conditioning) &&
        valid_conditioning_class(x.profile_conditioning),"local conditioning classification");
    Require(!x.free_ac_rank || *x.free_ac_rank<=x.free_ac_columns,"local free-AC rank");
    Require(!x.projected_width_rank || *x.projected_width_rank<=x.core_atom_count,"local projected-width rank");
    Require(!x.profile_rank || *x.profile_rank<=x.core_atom_count,"local profile rank");
    Require(!x.active_width_bound_targets || *x.active_width_bound_targets<=x.core_atom_count,
        "local active width bound count");
    for(const auto * value:{&x.free_ac_sigma_min,&x.free_ac_sigma_max,&x.free_ac_condition,
        &x.free_ac_rank_threshold,&x.free_ac_rank_threshold_margin_relative,
        &x.local_ac_projected_kkt,&x.local_projected_width_kkt,
        &x.projected_width_sigma_min,&x.projected_width_sigma_max,&x.projected_width_condition,
        &x.projected_width_rank_threshold,&x.projected_width_rank_threshold_margin_relative,
        &x.profile_sigma_min,&x.profile_sigma_max,&x.profile_condition,
        &x.profile_rank_threshold,&x.profile_rank_threshold_margin_relative})
        Require(!*value || (std::isfinite(**value) && **value>=0),"local conditioning value");
}
j::value SelectionDomain(const std::optional<JointSelectionDomain> & domain)
{
    if(!domain) return nullptr;
    const auto & provenance=*domain->buffer_expansion;
    const auto buffer_expansion=Object{{"original_rows",provenance.original_rows},
        {"fit_rows",provenance.fit_rows},{"excluded_rows",provenance.excluded_rows},
        {"non_output_candidates",provenance.non_output_candidates},{"external_halos",provenance.external_halos},
        {"zero_support_halos",provenance.zero_support_halos},{"recovered_rows",provenance.recovered_rows}};
    Object out{{"contract",domain->contract},{"output_indices",j::value_from(domain->output_indices)},
        {"buffer_indices",j::value_from(domain->buffer_indices)},
        {"observation_radius",domain->observation_radius},{"support_radius",domain->support_radius},
        {"contributor_policy",domain->contributor_policy},
        {"buffer_expansion",buffer_expansion}};
    return out;
}
std::optional<JointSelectionDomain> ReadSelectionDomain(const j::value & value)
{
    if(value.is_null()) return std::nullopt;
    const auto & o=value.as_object();
    RequireOnlyKeys(o,{"contract","output_indices","buffer_indices","observation_radius","support_radius","contributor_policy",
        "buffer_expansion"},"unknown current selection domain field");
    JointSelectionDomain out;
    out.contract=Read<std::string>(o,"contract");
    out.output_indices=Read<std::vector<std::size_t>>(o,"output_indices");
    out.buffer_indices=Read<std::vector<std::size_t>>(o,"buffer_indices");
    out.observation_radius=Read<double>(o,"observation_radius");
    out.support_radius=Read<double>(o,"support_radius");
    out.contributor_policy=Read<std::string>(o,"contributor_policy");
    Require(!o.at("buffer_expansion").is_null(),"missing Buffer Expansion provenance");
    const auto & item=o.at("buffer_expansion").as_object();
    RequireOnlyKeys(item,{"original_rows","fit_rows","excluded_rows","non_output_candidates","external_halos",
        "zero_support_halos","recovered_rows"},"unknown current Buffer Expansion provenance field");
    out.buffer_expansion=JointBufferExpansionProvenance{
        Read<std::size_t>(item,"original_rows"),Read<std::size_t>(item,"fit_rows"),
        Read<std::size_t>(item,"excluded_rows"),Read<std::size_t>(item,"non_output_candidates"),
        Read<std::size_t>(item,"external_halos"),Read<std::size_t>(item,"zero_support_halos"),
        Read<std::size_t>(item,"recovered_rows")};
    return out;
}


j::value Target(const std::optional<JointTargetEvidence> & value)
{
    if(!value) return nullptr;
    const auto & t=*value; j::array point_atoms;
    for(const auto & a:t.point_atoms)
        point_atoms.emplace_back(Object{{"atom",a.atom},{"component_convergence",StatusText(a.component_convergence)},
            {"parameter_validity",StatusText(a.parameter_validity)},{"local_conditioning",a.local_conditioning},
            {"point_quality",a.point_quality},
            {"local_conditioning_blocks",j::value_from(a.local_conditioning_blocks)},
            {"reason",a.reason}});
    return Object{{"contract",t.contract},{"checks",Checks(t.checks)},
        {"point_atoms",std::move(point_atoms)},{"original_rows",t.original_rows}};
}
std::optional<JointTargetEvidence> ReadTarget(const j::value & value)
{
    if(value.is_null()) return {};
    const auto & o=value.as_object();
    RequireOnlyKeys(o,{"contract","checks","point_atoms","original_rows"},"unknown current target evidence field");
    JointTargetEvidence t;
    t.contract=Read<std::string>(o,"contract"); t.checks=ReadChecks(o.at("checks"));
    t.original_rows=Read<std::size_t>(o,"original_rows");
    for(const auto & item:o.at("point_atoms").as_array())
    {
        const auto & a=item.as_object(); JointAtomPointValidation point;
        RequireOnlyKeys(a,{"atom","component_convergence","parameter_validity","local_conditioning",
            "point_quality","local_conditioning_blocks","reason"},
            "unknown current target point field");
        point.atom=Read<std::size_t>(a,"atom");
        point.component_convergence=Status(a.at("component_convergence"));
        point.parameter_validity=Status(a.at("parameter_validity"));
        point.local_conditioning=Read<std::string>(a,"local_conditioning");
        point.point_quality=Read<std::string>(a,"point_quality");
        point.local_conditioning_blocks=Read<std::vector<std::string>>(a,"local_conditioning_blocks");
        point.reason=Read<std::string>(a,"reason"); t.point_atoms.push_back(std::move(point));
    }
    return t;
}
void ValidateTarget(const std::optional<JointTargetEvidence> & value,const std::vector<std::size_t> & expected_atoms,
    std::size_t rows,bool qualified)
{
    if(!value) return;
    const auto & t=*value;
    Require(t.contract==JointTargetPointValidationContractVersion,"target point validation contract");
    Require(t.original_rows==rows,"target validation row context");
    std::set<std::size_t> expected(expected_atoms.begin(),expected_atoms.end()),seen;
    for(const auto & point:t.point_atoms)
    {
        Require(expected.contains(point.atom) && seen.insert(point.atom).second,"point atom mapping");
        if(qualified)
            Require(point.component_convergence==JointCheckStatus::Passed &&
                point.parameter_validity==JointCheckStatus::Passed,"uncertified Joint point evidence");
        Require(point.local_conditioning=="Adequate" || point.local_conditioning=="Warning" ||
            point.local_conditioning=="Unavailable" || point.local_conditioning=="NotAssessed","point local conditioning status");
        Require(point.point_quality=="Available" || point.point_quality=="Warning" ||
            point.point_quality=="Unavailable" || point.point_quality=="NotAssessed","point quality status");
        Require(!point.reason.empty(),"point quality reason");
    }
    Require(seen==expected,"incomplete point atom evidence");
}
void Validate(const JointAnalysisResult & x)
{
    ValidateMetadata(x.metadata);
    const auto atoms=x.atom_ids.size(),rows=x.row_ids.size();
    Require(x.parameterization_contract==JointBufferExpansionParameterizationContract,
        "current Joint result requires the Buffer Expansion parameterization");
    Require(x.selection_domain && x.selection_domain->IsValid(atoms) &&
        x.selection_domain->contributor_policy==BufferExpansionContributorPolicy,
        "current Joint result requires a Buffer Expansion selection domain");
    for(const double seconds:{x.costs.construction_seconds,x.costs.initialization_seconds,x.costs.search_seconds,
        x.costs.assessment_seconds,x.costs.assembly_seconds})
        Require(std::isfinite(seconds) && seconds>=0,"invalid Joint cost timing");
    const auto & selection=*x.selection_domain;
    const auto & provenance=*selection.buffer_expansion;
    Require(atoms>0 && std::set<std::string>(x.atom_ids.begin(),x.atom_ids.end()).size()==atoms,
        "atom identities");
    Require(std::set<std::string>(x.row_ids.begin(),x.row_ids.end()).size()==rows,"row identities");
    Require(provenance.original_rows==rows,"Joint Original row provenance");
    Require(x.fitting_row_ids.size()==x.fitting_to_original_rows.size() &&
        x.fitting_row_ids.size()==provenance.fit_rows && !x.fitting_row_ids.empty(),
        "Joint fitting row dimensions");
    std::set<std::size_t> fitting_rows;
    for(std::size_t k=0;k<x.fitting_row_ids.size();++k)
    {
        const auto row=x.fitting_to_original_rows[k];
        Require(row<rows && (k==0 || x.fitting_to_original_rows[k-1]<row) &&
            fitting_rows.insert(row).second && x.fitting_row_ids[k]==x.row_ids[row],
            "Joint fitting row identity");
    }
    const auto & targets=x.fitting_to_original_contributors;
    Require(selection.MatchesFittingContributors(targets),"Joint fitting contributor role mapping");
    Require(x.available_row_mask.size()==rows,"row mask dimensions");
    for(std::size_t row=0;row<rows;++row)
        Require(!x.available_row_mask[row] || fitting_rows.contains(row),"available row outside Fitting Domain");
    Require(std::isfinite(x.observation_scale) && x.observation_scale>=1,"observation scale");
    Require(!x.objective || std::isfinite(*x.objective),"nonfinite objective");
    Require(x.initialization.data_scope=="caller-provided-widths" ||
        x.initialization.data_scope=="contributor-local-sampling-may-read-outside-target-domain","initialization data scope");
    Require((x.initialization.atoms.empty() && x.initialization.data_scope=="caller-provided-widths") ||
        x.initialization.atoms.size()==targets.size(),"initialization contributor dimensions");
    for(std::size_t i=0;i<x.initialization.atoms.size();++i)
    {
        const auto & atom=x.initialization.atoms[i];
        Require(atom.id==x.atom_ids[targets[i]] && atom.role==selection.RoleOf(targets[i]),
            "initialization atom identity or role");
        Require(!atom.original_tau || std::isfinite(*atom.original_tau),"nonfinite original initialization width provenance");
        Require(!atom.used_tau || (std::isfinite(*atom.used_tau) && *atom.used_tau>0),
            "invalid used initialization width provenance");
    }
    if(x.initialization.valid)
    {
        Require(x.initialization.tau.size()==targets.size(),"initial width dimensions");
        for(const double width:x.initialization.tau)
            Require(std::isfinite(width) && width>0,"invalid initial width");
    }
    for(const auto & check:x.evidence)
    {
        Require(!check.name.empty(),"empty Joint evidence name");
        Require(!check.value || std::isfinite(*check.value),"nonfinite Joint evidence value");
        Require(!check.threshold || std::isfinite(*check.threshold),"nonfinite Joint evidence threshold");
    }
    const auto evidence=[&](const std::vector<JointCheck> & checks,const std::string & name) -> const JointCheck * {
        const auto found=std::find_if(checks.begin(),checks.end(),[&](const auto & check){return check.name==name;});
        return found==checks.end() ? nullptr : &*found;
    };
    std::optional<double> width_bound;
    const auto * calibration=evidence(x.evidence,"global-width-calibration");
    if(calibration && calibration->status==JointCheckStatus::Passed)
    {
        const auto * coverage=evidence(x.evidence,"qualified-initial-stage-donor-coverage");
        Require(calibration && calibration->status==JointCheckStatus::Passed && calibration->value &&
            calibration->threshold && *calibration->value>0 &&
            *calibration->threshold==4.0*(*calibration->value) &&
            calibration->reason.find("global-initial-stage-q50-k4")!=std::string::npos,
            "missing global width bound provenance");
        Require(coverage && coverage->status==JointCheckStatus::Passed && coverage->value &&
            coverage->threshold && *coverage->threshold==0.95 &&
            std::isfinite(*coverage->value) && *coverage->value>=0.95 && *coverage->value<=1.0,
            "missing qualified InitialStage donor coverage");
        width_bound=calibration->threshold;
    }
    else
        Require(!x.search_completed && x.components.empty() && !x.assembled_state && !x.objective,
            "solver result is missing global width bound provenance");
    core::joint_component::WidthBounds width_interval;
    if(width_bound) width_interval.upper=std::log(*width_bound);
    if(const auto * floor=evidence(x.evidence,"global-width-lower-bound"))
    {
        if(floor->status==JointCheckStatus::NotRun)
            Require(!floor->value && !floor->threshold && !floor->reason.empty(),
                "missing reason for disabled global width lower bound");
        else
        {
            Require(floor->status==JointCheckStatus::Passed && floor->value && floor->threshold &&
                width_bound && *floor->threshold>0 && *floor->threshold<*width_bound &&
                *floor->threshold==0.25*(*floor->value) && floor->reason=="isotropic-voxel-spacing-k0.25",
                "invalid global width lower-bound provenance");
            width_interval.lower=std::log(*floor->threshold);
        }
    }
    const auto validate_bound=[&](const JointState & state) {
        if(width_interval.upper)
            for(std::size_t atom=0;atom<state.tau.size();++atom)
                Require(width_interval.ContainsWithRoundoff(state.log_tau[atom]) &&
                    width_interval.ContainsWithRoundoff(std::log(state.tau[atom])),
                    "state is outside global width interval");
    };
    if(x.assembled_state)
    {
        ValidateState(*x.assembled_state,targets.size());
        validate_bound(*x.assembled_state);
    }
    const bool qualified=IsQualifiedJointAnalysisResult(x);
    ValidateTarget(x.target_evidence,targets,rows,qualified);
    Require(!(x.runtime_convergence==JointCheckStatus::Passed) ||
        (x.initialization.valid && x.assembled_state && x.objective),
        "passed convergence evidence is missing its assembled state");
    std::set<std::size_t> used_atoms,used_rows;
    std::set<std::string> components;
    bool certified_buffer_state{};
    for(const auto & c:x.components)
    {
        Require(!c.id.empty() && components.insert(c.id).second,"component identity");
        for(const auto atom:c.atoms)
            Require(atom<atoms && IsFittingTarget(selection.RoleOf(atom)) && used_atoms.insert(atom).second,
                "component fitting contributor mapping");
        for(const auto row:c.rows)
            Require(fitting_rows.contains(row) && used_rows.insert(row).second,"component row mapping");
        Require(!c.layout || (c.layout->full_atoms==c.atoms && c.layout->informative_rows==c.rows),
            "component parameter layout");
        Require(std::isfinite(c.local_conditioning_seconds) && c.local_conditioning_seconds>=0,
            "local conditioning time");
        for(const auto & block:c.local_conditioning)
        {
            ValidateBlockConditioning(block);
            for(const auto atom:block.core_atoms)
                Require(std::binary_search(c.atoms.begin(),c.atoms.end(),atom),"local conditioning atom mapping");
        }
        ValidateTarget(c.target_evidence,c.atoms,c.rows.size(),qualified);
        if(qualified)
            Require(c.state && c.runtime_convergence==JointCheckStatus::Passed &&
                c.target_runtime_convergence==JointCheckStatus::Passed,"uncertified Joint component");
        if(c.state)
        {
            ValidateState(*c.state,c.atoms.size());
            validate_bound(*c.state);
            if(qualified)
                for(std::size_t i=0;i<c.atoms.size();++i)
                    Require(core::joint_component::ValidJointPointParameters(
                        c.state->ac[2*i],c.state->tau[i],c.state->ac[2*i+1],c.state->log_tau[i]),
                        "invalid certified Joint component point");
            if(!selection.buffer_indices.empty())
            {
                const auto buffer=selection.buffer_indices.front();
                const auto found=std::find(c.atoms.begin(),c.atoms.end(),buffer);
                if(found!=c.atoms.end())
                {
                    Require(c.runtime_convergence==JointCheckStatus::Passed &&
                        c.target_runtime_convergence==JointCheckStatus::Passed && c.target_evidence &&
                        std::any_of(c.target_evidence->point_atoms.begin(),c.target_evidence->point_atoms.end(),
                            [&](const auto & point) {
                                return point.atom==buffer && point.component_convergence==JointCheckStatus::Passed &&
                                    point.parameter_validity==JointCheckStatus::Passed;
                            }),"Buffer state lacks component certification");
                    certified_buffer_state=true;
                    if(x.assembled_state)
                    {
                        const auto local=static_cast<std::size_t>(found-c.atoms.begin());
                        const auto fitted=static_cast<std::size_t>(
                            std::lower_bound(targets.begin(),targets.end(),buffer)-targets.begin());
                        Require(c.state->log_tau[local]==x.assembled_state->log_tau[fitted] &&
                            c.state->ac[2*local]==x.assembled_state->ac[2*fitted] &&
                            c.state->ac[2*local+1]==x.assembled_state->ac[2*fitted+1],
                            "assembled Buffer parameters disagree with the certified component");
                    }
                }
            }
        }
        if(c.candidate_diagnostic)
        {
            ValidateCandidateDiagnostic(*c.candidate_diagnostic,c.atoms.size(),c.state.has_value());
            if(width_interval.upper && c.candidate_diagnostic->candidate_available &&
                c.candidate_diagnostic->candidate_feasible.value_or(false))
                for(const double eta:c.candidate_diagnostic->candidate_eta)
                    Require(width_interval.ContainsWithRoundoff(eta),"candidate is outside global width interval");
        }
    }
    if(!selection.buffer_indices.empty() && (x.search_completed || x.assembled_state))
        Require(used_atoms.contains(selection.buffer_indices.front()),"missing Buffer component");
    if(!selection.buffer_indices.empty() && x.assembled_state)
        Require(certified_buffer_state,"assembled Buffer parameters lack a certified component");
    if(qualified)
        Require(x.target_evidence && used_atoms.size()==targets.size(),"incomplete Joint point coverage");
    core::detail::ValidateSavedContributorReconstruction(x);
}
}
std::string Encode(const JointAnalysisResult & x)
{
    Validate(x);
    const auto & m=x.metadata; const auto & t=x.costs;
    j::array components;
    for(const auto & c:x.components)
    {
        Object component{
        {"id",c.id},{"stop_reason",c.stop_reason},{"atoms",j::value_from(c.atoms)},{"rows",j::value_from(c.rows)},
        {"search_completed",c.search_completed},{"search_sweeps",c.search_sweeps},
        {"first_order_stationarity_sweep",c.first_order_stationarity_sweep},
        {"confirmed_stationarity_sweep",c.confirmed_stationarity_sweep},
        {"endpoint_certification_sweep",c.endpoint_certification_sweep},
        {"profile_evaluations",c.profile_evaluations},
        {"accepted_updates",c.accepted_updates},{"native_status",c.native_status},{"state",OptionalState(c.state)},
        {"candidate_diagnostic",c.candidate_diagnostic ? j::value(CandidateDiagnostic(*c.candidate_diagnostic)) : j::value(nullptr)},
        {"evidence",Checks(c.evidence)},
        {"local_conditioning",BlockConditioning(c.local_conditioning)},
        {"local_conditioning_seconds",Number(c.local_conditioning_seconds)},
        {"local_conditioning_peak_memory_estimate_bytes",OptionalSize(c.local_conditioning_peak_memory_estimate_bytes)},
        {"runtime_convergence",StatusText(c.runtime_convergence)},
        {"target_evidence",Target(c.target_evidence)},
        {"target_runtime_convergence",StatusText(c.target_runtime_convergence)}};
        components.emplace_back(std::move(component));
    }
    Object out{{"schema_version",persistence_schema::JointResultJson},
        {"joint_run_id",x.joint_run_id},
        {"estimator","joint-components"},{"estimator_contract","guarded-joint-ls-v1"},
        {"objective_contract","parent-normalized-half-rss-v1"},{"support_contract","sphere-fma-v1"},
        {"parameterization_contract",x.parameterization_contract},{"metadata",Metadata(m)},
        {"selection_domain",SelectionDomain(x.selection_domain)},
        {"atom_ids",j::value_from(x.atom_ids)},{"row_ids",j::value_from(x.row_ids)},
        {"initialization",Initialization(x.initialization)},
        {"costs",Object{{"construction_seconds",t.construction_seconds},
            {"initialization_seconds",t.initialization_seconds},{"search_seconds",t.search_seconds},
            {"assessment_seconds",t.assessment_seconds},{"assembly_seconds",t.assembly_seconds}}},
        {"components",std::move(components)},{"assembled_state",OptionalState(x.assembled_state)},
        {"objective",Number(x.objective)},{"available_row_mask",j::value_from(x.available_row_mask)},
        {"evidence",Checks(x.evidence)},{"search_completed",x.search_completed},
        {"observation_scale",x.observation_scale},
        {"runtime_convergence",StatusText(x.runtime_convergence)},
        {"target_evidence",Target(x.target_evidence)},
        {"target_runtime_convergence",StatusText(x.target_runtime_convergence)},
        {"fitting_row_ids",j::value_from(x.fitting_row_ids)},
        {"fitting_to_original_contributors",j::value_from(x.fitting_to_original_contributors)},
        {"fitting_to_original_rows",j::value_from(x.fitting_to_original_rows)},
        {"contributor_reconstruction",ContributorReconstructionSnapshot(x.contributor_reconstruction)}};
    return j::serialize(out);
}
JointAnalysisResult DecodeCurrent(const Object & o)
{
    RequireOnlyKeys(o,{"schema_version","joint_run_id","estimator","estimator_contract","objective_contract","support_contract",
        "parameterization_contract","metadata","selection_domain","atom_ids","row_ids","fitting_row_ids",
        "fitting_to_original_contributors","fitting_to_original_rows","initialization","costs","components",
        "assembled_state","objective","available_row_mask","evidence","search_completed","observation_scale",
        "runtime_convergence","target_evidence","target_runtime_convergence",
        "contributor_reconstruction"},"unknown current Joint result field");
    const auto & metadata=o.at("metadata").as_object();
    RequireOnlyKeys(metadata,{"model_path","map_path","grid_size","grid_spacing","origin","simulation",
        "geometry_sha256","selection_sha256","support_sha256",
        "map_normalization","model_sha256","map_sha256","software","solver","units"},
        "unknown current Joint metadata field");
    RequireOnlyKeys(o.at("costs").as_object(),{"construction_seconds","initialization_seconds","search_seconds",
        "assessment_seconds","assembly_seconds"},"unknown current Joint cost field");
    JointAnalysisResult x;
    x.joint_run_id=Read<std::string>(o,"joint_run_id");
    Require(Read<std::string>(o,"estimator")=="joint-components" &&
        Read<std::string>(o,"estimator_contract")=="guarded-joint-ls-v1" &&
        Read<std::string>(o,"objective_contract")=="parent-normalized-half-rss-v1" &&
        Read<std::string>(o,"support_contract")=="sphere-fma-v1","unsupported estimator contract");
    x.parameterization_contract=Read<std::string>(o,"parameterization_contract");
    x.metadata=ReadMetadata(metadata);
    x.selection_domain=ReadSelectionDomain(o.at("selection_domain"));
    x.atom_ids=Read<std::vector<std::string>>(o,"atom_ids");
    x.row_ids=Read<std::vector<std::string>>(o,"row_ids");
    x.fitting_row_ids=Read<std::vector<std::string>>(o,"fitting_row_ids");
    x.fitting_to_original_contributors=Read<std::vector<std::size_t>>(o,"fitting_to_original_contributors");
    x.fitting_to_original_rows=Read<std::vector<std::size_t>>(o,"fitting_to_original_rows");
    x.initialization=ReadInitialization(o.at("initialization"));
    // Recover initialization roles from the canonical selection and contributor mapping.
    if(x.selection_domain && x.selection_domain->IsValid(x.atom_ids.size()) &&
        x.selection_domain->MatchesFittingContributors(x.fitting_to_original_contributors) &&
        x.initialization.atoms.size()==x.fitting_to_original_contributors.size())
        for(std::size_t i=0;i<x.initialization.atoms.size();++i)
            x.initialization.atoms[i].role=x.selection_domain->RoleOf(x.fitting_to_original_contributors[i]);
    const auto & costs=o.at("costs").as_object();
    x.costs.construction_seconds=Read<double>(costs,"construction_seconds");
    x.costs.initialization_seconds=Read<double>(costs,"initialization_seconds");
    x.costs.search_seconds=Read<double>(costs,"search_seconds");
    x.costs.assessment_seconds=Read<double>(costs,"assessment_seconds");
    x.costs.assembly_seconds=Read<double>(costs,"assembly_seconds");
    for(const auto & item:o.at("components").as_array())
    {
        const auto & c=item.as_object();
        RequireOnlyKeys(c,{"id","stop_reason","atoms","rows","search_completed","search_sweeps",
            "first_order_stationarity_sweep","confirmed_stationarity_sweep","endpoint_certification_sweep",
            "profile_evaluations","accepted_updates","native_status","state","candidate_diagnostic","evidence",
            "local_conditioning","local_conditioning_seconds","local_conditioning_peak_memory_estimate_bytes",
            "runtime_convergence","target_evidence",
            "target_runtime_convergence"},"unknown current Joint component field");
        JointAnalysisComponent component;
        component.id=Read<std::string>(c,"id");
        component.stop_reason=Read<std::string>(c,"stop_reason");
        component.atoms=Read<std::vector<std::size_t>>(c,"atoms");
        component.rows=Read<std::vector<std::size_t>>(c,"rows");
        component.search_completed=Read<bool>(c,"search_completed");
        component.search_sweeps=Read<std::size_t>(c,"search_sweeps");
        component.first_order_stationarity_sweep=Read<std::size_t>(c,"first_order_stationarity_sweep");
        component.confirmed_stationarity_sweep=Read<std::size_t>(c,"confirmed_stationarity_sweep");
        component.endpoint_certification_sweep=Read<std::size_t>(c,"endpoint_certification_sweep");
        component.profile_evaluations=Read<int>(c,"profile_evaluations");
        component.accepted_updates=Read<int>(c,"accepted_updates");
        component.native_status=Read<int>(c,"native_status");
        if(!c.at("state").is_null())
        {
            RequireOnlyKeys(c.at("state").as_object(),{"ac","tau","log_tau","eta_gradient","objective"},
                "unknown current Joint state field");
                component.state=ReadState(c.at("state"));
        }
        if(!c.at("candidate_diagnostic").is_null())
        {
            RequireOnlyKeys(c.at("candidate_diagnostic").as_object(),{"candidate_status","candidate_available",
                "candidate_eta","candidate_ac","candidate_objective","candidate_ac_kkt",
                "candidate_eta_gradient_inf_norm","convergence_criteria_id","global_ac_kkt_threshold",
                "global_eta_gradient_threshold",
                "candidate_feasible","certification_status",
                "endpoint_verification_status","numerical_qualification_status","verification_reason",
                "resource_limit_reason"},"unknown current candidate diagnostic field");
            component.candidate_diagnostic=ReadCandidateDiagnostic(c.at("candidate_diagnostic"));
        }
        component.evidence=ReadChecks(c.at("evidence"));
        component.local_conditioning=ReadBlockConditioning(c.at("local_conditioning"));
        component.local_conditioning_seconds=Read<double>(c,"local_conditioning_seconds");
        component.local_conditioning_peak_memory_estimate_bytes=
            ReadOptionalSize(c.at("local_conditioning_peak_memory_estimate_bytes"));
        component.runtime_convergence=Status(c.at("runtime_convergence"));
        component.target_evidence=ReadTarget(c.at("target_evidence"));
        component.target_runtime_convergence=Status(c.at("target_runtime_convergence"));
        x.components.push_back(std::move(component));
    }
    if(!o.at("assembled_state").is_null())
    {
        RequireOnlyKeys(o.at("assembled_state").as_object(),{"ac","tau","log_tau","eta_gradient","objective"},
            "unknown current assembled state field");
        x.assembled_state=ReadState(o.at("assembled_state"));
    }
    x.objective=OptionalNumber(o.at("objective"));
    x.available_row_mask=Read<std::vector<bool>>(o,"available_row_mask");
    x.evidence=ReadChecks(o.at("evidence"));
    x.search_completed=Read<bool>(o,"search_completed");
    x.observation_scale=Read<double>(o,"observation_scale");
    x.runtime_convergence=Status(o.at("runtime_convergence"));
    x.target_evidence=ReadTarget(o.at("target_evidence"));
    x.target_runtime_convergence=Status(o.at("target_runtime_convergence"));
    x.contributor_reconstruction=ReadContributorReconstructionSnapshot(o.at("contributor_reconstruction"));
    Validate(x);
    return x;
}
JointAnalysisResult Decode(std::string_view text,bool legacy)
{
    j::parse_options options; options.numbers=j::number_precision::precise;
    auto parsed=j::parse(text,{},options); auto & o=parsed.as_object();
    const int version=Read<int>(o,"schema_version");
    Require(version==(legacy ? 28 : persistence_schema::JointResultJson),"unsupported Joint result schema version");
    if(legacy)
    {
        auto & metadata=o.at("metadata").as_object();
        for(const auto key:{"geometry_sha256","selection_sha256","support_sha256"})
            Require(metadata.emplace(key,"").second,"unexpected v28 Joint metadata");
        const auto & saved=o.at("contributor_reconstruction");
        Require(o.emplace("joint_run_id",saved.is_null() ? std::string{} :
            Read<std::string>(saved.as_object(),"joint_run_id")).second,"unexpected v28 Joint run ID");
    }
    auto result=DecodeCurrent(o);
    if(legacy && IsQualifiedJointAnalysisResult(result) &&
        result.selection_domain->FittingCount()!=result.atom_ids.size())
        Require(result.contributor_reconstruction.has_value(),"missing v28 Halo reconstruction");
    return result;
}

std::string EncodeReconstruction(const JointAnalysisResult & result)
{
    Require(result.contributor_reconstruction.has_value(),"missing RHBM reconstruction");
    return j::serialize(ContributorReconstructionSnapshot(result.contributor_reconstruction));
}

void DecodeReconstruction(JointAnalysisResult & result,std::string_view text)
{
    j::parse_options options; options.numbers=j::number_precision::precise;
    result.contributor_reconstruction=ReadContributorReconstructionSnapshot(j::parse(text,{},options));
    Require(result.contributor_reconstruction &&
        result.contributor_reconstruction->joint_run_id==result.joint_run_id,"RHBM reconstruction run mismatch");
}
}

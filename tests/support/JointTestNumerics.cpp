#include "support/JointTestNumerics.hpp"
#include "support/JointRuntimeJson.hpp"
#include "core/estimator/joint_component/CompactSvd.hpp"
#include "core/estimator/joint_component/TiledQR.hpp"
#include <algorithm>
#include <cmath>
#include <chrono>

namespace joint_component_test::matched::joint_component {
namespace {
namespace j=boost::json;
using Matrix=Eigen::MatrixXd;
using Vector=Eigen::VectorXd;
double Seconds(std::chrono::steady_clock::time_point start)
{return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();}
runtime::Assessment AssessProfile(const Domain & domain,runtime::VectorRef y,const Vector & eta,
    const EvaluationContext & context)
{
    const auto memory=runtime::EndpointVerificationMemoryEstimate(domain,y,context);
    if(memory.status!=runtime::MemoryStatus::Pass)
    {
        runtime::Assessment assessment; assessment.primary.eta=eta;
        assessment.primary.reason="resource-limit:endpoint-verification:"+memory.reason;
        assessment.failure=assessment.primary.reason; assessment.verification_memory_estimate=memory;
        return assessment;
    }
    if(memory.estimated_peak_bytes>memory.budget_bytes/2) runtime::LogMemoryEstimate(memory);
    const auto primary_started=std::chrono::steady_clock::now();
    const auto endpoint=runtime::EvaluateProfile(domain,y,eta,&context);
    const double primary_seconds=Seconds(primary_started);
    const auto replay_started=std::chrono::steady_clock::now();
    const auto replay=runtime::CheckIndependentReplay(domain,y,endpoint,context);
    const double replay_seconds=Seconds(replay_started);
    auto assessment=runtime::VerifyJointEndpoint(domain,y,endpoint,replay,context);
    assessment.verification_memory_estimate=memory;
    assessment.primary_endpoint_seconds=primary_seconds;
    assessment.independent_replay_seconds=replay_seconds;
    return assessment;
}

}

Domain::Domain(const unique_grid::Grid & grid,const std::vector<Atom> & geometry)
    :runtime::Domain(static_cast<Eigen::Index>(grid.voxels.size()),std::vector<std::vector<Support>>(geometry.size()))
{
    std::vector<std::vector<Support>> support(geometry.size());
    for (std::size_t a=0;a<geometry.size();++a) for (Eigen::Index p=0;p<rows;++p)
    {
        const double square=SquareDistance(grid.voxels[static_cast<std::size_t>(p)].position,geometry[a].position);
        if (square<=2.5*2.5) support[a].push_back({p,square});
    }
    static_cast<runtime::Domain &>(*this)=runtime::Domain(rows,std::move(support));
}

Evaluation::Evaluation(runtime::Evaluation e):runtime::Evaluation(std::move(e)),certificate(runtime_json::Certificate(runtime::Evaluation::certificate)) {}
Evaluation Evaluate(const Domain & d,const Vector & y,const Vector & eta,const EvaluationContext * c)
{return Evaluation(runtime::EvaluateProfile(d,y,eta,c));}
Evaluation AtState(const Domain & d,const Vector & y,const Vector & eta,const Vector & beta,const EvaluationContext & c)
{return Evaluation(runtime::EvaluateState(d,y,eta,beta,c));}
runtime::Spectrum SparseSpectrum(Sparse x,const RankPolicy & policy,Eigen::Index columns,bool normalize)
{
    runtime::Spectrum out; out.rows=policy.rows; out.columns=columns; out.full_design_columns=columns;
    if(x.cols()==0) {out.available=false; out.reason="empty-matrix"; return out;}
    if(x.rows()==0) {out.reason="unobserved-columns"; return out;}
    out.column_norms.resize(x.cols());
    for(Eigen::Index k=0;k<x.cols();++k)
    {
        out.column_norms(k)=x.col(k).norm();
        if(normalize && out.column_norms(k)>0) x.col(k)/=out.column_norms(k);
    }
    runtime::TiledQR reduced(x.cols(),0);
    for(Eigen::Index first=0;first<x.rows();first+=runtime::derivative_tile_rows)
    {
        const auto count=std::min(runtime::derivative_tile_rows,x.rows()-first);
        reduced.Append(Matrix(x.middleRows(first,count)),Matrix(count,0));
    }
    const auto svd=runtime::EvaluateRank(reduced.r,{policy,columns,-1,runtime::RankBoundary::StrictGreater});
    if(!svd.valid) {out.available=false; out.reason="spectrum-factorization-failed"; return out;}
    out.singular_values=svd.singular_values; out.rank=svd.rank; out.threshold=svd.threshold;
    out.minimum=out.singular_values(out.singular_values.size()-1);
    out.condition=out.singular_values(0)/out.minimum;
    return out;
}
j::object MatrixSpectrum(const Sparse & x,const RankPolicy & p,Eigen::Index columns,bool normalize)
{return runtime_json::MatrixSpectrum(SparseSpectrum(x,p,columns,normalize));}
j::object MatrixSpectrum(const Matrix & x,const RankPolicy & p,Eigen::Index columns,bool normalize)
{return runtime_json::MatrixSpectrum(DenseSpectrum(x,p,columns,normalize));}
Vector LocalCorrection(const Evaluation & e,const Differential & d,const EvaluationContext & c,double threshold)
{return DenseLocalCorrection(e,d,c,threshold);}
Differential Differentiate(const Evaluation & e,double scale,const EvaluationContext * c,double threshold)
{return MaterializeDerivative(e,scale,c,threshold);}
j::object Trust(const Domain & d,const Vector & y,const Evaluation & e,const EvaluationContext * c)
{
    const auto fallback=c ? EvaluationContext{} : MakeContext(y,static_cast<Eigen::Index>(d.atoms.size()));
    const auto replay=runtime::CheckIndependentReplay(d,y,e,c ? *c : fallback);
    return runtime_json::Trust(runtime::CheckTrust(e,replay));
}
j::object Fit(const Domain & domain,const Vector & y,const Vector & initial_tau,const EvaluationContext * provided)
{
    auto context=provided ? *provided : MakeContext(y,static_cast<Eigen::Index>(domain.atoms.size()));
    if(!context.width_bounds.upper)
    {
        double maximum_initial_width{};
        for(const double width:initial_tau)
            if(std::isfinite(width) && width>maximum_initial_width) maximum_initial_width=width;
        if(!(maximum_initial_width>0.0)) maximum_initial_width=1.0;
        context.width_bounds.upper=std::log(4.0*maximum_initial_width);
    }
    const auto start=std::chrono::steady_clock::now();
    const auto search=runtime::SearchProfile(domain,y,initial_tau,context);
    auto out=runtime_json::Search(search,context,y.size());
    auto assessment=runtime_json::Assessment(AssessProfile(domain,y,search.eta,context));
    for(auto & field:assessment) out[field.key()]=std::move(field.value());
    out["seconds"]=Seconds(start); return out;
}

} // namespace joint_component_test::matched::joint_component

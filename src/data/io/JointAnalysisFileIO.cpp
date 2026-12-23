#include <rhbm_gem/data/io/JointAnalysisFileIO.hpp>
#include "detail/JointResultJson.hpp"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

namespace rhbm_gem {
namespace {
std::string CsvText(const std::string & text)
{
    std::string result="\"";
    for(char c:text) {if(c=='"') result+='"'; result+=c;}
    return result+'"';
}
}
void WriteJointAnalysisResult(const JointAnalysisResult & result,
    const std::filesystem::path & json_path, const std::filesystem::path & csv_path)
{
    const auto json=joint_result_io::Encode(result);
    try
    {
        std::ofstream json_file,csv_file;
        json_file.exceptions(std::ios::failbit|std::ios::badbit);
        csv_file.exceptions(std::ios::failbit|std::ios::badbit);
        json_file.open(json_path); csv_file.open(csv_path);
        json_file << json << '\n';
        csv_file << "AtomID,ComponentID,A,tau,C,StateAvailable,SearchCompleted,StopReason,RuntimeConvergence,SelectionRole,Parameterization,ContributionGroupID,TargetRuntimeConvergence,PointQuality,ReconstructionSource,ReconstructionA,ReconstructionTau,ReconstructionC\n"
            << std::setprecision(std::numeric_limits<double>::max_digits10);

        std::vector<std::pair<const JointAnalysisComponent *,std::size_t>> mapping(result.atom_ids.size());
        for(const auto & component:result.components)
        {
            const auto & atoms=component.layout ? component.layout->full_atoms : component.atoms;
            for(std::size_t i=0;i<atoms.size();++i) mapping.at(atoms[i])={&component,i};
        }
        std::vector<const JointContributorReplacement *> reconstructions(result.atom_ids.size());
        if(result.contributor_reconstruction)
            for(const auto & halo:result.contributor_reconstruction->replacements)
                reconstructions.at(halo.contributor_index)=&halo;

        for(std::size_t atom=0;atom<result.atom_ids.size();++atom)
        {
            const auto [component,state_index]=mapping[atom];
            const auto * replacement=reconstructions[atom];
            const auto * median_halo=replacement && replacement->role==FittingRole::ExternalHalo &&
                replacement->source==ReconstructionSource::GeometryLocalFittingMedian ? replacement : nullptr;
            const auto role=result.selection_domain->RoleOf(atom);
            const bool target=IsFittingTarget(role);
            const char * selection_role=role==FittingRole::OutputTarget ? "output-target" :
                role==FittingRole::BufferTarget ? "buffer-target" : "external-halo";
            std::string point_quality="NotAssessed";
            if(component && component->target_evidence)
            {
                const auto & points=component->target_evidence->point_atoms;
                const auto point=std::find_if(points.begin(),points.end(),[&](const auto & value) {
                    return value.atom==atom;
                });
                if(point!=points.end())
                    point_quality=point->point_quality;
            }
            const bool export_point=target && component && component->state && IsQualifiedJointAnalysisResult(result);
            const char * parameterization=median_halo ? "HaloMedianReconstructed" : target ?
                export_point ? "JointEstimated" : "FittingTargetUnestimated" :
                replacement ? "HaloReconstructionUnavailable" : "HaloReconstructionNotRun";
            const std::string stop_reason=median_halo ? "geometry-local-fitting-median" : !target ?
                (replacement ? "halo-reconstruction-unavailable" : "halo-reconstruction-not-run") :
                component ? component->stop_reason : result.initialization.reason;
            const auto runtime_convergence=!target ? JointCheckStatus::NotRun :
                component ? component->runtime_convergence : JointCheckStatus::Unavailable;
            const auto target_convergence=component && target ? component->target_runtime_convergence : JointCheckStatus::NotRun;

            csv_file << CsvText(result.atom_ids[atom]) << ',' << CsvText(component ? component->id : "") << ',';
            if(export_point)
            {
                const auto & state=*component->state;
                csv_file << state.ac[2*state_index] << ',' << state.tau[state_index] << ',' << state.ac[2*state_index+1];
            }
            else csv_file << ",,";
            csv_file << ',' << export_point << ',' << (component && component->search_completed)
                << ',' << CsvText(stop_reason)
                << ',' << joint_result_io::StatusText(runtime_convergence)
                << ',' << selection_role << ',' << parameterization
                << ',' << CsvText("") << ',' << joint_result_io::StatusText(target_convergence)
                << ',' << (target ? point_quality : "NotApplicable");
            if (replacement && replacement->source==ReconstructionSource::GeometryLocalFittingMedian)
                csv_file << ",geometry-local-fitting-median," << replacement->amplitude << ','
                    << replacement->width << ',' << replacement->charge;
            else
                csv_file << (replacement ? ",unavailable,,," : ",,,,");
            csv_file << '\n';
        }
        json_file.close(); csv_file.close();
    }
    catch(const std::ios_base::failure & error)
    {
        throw std::runtime_error("Failed to export joint result to '"+json_path.string()+"' / '"+csv_path.string()+"': "+error.what());
    }
}
}

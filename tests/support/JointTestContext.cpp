#include "support/JointTestContext.hpp"
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace joint_component_test::matched::joint_component {
EvaluationContext MakeContext(const Eigen::VectorXd & y,Eigen::Index atoms)
{
    auto input=std::make_shared<rhbm_gem::core::JointProblemInput>();
    input->observations.assign(y.data(),y.data()+y.size());
    for(Eigen::Index atom=0;atom<atoms;++atom) input->atom_ids.push_back(std::to_string(atom));
    for(Eigen::Index row=0;row<y.size();++row) input->row_ids.push_back(std::to_string(row));
    return runtime::CreateContext(std::move(input));
}
std::shared_ptr<rhbm_gem::core::JointProblemInput> MakeSyntheticJointProblemInput(
    const runtime::Domain & domain,const Eigen::VectorXd & observations)
{
    if(domain.rows!=observations.size() || !observations.allFinite())
        throw std::invalid_argument("Invalid synthetic joint observations.");
    auto input=std::make_shared<rhbm_gem::core::JointProblemInput>();
    input->observations.assign(observations.data(),observations.data()+observations.size());
    input->row_ids.reserve(input->observations.size());
    for(Eigen::Index row=0;row<domain.rows;++row)
        input->row_ids.push_back("row-"+std::to_string(row));
    input->atom_ids.reserve(domain.atoms.size()); input->support.resize(domain.atoms.size());
    for(std::size_t atom=0;atom<domain.atoms.size();++atom)
    {
        input->atom_ids.push_back("atom-"+std::to_string(atom));
        for(const auto & support:domain.atoms[atom])
        {
            if(support.row<0 || support.row>=domain.rows || !std::isfinite(support.square) ||
                support.square<0 || support.square>6.25)
                throw std::invalid_argument("Invalid synthetic joint support.");
            input->support[atom].push_back({static_cast<std::size_t>(support.row),support.square});
        }
    }
    return input;
}
boost::json::object ContextEvidence(const EvaluationContext & c)
{
    namespace j=boost::json;
    j::array atoms,rows;
    for(const auto & a:c.atom_ids) atoms.emplace_back(a);
    for(const auto & r:c.row_ids) rows.emplace_back(r);
    return {{"schema_version",1},{"parent_snapshot_sha256",c.snapshot_hash},{"observation_scale",c.scale},
        {"global_rows",c.observations ? c.observations->size() : c.rank.rows},
        {"rank_rows",c.rank.rows},{"design_columns",c.rank.design_columns},{"width_columns",c.rank.width_columns},
        {"atom_ids",atoms},{"row_ids",rows},
        {"svd_threshold","epsilon * max(rank_rows, family_columns) * current_global_sigma_max"},
        {"sparse_qr_threshold","epsilon * max(rank_rows, design_columns) * maximum_normalized_column_norm"},
        {"active_set_release_factor",c.linear.release_factor},{"active_set_iteration_factor",c.linear.active_set_iteration_factor},
        {"active_set_response_norm",c.linear.release_response_norm},
        {"active_set_release_rule","factor * epsilon * max(1, norm(Z) * (parent_response_norm + norm(Z) * norm(scaled_beta)))"},
        {"profile_budget",c.profile_budget},{"accepted_update_budget",c.update_budget}};
}
} // namespace joint_component_test::matched::joint_component

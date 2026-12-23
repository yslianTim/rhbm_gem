#pragma once
#include "core/estimator/joint_component/Numerics.hpp"
#include <Eigen/Core>
#include <boost/json.hpp>
#include <memory>
#include <string>
#include <vector>

namespace joint_component_test::matched::joint_component {
namespace runtime=rhbm_gem::core::joint_component;
using runtime::RankPolicy;
using runtime::LinearPolicy;
using runtime::EvaluationContext;
EvaluationContext MakeContext(const Eigen::VectorXd &, Eigen::Index atoms);
std::shared_ptr<rhbm_gem::core::JointProblemInput> MakeSyntheticJointProblemInput(
    const runtime::Domain &, const Eigen::VectorXd & observations);
EvaluationContext MakeContext(std::shared_ptr<const rhbm_gem::core::JointProblemInput>);
boost::json::object ContextEvidence(const EvaluationContext &);
} // namespace joint_component_test::matched::joint_component

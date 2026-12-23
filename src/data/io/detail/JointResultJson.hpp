#pragma once
#include <rhbm_gem/data/object/JointAnalysisResult.hpp>
#include <string_view>
#include <boost/json/object.hpp>

namespace rhbm_gem::joint_result_io {
std::string_view StatusText(JointCheckStatus);
boost::json::object Metadata(const JointAnalysisMetadata &);
std::string Encode(const JointAnalysisResult &);
JointAnalysisResult Decode(std::string_view);
}

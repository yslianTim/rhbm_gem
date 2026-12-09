#pragma once

#include <string>

namespace rhbm_gem {
struct JointAnalysisResult;

namespace core::detail {
std::string BuildLowPassAdvice(const JointAnalysisResult & fit);
}
}

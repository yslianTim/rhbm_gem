#pragma once

namespace joint_component_test {
// The Darwin arm64 GCC 16 Release build contracts different multiply-adds
// in Eigen reductions. Select its recorded values before running the solver.
#if defined(__APPLE__) && defined(__aarch64__) && defined(__GNUC__) && !defined(__clang__) && __GNUC__ == 16 && defined(NDEBUG)
inline constexpr bool gcc16_darwin_arm64_release=true;
#else
inline constexpr bool gcc16_darwin_arm64_release=false;
#endif
}

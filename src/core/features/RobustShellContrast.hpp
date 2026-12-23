#pragma once

#include <array>
#include <map>
#include <optional>
#include <span>
#include <string>

namespace rhbm_gem {
struct JointAnalysisMetadata;
struct PostFitPeelingResult;

namespace core::features {

struct OriginalShell
{
    int serial;
    const PostFitPeelingResult * peeling;
    std::array<double, 3> center;
};

class RobustShellContrast
{
public:
    RobustShellContrast() = default;
    RobustShellContrast(const JointAnalysisMetadata & grid, std::span<const OriginalShell> output);

    std::optional<double> UnionMedian() const { return m_median; }
    std::optional<double> UnionMad() const { return m_mad; }
    std::optional<double> ForAtom(int serial, std::string & reason) const;

private:
    std::map<int, double> m_local;
    std::optional<double> m_median, m_mad;
    std::string m_reason;
};

} // namespace core::features
} // namespace rhbm_gem

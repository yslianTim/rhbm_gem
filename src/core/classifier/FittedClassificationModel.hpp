#pragma once

#include "core/classifier/FeatureTransformation.hpp"

#include <filesystem>
#include <vector>

namespace rhbm_gem::core::classifier {

inline constexpr std::array<std::string_view, 4> kClassificationClasses{"C", "N", "O", "S"};
inline constexpr std::size_t kClassificationNeighbors = 15, kClassificationCandidates = 51;
inline constexpr double kClassificationPriorAlpha = .5, kClassificationSignalWeight = .1;
inline constexpr std::string_view kClassificationModelVersion = "atom-classification-v1";
inline constexpr std::string_view kClassificationArtifactSha256 =
    "f4a0a43cd8bf1b6b4b2074f062beb647171fc9eac04774932059234e5d7073f6";

struct ClassificationReferenceIdentity
{
    std::string accession;
    int serial{};
    std::size_t label{};
};

struct FittedClassificationState
{
    std::size_t dimensions{};
    std::array<MadColumn, 5> mad;
    std::array<NonlinearColumn, 5> nonlinear;
    std::array<double, 5> metric_scales{};
    std::array<double, 4> priors{};
    std::vector<FeatureVector> references;

    FeatureVector Transform(const std::array<double, 2> & geometry, std::span<const double> signal = {}) const;
};

class FittedClassificationModel
{
public:
    static FittedClassificationModel Load(const std::filesystem::path & path);
    static FittedClassificationModel LoadBundled();

    const FittedClassificationState & FullGeometry() const { return m_full_geometry; }
    const FittedClassificationState & QualifiedGeometry() const { return m_qualified_geometry; }
    const FittedClassificationState & Integrated() const { return m_integrated; }
    std::span<const ClassificationReferenceIdentity> Identities() const { return m_identities; }

private:
    FittedClassificationModel() = default;
    FittedClassificationState m_full_geometry, m_qualified_geometry, m_integrated;
    std::vector<ClassificationReferenceIdentity> m_identities;
};

} // namespace rhbm_gem::core::classifier

#pragma once

#include "core/features/FeatureScaler.hpp"
#include "core/classifier/FeatureTransformation.hpp"

#include <boost/json/object.hpp>

#include <filesystem>
#include <vector>

namespace rhbm_gem::core::classifier {

inline constexpr std::array<std::string_view, 4> kClassificationClasses{"C", "N", "O", "S"};
inline constexpr std::size_t kClassificationNeighbors = 15, kClassificationCandidates = 51;
inline constexpr double kClassificationPriorAlpha = .5, kClassificationSignalWeight = .1;
inline constexpr std::string_view kClassificationModelVersion = "atom-classification-v1";
inline constexpr std::string_view kClassificationArtifactSha256 =
    "0b23cc1b664d70b4aa453f797bf8f0e68e2f609a821226d85322cfecbf958411";

struct ClassificationReferenceIdentity
{
    std::string accession;
    int serial{};
    std::size_t label{};
};

using ClassificationClassCounts = std::array<std::size_t, kClassificationClasses.size()>;

struct FittedClassificationState
{
    std::size_t dimensions{};
    std::array<features::MadColumn, 5> mad;
    std::array<std::optional<double>, 5> asinh_anchors;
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
    void Save(const std::filesystem::path & path) const;

    const std::string & Version() const { return m_version; }
    const std::string & ArtifactSha256() const { return m_artifact_sha256; }
    const boost::json::object & Provenance() const { return m_provenance; }
    std::vector<std::string> FeatureActivityWarnings() const;
    const ClassificationClassCounts & ClassCounts() const { return m_class_counts; }
    const FittedClassificationState & FullGeometry() const { return m_full_geometry; }
    const FittedClassificationState & QualifiedGeometry() const { return m_qualified_geometry; }
    const FittedClassificationState & Integrated() const { return m_integrated; }
    std::span<const ClassificationReferenceIdentity> Identities() const { return m_identities; }

private:
    friend class ClassificationModelTrainer;

    FittedClassificationModel() = default;
    static FittedClassificationModel Load(const std::filesystem::path & path, bool bundled);
    static ClassificationClassCounts ValidateIdentities(std::span<const ClassificationReferenceIdentity> identities);
    void ValidateGeometryActivity() const;

    std::string m_version, m_artifact_sha256;
    ClassificationClassCounts m_class_counts{};
    boost::json::object m_provenance;
    FittedClassificationState m_full_geometry, m_qualified_geometry, m_integrated;
    std::vector<ClassificationReferenceIdentity> m_identities;
};

} // namespace rhbm_gem::core::classifier

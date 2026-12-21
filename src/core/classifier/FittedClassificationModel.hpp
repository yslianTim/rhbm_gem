#pragma once

#include "core/features/FeatureScaler.hpp"
#include "core/classifier/ClassificationFeatures.hpp"
#include "core/classifier/OpenSetRejection.hpp"

#include <boost/json/object.hpp>

#include <filesystem>
#include <vector>

namespace rhbm_gem::core::classifier {

inline constexpr std::size_t kClassificationNeighbors = 15;
inline constexpr double kClassificationPriorAlpha = .5;
inline constexpr int kClassificationFormatVersion = 13;
inline constexpr std::string_view kClassificationFeatureContract = "local-geometry-integrated-own-signal-robust-shell-contrast-weighted-angular-cosine-dispersion-mad-v1";
inline constexpr std::string_view kClassificationModelVersion = "atom-cno-open-set-v14";
inline constexpr std::string_view kClassificationVotingPolicy = "uniform";
inline constexpr std::string_view kClassificationArtifactSha256 =
    "82879f241c3aeb183f52b5d666b68a3536620298dce614eb29759d58d4e44eef";

struct ClassificationReferenceIdentity
{
    std::string accession;
    int serial{};
    std::size_t label{};
};

using ClassificationClassCounts = ClassSupport;

struct FittedClassificationState
{
    std::size_t dimensions{};
    std::array<features::MadColumn, FeatureVector{}.size()> mad;
    FeatureVector metric_scales{};
    ClassValues priors{};
    std::vector<FeatureVector> references;

    FeatureVector Transform(const features::ClassificationGeometry & geometry, std::span<const double> signal) const;
};

class FittedClassificationModel
{
public:
    static FittedClassificationModel Load(const std::filesystem::path & path);
    static FittedClassificationModel LoadBundled();
    void Save(const std::filesystem::path & path, const boost::json::object & distributions = {}) const;

    const std::string & Version() const { return m_version; }
    const std::string & ArtifactSha256() const { return m_artifact_sha256; }
    const boost::json::object & Provenance() const { return m_provenance; }
    std::vector<std::string> FeatureActivityWarnings() const;
    const ClassificationClassCounts & ClassCounts() const { return m_class_counts; }
    const FittedClassificationState & Integrated() const { return m_integrated; }
    const RejectionCalibration & IntegratedCalibration() const { return m_integrated_calibration; }
    boost::json::object RejectionMetadata() const;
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
    FittedClassificationState m_integrated;
    RejectionCalibration m_integrated_calibration;
    std::vector<ClassificationReferenceIdentity> m_identities;
};

} // namespace rhbm_gem::core::classifier

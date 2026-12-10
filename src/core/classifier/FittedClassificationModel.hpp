#pragma once

#include "core/features/FeatureScaler.hpp"
#include "core/classifier/ClassificationFeatures.hpp"
#include "core/classifier/OpenSetRejection.hpp"

#include <boost/json/object.hpp>

#include <filesystem>
#include <optional>
#include <vector>

namespace rhbm_gem::core::classifier {

inline constexpr std::size_t kClassificationNeighbors = 15, kClassificationCandidates = 30;
inline constexpr double kClassificationPriorAlpha = .5;
inline constexpr int kLegacyClassificationFormatVersion = 4, kClassificationFormatVersion = 5;
inline constexpr int kFamilyBalancedClassificationFormatVersion = 6;
inline constexpr std::string_view kClassificationFeatureContract = "local-geometry-integrated-own-signal-mad-v1";
inline constexpr std::string_view kClassificationModelVersion = "atom-cno-open-set-v6";
inline constexpr std::string_view kClassificationVotingPolicy = "uniform";
inline constexpr std::string_view kClassificationArtifactSha256 =
    "307b6d1dfd1760924b75c244c52badc771c6a1381e7d41527b42a42f94181e77";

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
    std::array<features::MadColumn, 5> mad;
    std::array<double, 5> metric_scales{};
    ClassValues priors{};
    std::vector<FeatureVector> references;

    FeatureVector Transform(const std::array<double, 2> & geometry, std::span<const double> signal = {}) const;
};

class FittedClassificationModel
{
public:
    static FittedClassificationModel Load(const std::filesystem::path & path);
    static FittedClassificationModel LoadBundled();
    void Save(const std::filesystem::path & path, const boost::json::object & distributions = {}) const;

    const std::string & Version() const { return m_version; }
    const std::string & ArtifactSha256() const { return m_artifact_sha256; }
    int FormatVersion() const
    {
        if (m_legacy_geometry_calibration) return kLegacyClassificationFormatVersion;
        return m_family_balanced ? kFamilyBalancedClassificationFormatVersion : kClassificationFormatVersion;
    }
    const boost::json::object & Provenance() const { return m_provenance; }
    std::vector<std::string> FeatureActivityWarnings() const;
    const ClassificationClassCounts & ClassCounts() const { return m_class_counts; }
    const FittedClassificationState & Integrated() const { return m_integrated; }
    const RejectionCalibration & IntegratedCalibration() const { return m_integrated_calibration; }
    double IntegratedAlpha() const { return m_integrated_alpha; }
    const std::optional<RejectionCalibration> & LegacyGeometryCalibration() const { return m_legacy_geometry_calibration; }
    boost::json::object RejectionMetadata() const;
    std::span<const ClassificationReferenceIdentity> Identities() const { return m_identities; }

private:
    friend class ClassificationModelTrainer;

    FittedClassificationModel() = default;
    static FittedClassificationModel Load(const std::filesystem::path & path, bool bundled);
    static ClassificationClassCounts ValidateIdentities(std::span<const ClassificationReferenceIdentity> identities, bool legacy);
    void ValidateGeometryActivity() const;
    std::string_view RejectionMethod() const;

    std::string m_version, m_artifact_sha256;
    ClassificationClassCounts m_class_counts{};
    boost::json::object m_provenance;
    FittedClassificationState m_integrated;
    RejectionCalibration m_integrated_calibration;
    double m_integrated_alpha{};
    bool m_family_balanced{};
    std::optional<RejectionCalibration> m_legacy_geometry_calibration;
    boost::json::object m_calibration_provenance;
    std::vector<ClassificationReferenceIdentity> m_identities;
};

} // namespace rhbm_gem::core::classifier

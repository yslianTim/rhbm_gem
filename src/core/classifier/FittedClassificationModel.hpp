#pragma once

#include "core/features/FeatureScaler.hpp"
#include "core/classifier/FeatureTransformation.hpp"
#include "core/classifier/OpenSetRejection.hpp"

#include <boost/json/object.hpp>

#include <filesystem>
#include <vector>

namespace rhbm_gem::core::classifier {

inline constexpr std::size_t kClassificationNeighbors = 15, kClassificationCandidates = 51;
inline constexpr double kClassificationPriorAlpha = .5;
inline constexpr double kClassificationNeighborRadius = 2.;
inline constexpr int kClassificationFormatVersion = 3;
inline constexpr std::string_view kClassificationFeatureContract = "F1N-Y5-v1";
inline constexpr std::string_view kClassificationModelVersion = "atom-cno-open-set-v1";
inline constexpr std::string_view kClassificationArtifactSha256 =
    "084dce15e7bec5cdc2e9db742d9b4982b144f3e0b7b6b21d97f61e9108706165";

struct ClassificationReferenceIdentity
{
    std::string accession;
    int serial{};
    std::size_t label{};
};

using ClassificationClassCounts = ClassSupport;

FeatureVector DecodeElementFeatures(const std::array<double, 2> & geometry, std::span<const double> signal);

struct FittedClassificationState
{
    std::size_t dimensions{};
    std::array<features::MadColumn, 5> mad;
    std::array<std::optional<double>, 5> asinh_anchors;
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
    void Save(const std::filesystem::path & path) const;

    const std::string & Version() const { return m_version; }
    const std::string & ArtifactSha256() const { return m_artifact_sha256; }
    const boost::json::object & Provenance() const { return m_provenance; }
    std::vector<std::string> FeatureActivityWarnings() const;
    const ClassificationClassCounts & ClassCounts() const { return m_class_counts; }
    const FittedClassificationState & Integrated() const { return m_integrated; }
    const RejectionCalibration & IntegratedCalibration() const { return m_integrated_calibration; }
    const RejectionCalibration & GeometryCalibration() const { return m_geometry_calibration; }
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
    RejectionCalibration m_integrated_calibration, m_geometry_calibration;
    boost::json::object m_calibration_provenance;
    std::vector<ClassificationReferenceIdentity> m_identities;
};

} // namespace rhbm_gem::core::classifier

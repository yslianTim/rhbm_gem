#pragma once

#include "core/classifier/ClassificationFeatures.hpp"
#include "core/classifier/FittedClassificationModel.hpp"
#include "core/classifier/KnnClassifier.hpp"

namespace rhbm_gem::core::classifier {

enum class ClassificationBranch { Integrated, GeometryFallback, Unavailable };

struct ElementPrediction
{
    int serial{};
    std::optional<std::size_t> element;
    ClassificationBranch branch{ClassificationBranch::Unavailable};
    bool geometry_available{}, signal_available{};
    std::string failure_reason;
    std::array<double, 4> raw_votes{}, adjusted_scores{};
};

struct ClassificationTrace
{
    std::optional<FeatureVector> qualified_geometry, integrated, full_geometry;
    std::vector<KnnNeighbor> candidates, neighbors;
};

struct ClassificationPredictionTimings
{
    double candidate_search{}, reranking{}, voting{}, fallback{};
};

bool AllowsGeometryFallback(std::string_view failure);

class ElementClassifier
{
public:
    explicit ElementClassifier(FittedClassificationModel model);
    const FittedClassificationModel & Model() const { return m_model; }

    ElementPrediction Predict(const ClassificationFeatures & features, ClassificationTrace * trace = nullptr,
        ClassificationPredictionTimings * timing = nullptr) const;
    std::vector<ElementPrediction> Predict(std::span<const ClassificationFeatures> features, int jobs,
        ClassificationPredictionTimings * timing = nullptr) const;

private:
    FittedClassificationModel m_model;
    KnnClassifier m_full_geometry, m_qualified_geometry;
};

} // namespace rhbm_gem::core::classifier

#pragma once

#include "core/classifier/ClassificationFeatures.hpp"
#include "core/classifier/FittedClassificationModel.hpp"
#include "core/classifier/KnnClassifier.hpp"

namespace rhbm_gem::core::classifier {

struct ElementPrediction
{
    int serial{};
    std::optional<std::size_t> candidate, element;
    PredictionStatus status{PredictionStatus::Unavailable};
    bool geometry_available{}, signal_available{};
    std::string failure_reason;
    ClassValues raw_votes{}, adjusted_scores{};
    ClassValues integrated_nonconformity{};
    std::optional<ClassValues> legacy_geometry_nonconformity;
    RejectionDecision rejection;
};

struct ClassificationPredictionTimings
{
    double transformation{}, candidate_search{}, reranking{}, voting{}, rejection{};
};

class ElementClassifier
{
public:
    explicit ElementClassifier(FittedClassificationModel model);
    const FittedClassificationModel & Model() const { return m_model; }

    ElementPrediction Predict(const ClassificationFeatures & features, ClassificationPredictionTimings * timing = nullptr) const;
    std::vector<ElementPrediction> Predict(std::span<const ClassificationFeatures> features, int jobs,
        ClassificationPredictionTimings * timing = nullptr) const;

private:
    FittedClassificationModel m_model;
    std::vector<std::size_t> m_labels;
    KnnClassifier m_geometry;
};

} // namespace rhbm_gem::core::classifier

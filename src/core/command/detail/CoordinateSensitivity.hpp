#pragma once

#include "ClassificationOutput.hpp"
#include "core/classifier/ClassificationEvaluation.hpp"

namespace rhbm_gem::core::command_internal {

void ResolveSensitivityInputs(ElementPredictionRequest & request, const ModelObject & model);
void RunCoordinateSensitivity(const ElementPredictionRequest & request, const ClassificationPublication & publication,
    const ModelObject & model, const classifier::ElementClassifier & classifier, std::span<const int> targets,
    const classifier::StratifiedClassificationEvaluation & baseline, const boost::json::object & prediction_metadata);

} // namespace rhbm_gem::core::command_internal

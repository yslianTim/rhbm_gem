#pragma once

#include "core/classifier/FittedClassificationModel.hpp"
#include "core/classifier/ClassificationFeatures.hpp"

#include <map>

namespace rhbm_gem {
class ModelObject;

namespace core::classifier {

struct ClassificationTrainingReport
{
    std::size_t requested_count{}, qualified_count{};
    std::map<std::string, std::size_t> excluded;
    std::vector<std::string> warnings;
};

class ClassificationModelTrainer
{
public:
    ClassificationTrainingReport AddDataset(std::string source_id, const ModelObject & model,
        std::span<const int> serials = {}, std::string_view map_processing = "unknown");
    ClassificationTrainingReport AddCalibrationDataset(std::string source_id,
        const ModelObject & model, std::span<const int> serials = {}, std::string_view map_processing = "unknown");
    FittedClassificationModel Fit(std::string model_version, double alpha, int jobs = 1);

private:
    struct Reference
    {
        ClassificationReferenceIdentity identity;
        FeatureVector decoded_features;
    };

    std::vector<Reference> m_references;
    std::map<std::string, boost::json::object> m_sources;
    struct CalibrationObservation
    {
        std::size_t label{};
        ClassificationFeatures features;
    };
    boost::json::object m_calibration_source;
    std::vector<CalibrationObservation> m_calibration;
};

} // namespace core::classifier
} // namespace rhbm_gem

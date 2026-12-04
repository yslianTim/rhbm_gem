#pragma once

#include "core/classifier/FittedClassificationModel.hpp"

#include <map>

namespace rhbm_gem {
class ModelObject;

namespace core::classifier {

struct ClassificationTrainingReport
{
    std::size_t requested_count{}, qualified_count{};
    std::map<std::string, std::size_t> excluded;
};

class ClassificationModelTrainer
{
public:
    ClassificationTrainingReport AddDataset(std::string source_id, const ModelObject & model,
        std::span<const int> serials = {});
    FittedClassificationModel Fit(std::string model_version, int jobs = 1);

private:
    struct Reference
    {
        ClassificationReferenceIdentity identity;
        FeatureVector decoded_features;
    };

    std::vector<Reference> m_references;
    std::map<std::string, boost::json::object> m_sources;
};

} // namespace core::classifier
} // namespace rhbm_gem

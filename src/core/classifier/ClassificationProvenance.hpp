#pragma once

#include "core/classifier/FittedClassificationModel.hpp"

namespace rhbm_gem {
class ModelObject;

namespace core::classifier {

struct ClassificationSourceIdentity
{
    std::string joint_run_id, model_sha256, map_sha256, pdb_id;
};

ClassificationSourceIdentity ReadClassificationSource(const ModelObject & model, std::string_view joint_run_id);
ClassificationSourceIdentity ReadClassificationSource(const boost::json::object & source);
bool SameClassificationReconstruction(const ClassificationSourceIdentity & left, const ClassificationSourceIdentity & right);

std::vector<std::string> ClassificationIndependenceWarnings(const FittedClassificationModel & model,
    const ClassificationSourceIdentity & query, std::span<const int> query_serials);

} // namespace core::classifier
} // namespace rhbm_gem

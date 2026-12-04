#pragma once

namespace rhbm_gem { class GaussianModel3D; }

namespace rhbm_gem::core::features {

struct JointModelResponseFeatures
{
    double center_height;
    double gaussian_integral;
    double charge_integral;
};

JointModelResponseFeatures EvaluateJointModelResponseFeatures(const GaussianModel3D & point);

} // namespace rhbm_gem::core::features

#pragma once

#include <array>
#include <optional>
#include <stdexcept>

namespace rhbm_gem::core::classifier {

using FeatureVector = std::array<double, 5>;

class FeatureTransformationError : public std::runtime_error
{
public:
    using std::runtime_error::runtime_error;
};

// No anchor denotes an identity column.
double TransformNonlinearValue(double raw, std::optional<double> asinh_anchor);

} // namespace rhbm_gem::core::classifier

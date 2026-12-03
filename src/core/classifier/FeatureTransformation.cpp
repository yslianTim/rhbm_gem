#include "core/classifier/FeatureTransformation.hpp"

#include <cmath>
#include <limits>

namespace rhbm_gem::core::classifier {

double TransformNonlinearValue(double raw, std::optional<double> asinh_anchor)
{
    if (!std::isfinite(raw)) throw FeatureTransformationError("nonlinear-input-not-finite");
    if (!asinh_anchor) return raw;
    const auto scale = *asinh_anchor;
    if (!std::isfinite(scale) || scale <= 0)
        throw FeatureTransformationError("nonlinear-scale-unavailable");
    if (raw == 0) return raw;
    const auto magnitude = std::abs(raw);
    constexpr double anchor_ratio = 0x1p512;
    double output{};
    if (scale <= std::numeric_limits<double>::max() / anchor_ratio && magnitude > scale * anchor_ratio)
    {
        // Preserve the binary64 logarithmic tail of the frozen asinh transform.
        output = std::asinh(anchor_ratio) + (std::log(magnitude) - std::log(scale * anchor_ratio));
    }
    else
    {
        const auto ratio = magnitude / scale;
        if (ratio == 0) throw FeatureTransformationError("nonlinear-nonzero-ratio-underflows-to-zero");
        output = std::asinh(ratio);
    }
    return std::copysign(output, raw);
}

} // namespace rhbm_gem::core::classifier

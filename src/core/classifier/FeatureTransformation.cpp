#include "core/classifier/FeatureTransformation.hpp"

#include <boost/json.hpp>

#include <cmath>
#include <limits>

namespace rhbm_gem::core::classifier {

FeatureVector DecodeClassificationFeatures(const std::array<double, 2> & geometry, std::span<const double> signal)
{
    const auto dimensions = geometry.size() + signal.size();
    if (dimensions > FeatureVector{}.size())
        throw std::invalid_argument("Incorrect number of classification features.");
    boost::json::array encoded;
    encoded.reserve(dimensions);
    for (std::size_t i = 0; i < dimensions; ++i)
    {
        const auto raw = i < geometry.size() ? geometry[i] : signal[i - geometry.size()];
        if (!std::isfinite(raw)) throw std::runtime_error("Nonfinite classification feature.");
        encoded.emplace_back(raw);
    }
    // The frozen fit consumed a decimal cache through Boost.JSON's imprecise
    // number decoder. Reproduce that boundary for fresh binary64 features.
    boost::json::parse_options options;
    options.numbers = boost::json::number_precision::imprecise;
    const auto decoded = boost::json::parse(boost::json::serialize(encoded), {}, options);
    FeatureVector packed{};
    for (std::size_t i = 0; i < dimensions; ++i) packed[i] = decoded.as_array()[i].as_double();
    return packed;
}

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

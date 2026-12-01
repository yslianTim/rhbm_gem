#pragma once

#include "core/classifier/LocalFittingFeatureNames.hpp"

#include <array>
#include <numeric>
#include <span>
#include <stdexcept>

namespace rhbm_gem::core::classifier {

enum class FeatureRepresentation { F1, F2, F3, F4, F5, F6 };

inline constexpr std::array kFeatureRepresentations{FeatureRepresentation::F1, FeatureRepresentation::F2,
    FeatureRepresentation::F3, FeatureRepresentation::F4, FeatureRepresentation::F5, FeatureRepresentation::F6};

inline constexpr auto kCanonicalFeatureIndices = [] {
    std::array<std::size_t, kLocalFittingFeatureCount> indices{};
    std::iota(indices.begin(), indices.end(), std::size_t{});
    return indices;
}();

constexpr std::string_view RepresentationName(FeatureRepresentation representation)
{
    constexpr std::array<std::string_view, kFeatureRepresentations.size()> names{"F1", "F2", "F3", "F4", "F5", "F6"};
    return names.at(static_cast<std::size_t>(representation));
}

constexpr std::span<const std::size_t> FeatureIndices(FeatureRepresentation representation)
{
    const std::span indices{kCanonicalFeatureIndices};
    switch (representation)
    {
    case FeatureRepresentation::F1: return indices.first<2>();
    case FeatureRepresentation::F2: return indices.first<4>();
    case FeatureRepresentation::F3: return indices.subspan<4, 3>();
    case FeatureRepresentation::F4: return indices.subspan<7, 3>();
    case FeatureRepresentation::F5: return indices.subspan<4, 6>();
    case FeatureRepresentation::F6: return indices;
    }
    throw std::invalid_argument("Unknown feature representation.");
}

} // namespace rhbm_gem::core::classifier

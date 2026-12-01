#pragma once

#include "core/classifier/FeatureScaler.hpp"

#include <bitset>

namespace rhbm_gem::core::classifier {

enum class TransformationPolicy { T0, T1, T2, T3 };
enum class NonlinearFunction { Identity, Log1p, Log, Asinh };

inline constexpr std::array kTransformationPolicies{TransformationPolicy::T0, TransformationPolicy::T1,
    TransformationPolicy::T2, TransformationPolicy::T3};

constexpr std::string_view TransformationName(TransformationPolicy policy)
{
    constexpr std::array<std::string_view, kTransformationPolicies.size()> names{"T0", "T1", "T2", "T3"};
    return names.at(static_cast<std::size_t>(policy));
}

class FeatureTransformationError : public std::runtime_error
{
public:
    using std::runtime_error::runtime_error;
};

struct NonlinearColumn
{
    NonlinearFunction function{NonlinearFunction::Identity};
    std::optional<double> scale;
    bool all_zero{}, training_constant{};
};

struct FittedFeatureTransformation
{
    TransformationPolicy policy{TransformationPolicy::T0};
    FeatureRepresentation representation{FeatureRepresentation::F6};
    std::array<NonlinearColumn, kLocalFittingFeatureCount> columns{};
    bool research{};
};

std::string_view NonlinearFunctionName(NonlinearFunction function);
FittedFeatureTransformation FitFeatureTransformation(std::span<const FeatureVector> training,
    FeatureRepresentation representation, TransformationPolicy policy);
FittedFeatureTransformation FitResearchFeatureTransformation(std::span<const FeatureVector> training,
    const std::bitset<kLocalFittingFeatureCount> & asinh_columns);
// A null result denotes an excluded all-zero training column with no fitted scale.
std::optional<double> TransformNonlinearValue(double raw, const NonlinearColumn & column);
FeatureVector TransformRawFeatures(const FeatureVector & raw, const FittedFeatureTransformation & fitted);

} // namespace rhbm_gem::core::classifier

#include "core/features/LocalGeometry.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <boost/json.hpp>

#include <numbers>
#include <stdexcept>

namespace rhbm_gem::core::features {
namespace {

bool HasFinitePosition(const AtomObject & atom)
{
    return std::ranges::all_of(atom.GetPositionRef(), [](double coordinate) {
        return std::isfinite(coordinate);
    });
}

} // namespace

LocalGeometryContext::LocalGeometryContext(const ModelObject & model)
{
    std::vector<const AtomObject *> atoms;
    for (const auto & atom : model.GetAtomList())
        if (atom->GetElement() != Element::HYDROGEN && HasFinitePosition(*atom))
            atoms.push_back(atom.get());
    m_tree = KDTreeAlgorithm<const AtomObject>::BuildKDTree(atoms);
    m_size = atoms.size();
}

std::optional<ClassificationGeometry> LocalGeometryContext::FindClassificationGeometry(const AtomObject & atom) const
{
    if (!HasFinitePosition(atom)) return {};
    const auto geometry = FindLocalGeometry<const AtomObject>(m_tree.get(), &atom, m_size);
    return BuildClassificationGeometry(m_tree.get(), atom, geometry);
}

std::optional<ClassificationGeometry> BuildClassificationGeometry(
    const KDNode<const AtomObject> * tree, const AtomObject & atom, const LocalGeometry & geometry)
{
    if (!std::isfinite(geometry.sum) || !geometry.mean_distances) return {};
    const double radius = geometry.third_distance + kAngularTransitionWidth / 2.;
    auto neighbors = KDTreeAlgorithm<const AtomObject>::RangeSearch(tree, &atom, radius);
    std::ranges::sort(neighbors, {}, [](const auto * neighbor) { return neighbor->GetSerialID(); });

    struct Direction
    {
        std::array<double, 3> unit;
        double weight;
    };
    std::vector<Direction> directions;
    directions.reserve(neighbors.size());
    for (const auto * neighbor : neighbors)
    {
        if (neighbor == &atom) continue;
        auto vector = array_helper::ComputeVector(atom.GetPositionRef(), neighbor->GetPositionRef(), false);
        const double distance = array_helper::ComputeNorm(vector);
        if (distance == 0. || !std::isfinite(distance)) return {};
        const double t = std::clamp((distance - geometry.third_distance) / kAngularTransitionWidth + .5, 0., 1.);
        if (t == 1.) continue;
        for (double & value : vector) value /= distance;
        directions.push_back({vector, .5 * (1. + std::cos(std::numbers::pi * t))});
    }

    // Center before squaring so equal angles give zero even for a narrow distribution.
    double total{}, sum{};
    const auto pairs = [&](auto accumulate) {
        for (std::size_t j = 0; j < directions.size(); ++j)
            for (std::size_t k = j + 1; k < directions.size(); ++k)
            {
                const auto & a = directions[j];
                const auto & b = directions[k];
                const double cosine = std::clamp(array_helper::ComputeDotProduct(a.unit, b.unit), -1., 1.);
                accumulate(a.weight * b.weight, cosine);
            }
    };
    pairs([&](double weight, double cosine) {
        total += weight;
        sum += weight * cosine;
    });
    if (!(total > 0.)) return {};
    const double mean = sum / total;
    double variance{};
    pairs([&](double weight, double cosine) {
        const double delta = cosine - mean;
        variance += weight * delta * delta;
    });
    const auto & [four, three, two] = *geometry.mean_distances;
    return ClassificationGeometry{geometry.sum, four, three, two, variance / total};
}

std::optional<std::array<double, 2>> LocalGeometryContext::Find(const AtomObject & atom) const
{
    if (!HasFinitePosition(atom)) return {};
    const auto geometry = FindLocalGeometry<const AtomObject>(m_tree.get(), &atom, m_size);
    if (!std::isfinite(geometry.sum) || !std::isfinite(geometry.distance)) return {};
    return std::array{geometry.sum, geometry.distance};
}

std::optional<std::array<double, 2>> LocalGeometryContext::FindNormalized(const AtomObject & atom) const
{
    auto geometry = Find(atom);
    if (geometry)
    {
        DecodeFeatureValues(*geometry);
        geometry->front() = NormalizeNeighborDistanceSum(geometry->front());
    }
    return geometry;
}

void DecodeFeatureValues(std::span<double> values)
{
    boost::json::array encoded;
    encoded.reserve(values.size());
    for (const double raw : values)
    {
        if (!std::isfinite(raw)) throw std::runtime_error("Nonfinite classification feature.");
        encoded.emplace_back(raw);
    }
    // The frozen fit consumed a decimal cache through Boost.JSON's imprecise
    // number decoder. Reproduce that boundary for fresh binary64 features.
    boost::json::parse_options options;
    options.numbers = boost::json::number_precision::imprecise;
    const auto decoded = boost::json::parse(boost::json::serialize(encoded), {}, options);
    for (std::size_t i = 0; i < values.size(); ++i)
        values[i] = decoded.as_array()[i].as_double();
}

} // namespace rhbm_gem::core::features

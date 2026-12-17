#include "core/features/LocalGeometry.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <boost/json.hpp>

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
    if (!std::isfinite(geometry.sum) || !geometry.mean_distances) return {};
    const auto & [four, three, two] = *geometry.mean_distances;
    return ClassificationGeometry{geometry.sum, four, three, two};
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

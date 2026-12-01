#pragma once

#include "core/classifier/LocalGeometry.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <map>
#include <random>
#include <unordered_set>

namespace rhbm_gem::core::classifier::study {

struct GeometryAtom
{
    int serial;
    std::array<double, 3> position;
    int GetSerialID() const { return serial; }
    auto GetPosition() const { return position; }
    const auto & GetPositionRef() const { return position; }
};

struct Site
{
    Element element;
    std::string residue, name;
    Structure structure;
};

struct GeometrySource
{
    std::vector<GeometryAtom> atoms;
    std::map<int, Site> selected;
    double resolution{};
};

inline GeometrySource CaptureGeometry(const ModelObject & model)
{
    GeometrySource source;
    source.resolution = model.GetResolution();
    const auto & selected = model.GetSelectedAtoms();
    const std::unordered_set<const AtomObject *> output(selected.begin(), selected.end());
    for (const auto & atom : model.GetAtomList())
    {
        if (atom->GetElement() == Element::HYDROGEN) continue;
        const auto serial = atom->GetSerialID();
        const auto & position = atom->GetPositionRef();
        if (std::ranges::all_of(position, [](double value) { return std::isfinite(value); }))
            source.atoms.push_back({serial, position});
        if (output.contains(atom.get()))
            source.selected.emplace(serial, Site{atom->GetElement(), atom->GetComponentID(),
                atom->GetAtomID(), atom->GetStructure()});
    }
    return source;
}

struct GeometryRecord
{
    LocalGeometry geometry;
    std::vector<int> members;
};

using GeometryRows = std::map<int, GeometryRecord>;

inline GeometryRows ComputeGeometry(const GeometrySource & source, double sigma = 0., unsigned seed = 0,
    unsigned source_index = 0, unsigned role = 0)
{
    auto atoms = source.atoms;
    if (sigma > 0.)
    {
        std::seed_seq derived{seed, source_index, role};
        std::mt19937_64 random(derived);
        std::normal_distribution<double> normal(0., sigma);
        for (auto & atom : atoms)
            for (auto & coordinate : atom.position) coordinate += normal(random);
    }
    const auto tree = KDTreeAlgorithm<GeometryAtom>::BuildKDTree(atoms);
    GeometryRows rows;
    for (const auto & atom : atoms)
    {
        if (!source.selected.contains(atom.serial)) continue;
        auto & record = rows[atom.serial];
        record.geometry = FindLocalGeometry(tree.get(), &atom, atoms.size(), &record.members);
    }
    return rows;
}

inline std::array<double, 2> GeometryFeatures(const LocalGeometry & g, unsigned representation)
{
    constexpr double missing = std::numeric_limits<double>::quiet_NaN();
    const auto n = static_cast<double>(g.count);
    switch (representation)
    {
    case 1: return {g.distance, 0.};
    case 2: return {g.sum, 0.};
    case 3: return {n, 0.};
    case 4: return {g.count ? g.sum / n : missing, 0.};
    case 5: return {std::isfinite(g.distance) && g.distance > 0. ? g.sum / g.distance : missing, 0.};
    case 6: return {g.sum, g.distance};
    case 7: return {n, g.distance};
    }
    throw std::invalid_argument("Unknown geometry representation.");
}

} // namespace rhbm_gem::core::classifier::study

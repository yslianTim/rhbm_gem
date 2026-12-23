#pragma once

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <array>
#include <functional>
#include <set>
#include <vector>

namespace rhbm_gem::core {

// A non-owning projection. Keep the model's original iteration order and
// neighbor search, including unselected atoms, until the solver orders by serial.
class JointGeometryView
{
    const ModelObject & m_model;

public:
    explicit JointGeometryView(const ModelObject & model) : m_model(model) {}

    class Atom
    {
        const AtomObject * m_atom;

    public:
        explicit Atom(const AtomObject & atom) : m_atom(&atom) {}
        int GetSerialID() const { return m_atom->GetSerialID(); }
        auto GetPosition() const { return m_atom->GetPosition(); }
        bool IsHydrogen() const { return m_atom->GetElement() == Element::HYDROGEN; }
        bool operator<(Atom other) const { return std::less<const AtomObject *>{}(m_atom, other.m_atom); }

        std::vector<std::array<double, 3>> NonHydrogenNeighborPositions() const
        {
            const auto neighbors = m_atom->FindNeighborAtoms();
            std::vector<std::array<double, 3>> positions;
            positions.reserve(neighbors.size());
            for (const auto * neighbor : neighbors)
                if (!Atom(*neighbor).IsHydrogen()) positions.emplace_back(neighbor->GetPosition());
            return positions;
        }
    };

    std::vector<Atom> NonHydrogens() const
    {
        std::vector<Atom> atoms;
        for (const auto & atom : m_model.GetAtomList())
            if (!Atom(*atom).IsHydrogen()) atoms.emplace_back(*atom);
        return atoms;
    }

    std::set<Atom> Outputs() const
    {
        std::set<Atom> outputs;
        for (const auto * atom : m_model.GetSelectedAtoms())
            if (!Atom(*atom).IsHydrogen()) outputs.emplace(*atom);
        return outputs;
    }
};

} // namespace rhbm_gem::core

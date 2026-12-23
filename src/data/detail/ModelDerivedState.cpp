#include "data/detail/ModelDerivedState.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/math/ArrayHelper.hpp>

namespace rhbm_gem {

ModelDerivedState::ModelDerivedState() = default;

ModelDerivedState::~ModelDerivedState() = default;

ModelDerivedState & ModelDerivedState::Of(ModelObject & model_object)
{
    if (model_object.m_derived_state == nullptr)
    {
        model_object.m_derived_state = std::make_unique<ModelDerivedState>();
    }
    return *model_object.m_derived_state;
}

std::array<double, 3> ModelDerivedState::GetCenterOfMassPosition(ModelObject & model_object)
{
    if (m_center_of_mass_position.has_value())
    {
        return *m_center_of_mass_position;
    }

    std::array<double, 3> center{};
    for (const auto & atom : model_object.m_atom_list)
    {
        const auto & pos{ atom->GetPositionRef() };
        for (std::size_t axis = 0; axis < center.size(); ++axis)
        {
            center[axis] += pos[axis];
        }
    }
    if (!model_object.m_atom_list.empty())
    {
        for (auto & value : center)
        {
            value /= static_cast<double>(model_object.m_atom_list.size());
        }
    }
    m_center_of_mass_position = center;
    return center;
}

std::tuple<double, double> ModelDerivedState::GetModelPositionRange(
    ModelObject & model_object,
    int axis)
{
    if (m_model_position_range[static_cast<size_t>(axis)].has_value())
    {
        return *m_model_position_range[static_cast<size_t>(axis)];
    }

    std::vector<double> position_list;
    position_list.reserve(model_object.m_atom_list.size());
    for (auto & atom : model_object.m_atom_list)
    {
        position_list.emplace_back(atom->GetPosition().at(static_cast<size_t>(axis)));
    }
    m_model_position_range[static_cast<size_t>(axis)] =
        array_helper::ComputeScalingRangeTuple(position_list, 0.0);
    return *m_model_position_range[static_cast<size_t>(axis)];
}

std::vector<AtomObject *> ModelDerivedState::FindAtomsInRange(
    ModelObject & model_object,
    const AtomObject & center_atom,
    double range)
{
    EnsureKDTreeRoot(model_object);
    if (m_kd_tree_root == nullptr)
    {
        return {};
    }

    return KDTreeAlgorithm<AtomObject>::RangeSearch(
        m_kd_tree_root.get(),
        const_cast<AtomObject *>(&center_atom),
        range);
}

void ModelDerivedState::Clear()
{
    {
        std::lock_guard<std::mutex> lock(m_kd_tree_mutex);
        m_kd_tree_root.reset();
    }
    m_center_of_mass_position.reset();
    for (auto & axis_range : m_model_position_range)
    {
        axis_range.reset();
    }
}

void ModelDerivedState::EnsureKDTreeRoot(ModelObject & model_object)
{
    std::lock_guard<std::mutex> lock(m_kd_tree_mutex);
    if (m_kd_tree_root != nullptr)
    {
        return;
    }

    std::vector<AtomObject *> atom_ptr_list;
    atom_ptr_list.reserve(model_object.m_atom_list.size());
    for (auto & atom : model_object.m_atom_list)
    {
        atom_ptr_list.emplace_back(atom.get());
    }
    m_kd_tree_root = KDTreeAlgorithm<AtomObject>::BuildKDTree(atom_ptr_list, 0);
}

} // namespace rhbm_gem

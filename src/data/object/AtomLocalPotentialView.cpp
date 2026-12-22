#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>

#include "data/detail/LocalPotentialEntry.hpp"
#include "data/detail/ModelAnalysisData.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>

#include <stdexcept>
#include <string>

namespace rhbm_gem {

namespace {

const LocalPotentialEntry & RequireLocalEntry(
    const LocalPotentialEntry * entry,
    const char * context)
{
    if (entry == nullptr)
    {
        throw std::runtime_error(std::string(context) + " is not available.");
    }
    return *entry;
}

const GaussianModel3D & RequireStageModel(const LocalStageEstimate & estimate)
{
    if (!estimate.point) throw std::runtime_error("Stage estimate unavailable: " + estimate.reason);
    return *estimate.point;
}

} // namespace

AtomLocalPotentialView::AtomLocalPotentialView(const AtomObject * atom_object) :
    m_atom_object{ atom_object }
{
}

AtomLocalPotentialView AtomLocalPotentialView::For(const AtomObject & atom_object)
{
    return AtomLocalPotentialView(&atom_object);
}

bool AtomLocalPotentialView::IsAvailable() const
{
    return FindEntry() != nullptr;
}

const LocalPotentialEntry * AtomLocalPotentialView::FindEntry() const
{
    if (m_atom_object != nullptr && m_atom_object->m_owner_model != nullptr)
    {
        return ModelAnalysisData::Of(*m_atom_object->m_owner_model).FindAtomLocalEntry(*m_atom_object);
    }
    return nullptr;
}

const LocalPotentialEntry & AtomLocalPotentialView::RequireEntry(const char * context) const
{
    return RequireLocalEntry(FindEntry(), context);
}

const LocalStageEstimate & AtomLocalPotentialView::GetInitialStageEstimate() const
{
    return RequireEntry("Stage estimate").InitialStageEstimate();
}

bool AtomLocalPotentialView::HasInitialStageModel() const
{
    return IsAvailable() && GetInitialStageEstimate().point.has_value();
}

const GaussianModel3D & AtomLocalPotentialView::GetInitialStageModel() const
{
    return RequireStageModel(GetInitialStageEstimate());
}

const LocalStageEstimate & AtomLocalPotentialView::GetJointStageEstimate() const
{
    return RequireEntry("Stage estimate").JointStageEstimate();
}

bool AtomLocalPotentialView::HasJointStageModel() const
{
    return IsAvailable() && GetJointStageEstimate().point.has_value();
}

const GaussianModel3D & AtomLocalPotentialView::GetJointStageModel() const
{
    return RequireStageModel(GetJointStageEstimate());
}

const std::optional<PostFitPeelingResult> & AtomLocalPotentialView::GetPostFitPeeling() const
{
    return RequireEntry("Post-fit peeling").PostFitPeeling();
}

const std::optional<PostJointLocalResult> & AtomLocalPotentialView::GetPostJointLocalResult() const
{
    return RequireEntry("Post-Joint local result").PostJointLocalResult();
}

const std::optional<PostJointQScoreResult> & AtomLocalPotentialView::GetPostJointQScore() const
{
    return RequireEntry("Post-Joint QScore").PostJointQScore();
}

bool AtomLocalPotentialView::HasSampleGeometry() const
{
    return IsAvailable() && RequireEntry("Sample geometry").SampleGeometryAvailable();
}


const LocalPotentialEntry & AtomLocalPotentialView::RequireInitialStageEntry(const char * diagnostic_error) const
{
    const auto & entry = RequireEntry("Stage estimate");
    if (entry.InitialStageEstimate().source.method == EstimateMethod::JointComponents)
        throw std::runtime_error(diagnostic_error);
    return entry;
}

LocalGaussianResult AtomLocalPotentialView::GetInitialStageGaussianResult() const
{
    return RequireInitialStageEntry("OLS/MDPDE diagnostics unavailable for Joint stage.").InitialStageGaussianResult();
}

const GaussianModel3D & AtomLocalPotentialView::GetInitialStageOLS() const
{
    return RequireInitialStageEntry("OLS diagnostics unavailable for Joint stage.").InitialStageOLSModel();
}

const std::optional<GroupGaussianMemberResult> & AtomLocalPotentialView::GetGroupMemberResult() const
{
    return RequireEntry("Group Gaussian member result").GroupMemberResult();
}

const GaussianModel3D & AtomLocalPotentialView::GetInitialStageMDPDE() const
{
    return RequireInitialStageEntry("MDPDE diagnostics unavailable for Joint stage.").InitialStageMDPDEModel();
}

LocalPotentialSampleList AtomLocalPotentialView::GetSelectedSamplingEntries() const
{
    const auto & sampling_entries{ RequireEntry("Local sampling entries").SamplingEntries() };
    LocalPotentialSampleList selected_entries;
    selected_entries.reserve(sampling_entries.size());
    for (const auto & sample : sampling_entries)
    {
        if (sample.point.is_selected)
        {
            selected_entries.emplace_back(sample);
        }
    }
    return selected_entries;
}

const LocalPotentialSampleList & AtomLocalPotentialView::GetSamplingEntriesView() const
{
    return RequireEntry("Local sampling entries").SamplingEntries();
}

LocalPotentialSampleList AtomLocalPotentialView::GetPeeledObservationEntries() const
{
    return RequireEntry("Local peeled observation entries").PeeledObservationEntries();
}

double AtomLocalPotentialView::GetInitialStageAlphaR() const
{
    return RequireInitialStageEntry("MDPDE alpha unavailable for Joint stage.").InitialStageAlphaR();
}

} // namespace rhbm_gem

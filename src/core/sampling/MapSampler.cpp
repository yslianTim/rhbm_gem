#include "core/sampling/MapSampler.hpp"
#include "core/sampling/MapInterpolation.hpp"
#include "core/estimator/joint_component/JointGeometryView.hpp"

#include <cstddef>
#include <exception>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisEditor.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>
#include <rhbm_gem/utils/domain/SampleFilter.hpp>
#include <rhbm_gem/utils/domain/ScopeTimer.hpp>
#include <rhbm_gem/utils/math/SphereSampler.hpp>

namespace rhbm_gem::core {
LocalPotentialSampleList BuildAtomInterpolatedMapSamples(
    const MapObject & map_object,
    const AtomObject & atom,
    SphereSamplingMethod sampling_method)
{
    const JointGeometryView::Atom geometry(atom);
    const auto local_position{ geometry.GetPosition() };
    auto sampling_points{ sphere_sampler::GenerateSamplingPointList(local_position, sampling_method) };
    sample_filter::FilterSamplingPointList(sampling_points, local_position, geometry.NonHydrogenNeighborPositions());
    return detail::BuildInterpolatedSamplingEntries(map_object, sampling_points);
}

void RunPotentialSamplingWorkflow(
    MapObject & map_object,
    ModelObject & model_object,
    const std::vector<AtomObject *> & atom_list,
    int thread_count,
    std::string_view progress_label,
    bool quiet_mode,
    SphereSamplingMethod sampling_method)
{
    std::optional<ScopeTimer> timer;
    if (!quiet_mode) timer.emplace("MapSampler::RunPotentialSamplingWorkflow");
    const std::string progress_message{progress_label};
    size_t atom_count{ 0 };
    std::vector<LocalPotentialSampleList> sampling_entries_by_atom(atom_list.size());
    std::vector<std::exception_ptr> failures(atom_list.size());
#ifdef USE_OPENMP
    #pragma omp parallel for num_threads(thread_count)
#endif
    for (size_t i = 0; i < atom_list.size(); i++)
    {
        try { sampling_entries_by_atom[i] = BuildAtomInterpolatedMapSamples(map_object, *atom_list[i], sampling_method); }
        catch (...) { failures[i] = std::current_exception(); }

#ifdef USE_OPENMP
        #pragma omp critical
#endif
        {
            atom_count++;
            if (!quiet_mode) Logger::ProgressPercent(atom_count, atom_list.size(), 50, progress_message);
        }
    }

    for (const auto & failure : failures) if (failure) std::rethrow_exception(failure);
    auto analysis{ model_object.EditAnalysis() };
    for (size_t i = 0; i < atom_list.size(); i++)
    {
        analysis.SetAtomLocalSamplingEntries(
            *atom_list[i], std::move(sampling_entries_by_atom[i]));
    }
}

} // namespace rhbm_gem::core

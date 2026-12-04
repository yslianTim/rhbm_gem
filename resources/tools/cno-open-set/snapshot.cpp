#include "core/classifier/ClassificationFeatures.hpp"
#include "core/classifier/ClassificationProvenance.hpp"
#include "core/features/JointSignalFeatures.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>

#include <boost/json.hpp>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>

using namespace rhbm_gem;
using namespace rhbm_gem::core;
namespace json = boost::json;

int main(int argc, char ** argv)
try
{
    if (argc != 5) throw std::invalid_argument("Usage: snapshot DATABASE KEY TARGETS_TSV INVENTORY_JSON");
    const DataRepository repository(argv[1], DataRepository::Access::ReadOnly);
    const auto model = repository.LoadModel(argv[2]);
    if (!model) throw std::invalid_argument("Model key not found");
    const auto prepared = classifier::PrepareClassificationFeatures(*model);
    const auto source = classifier::ReadClassificationSource(*model, prepared.joint_run_id);
    const auto & joint = model->GetAnalysisView().GetJointResult();
    const auto run = joint ? features::ExtractAcceptedJointSignal(*joint) : features::AcceptedJointSignal{};
    std::ofstream rows(argv[3]), inventory(argv[4]);
    rows.exceptions(std::ios::badbit | std::ios::failbit);
    inventory.exceptions(std::ios::badbit | std::ios::failbit);
    rows << "serial\telement\tcomponent\tchain\twidth_boundary\tgeometry\tsignal\tfailure"
         << "\tsum\tclosest\tmagnitude\twidth\tcharge\n" << std::setprecision(17);

    std::set<std::string> chains;
    std::map<std::string, std::size_t> elements, missing_signal;
    std::size_t geometry_count{}, signal_count{}, lower_count{}, upper_count{};
    for (const auto & row : prepared.targets)
    {
        const auto & atom = *model->FindAtomPtr(row.serial);
        const auto & element = ChemicalDataHelper::GetLabel(atom.GetElement());
        chains.insert(atom.GetChainID());
        ++elements[element];
        geometry_count += row.geometry.has_value();
        signal_count += row.own_signal.has_value();
        if (!row.own_signal) ++missing_signal[row.signal_unavailable_reason];
        const auto point = run.points.find(row.serial);
        const auto boundary = point == run.points.end() ? joint_component::WidthBoundaryStatus::Unavailable :
            point->second.boundary;
        lower_count += boundary == joint_component::WidthBoundaryStatus::LowerBound;
        upper_count += boundary == joint_component::WidthBoundaryStatus::UpperBound;
        rows << row.serial << '\t' << element << '\t' << atom.GetComponentID() << '\t' << atom.GetChainID()
             << '\t' << static_cast<int>(boundary) << '\t' << row.geometry.has_value() << '\t'
             << row.own_signal.has_value() << '\t' << row.signal_unavailable_reason;
        for (auto value : row.geometry.value_or(std::array<double, 2>{})) rows << '\t' << value;
        for (auto value : row.own_signal.value_or(std::array<double, 3>{})) rows << '\t' << value;
        rows << '\n';
    }
    const json::object result{
        {"pdb_id", model->GetPdbID()}, {"emdb_id", model->GetEmdID()}, {"model_key", model->GetKeyTag()},
        {"resolution_angstrom", model->GetResolution()}, {"model_sha256", source.model_sha256},
        {"map_sha256", source.map_sha256}, {"joint_run_id", source.joint_run_id},
        {"simulation", joint && joint->metadata.simulation}, {"selected_chains", json::value_from(chains)},
        {"target_count", prepared.targets.size()}, {"elements", json::value_from(elements)},
        {"geometry_available", geometry_count}, {"own_signal_available", signal_count},
        {"missing_signal", json::value_from(missing_signal)}, {"accepted_output", prepared.accepted_output},
        {"accepted_buffer", prepared.accepted_buffer}, {"fixed_halo", prepared.fixed_halo},
        {"output_width_lower", lower_count}, {"output_width_upper", upper_count},
        {"accepted_width_lower", prepared.lower_bound}, {"accepted_width_upper", prepared.upper_bound},
        {"median_width", json::value_from(prepared.median_width)},
        {"median_magnitude", json::value_from(prepared.median_magnitude)}};
    inventory << json::serialize(result) << '\n';
}
catch (const std::exception & error)
{
    std::cerr << error.what() << '\n';
    return 1;
}

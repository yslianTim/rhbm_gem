#pragma once

#include <rhbm_gem/core/CommandTypes.hpp>

#include <string_view>
#include <tuple>

namespace rhbm_gem::core::command_internal {

template <typename Owner, typename ValueType>
struct RequestField
{
    const char * field_name;
    const char * cli_flags;
    const char * help;
    ValueType Owner::* member;
};

template <typename Visitor, typename... Fields>
void VisitFieldList(Visitor && visitor, const Fields &... fields)
{
    (static_cast<void>(visitor(fields)), ...);
}

template <typename Request>
struct RequestFieldCatalog;

template <>
struct RequestFieldCatalog<CommandRequestBase>
{
    template <typename Visitor>
    static void Visit(Visitor && visitor)
    {
        using Self = CommandRequestBase;
        VisitFieldList(visitor,
            RequestField{"job_count",  "-j,--jobs",    "Number of threads",  &Self::job_count },
            RequestField{"verbosity",  "-v,--verbose", "Verbose level",      &Self::verbosity },
            RequestField{"output_dir", "-o,--folder",  "folder for outputs", &Self::output_dir});
    }
};

template <>
struct RequestFieldCatalog<PotentialJointRequest>
{
    template <typename Visitor>
    static void Visit(Visitor && visitor)
    {
        using Self = PotentialJointRequest;
        VisitFieldList(visitor,
            RequestField{ "database_path", "-d,--database",
                "Database file path",
                &Self::database_path },
            RequestField{ "model_file_path", "-a,--model",
                "PDB, mmCIF or confirmed Joint geometry manifest",
                &Self::model_file_path },
            RequestField{ "map_file_path", "-m,--map",
                "Map file path",
                &Self::map_file_path },
            RequestField{ "selected_chain_ids", "--select-chain",
                "Select target chains (comma-separated; default: all chains)",
                &Self::selected_chain_ids },
            RequestField{ "simulation_flag", "--simulation",
                "Skip normalization and read the verified <map>.simulation.json blurring width",
                &Self::simulation_flag },
            RequestField{ "saved_key_tag", "-k,--save-key",
                "New key tag for saving ModelObject results into database",
                &Self::saved_key_tag });
    }
};

template <>
struct RequestFieldCatalog<PotentialRhbmRequest>
{
    template <typename Visitor>
    static void Visit(Visitor && visitor)
    {
        using Self = PotentialRhbmRequest;
        VisitFieldList(visitor,
            RequestField{ "database_path", "-d,--database", "Read-only Joint database", &Self::database_path },
            RequestField{ "model_key_tag", "-k,--model-key", "Joint key", &Self::model_key_tag },
            RequestField{ "output_database", "--output-database", "Separate RHBM database", &Self::output_database },
            RequestField{ "model_file_path", "-a,--model", "Relocated original model", &Self::model_file_path });
    }
};

template <>
struct RequestFieldCatalog<QScoreRequest>
{
    template <typename Visitor>
    static void Visit(Visitor && visitor)
    {
        using Self = QScoreRequest;
        VisitFieldList(visitor,
            RequestField{ "database_path", "-d,--database", "Read-only Joint database", &Self::database_path },
            RequestField{ "model_key_tag", "-k,--model-key", "Joint key", &Self::model_key_tag },
            RequestField{ "output_database", "--output-database", "Separate QScore database", &Self::output_database },
            RequestField{ "map_file_path", "-m,--map", "Relocated original map", &Self::map_file_path });
    }
};

template <>
struct RequestFieldCatalog<PotentialDisplayRequest>
{
    template <typename Visitor>
    static void Visit(Visitor && visitor)
    {
        using Self = PotentialDisplayRequest;
        VisitFieldList(visitor,
            RequestField{ "database_path", "-d,--database",
                "Database file path",
                &Self::database_path },
            RequestField{ "qscore_database", "--qscore-database",
                "Matching QScore database for signal plots", &Self::qscore_database },
            RequestField{ "joint_database", "--joint-database",
                "Matching Joint database for compact RHBM results", &Self::joint_database },
            RequestField{ "joint_databases", "--joint-database-for",
                "Joint database for each RHBM key, KEY=PATH (repeatable)", &Self::joint_databases },
            RequestField{ "painter_choice", "-p,--painter",
                "Painter choice (gaus for Grouping, signal for Joint-stage diagnostics, collective for cross-map group signals)",
                &Self::painter_choice },
            RequestField{ "model_key_tag_list", "-k,--model-keylist",
                "Model keys to display, separated by spaces or commas",
                &Self::model_key_tag_list },
            RequestField{ "reference_model_groups", "--ref-group",
                "Reference group in the form group=key1,key2,...",
                &Self::reference_model_groups },
            RequestField{ "pick_chain_id", "--pick-chain",
                "Pick chain ID",
                &Self::pick_chain_id },
            RequestField{ "pick_residue", "--pick-residue",
                "Pick residue type",
                &Self::pick_residue },
            RequestField{ "pick_element", "--pick-element",
                "Pick element type",
                &Self::pick_element },
            RequestField{ "veto_chain_id", "--veto-chain",
                "Veto chain ID",
                &Self::veto_chain_id },
            RequestField{ "veto_residue", "--veto-residue",
                "Veto residue type",
                &Self::veto_residue },
            RequestField{ "veto_element", "--veto-element",
                "Veto element type",
                &Self::veto_element });
    }
};

template <>
struct RequestFieldCatalog<ResultDumpRequest>
{
    template <typename Visitor>
    static void Visit(Visitor && visitor)
    {
        using Self = ResultDumpRequest;
        VisitFieldList(visitor,
            RequestField{ "database_path", "-d,--database",
                "Database file path",
                &Self::database_path },
            RequestField{ "joint_database", "--joint-database",
                "Matching Joint database for compact RHBM results", &Self::joint_database },
            RequestField{ "joint_databases", "--joint-database-for",
                "Joint database for each RHBM key, KEY=PATH (repeatable)", &Self::joint_databases },
            RequestField{ "printer_choice", "-p,--printer",
                "Printer choice",
                &Self::printer_choice },
            RequestField{ "model_key_tag_list", "-k,--model-keylist",
                "List of model key tag to be display",
                &Self::model_key_tag_list },
            RequestField{ "map_file_path", "-m,--map",
                "Map file path",
                &Self::map_file_path });
    }
};

template <>
struct RequestFieldCatalog<MapSimulationRequest>
{
    template <typename Visitor>
    static void Visit(Visitor && visitor)
    {
        using Self = MapSimulationRequest;
        VisitFieldList(visitor,
            RequestField{ "model_file_path", "-a,--model",
                "Model file path",
                &Self::model_file_path },
            RequestField{ "map_file_name", "-n,--name",
                "File name for output map files",
                &Self::map_file_name },
            RequestField{ "potential_model_choice", "--potential-model",
                "Atomic potential model option",
                &Self::potential_model_choice },
            RequestField{ "partial_charge_choice", "--charge",
                "Partial charge table option",
                &Self::partial_charge_choice },
            RequestField{ "exclude_hydrogen", "--exclude-hydrogen",
                "Exclude hydrogen atoms from map simulation",
                &Self::exclude_hydrogen },
            RequestField{ "only_backbone", "--only-backbone",
                "Only simulate backbone atoms",
                &Self::only_backbone },
            RequestField{ "cutoff_distance", "-c,--cut-off",
                "Cutoff distance",
                &Self::cutoff_distance },
            RequestField{ "grid_spacing", "-g,--grid-spacing",
                "Grid spacing",
                &Self::grid_spacing },
            RequestField{ "blurring_width_list", "--blurring-width",
                "Blurring width (list) setting",
                &Self::blurring_width_list });
    }
};

template <>
struct RequestFieldCatalog<RHBMTestRequest>
{
    template <typename Visitor>
    static void Visit(Visitor && visitor)
    {
        using Self = RHBMTestRequest;
        VisitFieldList(visitor,
            RequestField{ "tester_choice", "-t,--tester",
                "Tester option",
                &Self::tester_choice },
            RequestField{ "alpha_r", "--alpha-r",
                "Alpha value for R",
                &Self::alpha_r },
            RequestField{ "alpha_g", "--alpha-g",
                "Alpha value for G",
                &Self::alpha_g });
    }
};

template <>
struct RequestFieldCatalog<ElementPredictionRequest>
{
    template <typename Visitor>
    static void Visit(Visitor && visitor)
    {
        using Self = ElementPredictionRequest;
        VisitFieldList(visitor,
            RequestField{"database_path", "-d,--database", "Saved analysis SQLite database", &Self::database_path},
            RequestField{"joint_database", "--joint-database", "Matching Joint database for compact RHBM results",
                &Self::joint_database},
            RequestField{"model_key_tag", "-k,--model-key", "Saved Model key", &Self::model_key_tag},
            RequestField{"atom_ids_path", "--atom-ids", "Optional file with one canonical Output serial per line",
                &Self::atom_ids_path},
            RequestField{"evaluate_labels", "--evaluate-labels", "Evaluate C, N, O and Other against stored labels",
                &Self::evaluate_labels},
            RequestField{"element_model_file", "--element-model-file", "Custom fitted element model JSON",
                &Self::element_model_file},
            RequestField{"coordinate_sensitivity", "--coordinate-sensitivity",
                "Evaluate labels and run 50 additional JCE fits on perturbed coordinates", &Self::coordinate_sensitivity},
            RequestField{"model_file_path", "-a,--model", "Relocated original model for verified annotations or coordinate sensitivity",
                &Self::model_file_path},
            RequestField{"map_file_path", "-m,--map", "Original map override for coordinate sensitivity",
                &Self::map_file_path});
    }
};

template <>
struct RequestFieldCatalog<ElementModelTrainingRequest>
{
    template <typename Visitor>
    static void Visit(Visitor && visitor)
    {
        using Self = ElementModelTrainingRequest;
        VisitFieldList(visitor,
            RequestField{"training_manifest", "--training-manifest", "JSON manifest of training reconstructions with optional family IDs",
                &Self::training_manifest});
    }
};

#ifdef RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE
template <>
struct RequestFieldCatalog<MapVisualizationRequest>
{
    template <typename Visitor>
    static void Visit(Visitor && visitor)
    {
        using Self = MapVisualizationRequest;
        VisitFieldList(visitor,
            RequestField{ "model_file_path", "-a,--model",
                "Model file path",
                &Self::model_file_path },
            RequestField{ "map_file_path", "-m,--map",
                "Map file path",
                &Self::map_file_path },
            RequestField{ "atom_serial_id", "-i,--atom-id",
                "Atom serial ID for visualization",
                &Self::atom_serial_id },
            RequestField{ "sampling_size", "-s,--sampling",
                "Number of sampling points per atom",
                &Self::sampling_size },
            RequestField{ "window_size", "--window-size",
                "Window size for sampling",
                &Self::window_size });
    }
};

template <>
struct RequestFieldCatalog<PositionEstimationRequest>
{
    template <typename Visitor>
    static void Visit(Visitor && visitor)
    {
        using Self = PositionEstimationRequest;
        VisitFieldList(visitor,
            RequestField{ "map_file_path", "-m,--map",
                "Map file path",
                &Self::map_file_path },
            RequestField{ "iteration_count", "--iter",
                "Iteration count for estimation",
                &Self::iteration_count },
            RequestField{ "knn_size", "--knn",
                "KNN size for estimation",
                &Self::knn_size },
            RequestField{ "alpha", "--alpha",
                "Alpha value for robust regression",
                &Self::alpha },
            RequestField{ "threshold_ratio", "--threshold",
                "Ratio of threshold of map values",
                &Self::threshold_ratio },
            RequestField{ "dedup_tolerance", "--dedup-tolerance",
                "Tolerance for deduplicating points",
                &Self::dedup_tolerance });
    }
};
#endif

CommandResult ExecutePotentialJointCommand(const PotentialJointRequest & request);
CommandResult ExecutePotentialRhbmCommand(const PotentialRhbmRequest & request);
CommandResult ExecuteQScoreCommand(const QScoreRequest & request);
CommandResult ExecutePotentialDisplayCommand(const PotentialDisplayRequest & request);
CommandResult ExecuteResultDumpCommand(const ResultDumpRequest & request);
CommandResult ExecuteMapSimulationCommand(const MapSimulationRequest & request);
CommandResult ExecuteRHBMTestCommand(const RHBMTestRequest & request);
CommandResult ExecuteElementPredictionCommand(const ElementPredictionRequest & request);
CommandResult ExecuteElementModelTrainingCommand(const ElementModelTrainingRequest & request);
#ifdef RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE
CommandResult ExecuteMapVisualizationCommand(const MapVisualizationRequest & request);
CommandResult ExecutePositionEstimationCommand(const PositionEstimationRequest & request);
#endif

template <typename RequestType>
struct CommandEntry
{
    using Request = RequestType;
    using ExecuteFunction = CommandResult (*)(const RequestType & request);

    std::string_view cli_name;
    std::string_view description;
    std::string_view request_type_name;
    ExecuteFunction execute;
};

inline constexpr auto kStableCommands = std::tuple{
    CommandEntry<PotentialJointRequest>{
        "potential_joint",
        "Fit and certify Joint targets from geometry and map observations",
        "PotentialJointRequest",
        ExecutePotentialJointCommand
    },
    CommandEntry<PotentialRhbmRequest>{
        "potential_rhbm",
        "Run reconstruction, peeling, local and group fits from certified Joint results",
        "PotentialRhbmRequest",
        ExecutePotentialRhbmCommand
    },
    CommandEntry<QScoreRequest>{
        "qscore",
        "Compute Standard and Joint-peeled QScores from a certified Joint result and its original map",
        "QScoreRequest",
        ExecuteQScoreCommand
    },
    CommandEntry<PotentialDisplayRequest>{
        "potential_display",
        "Run potential display",
        "PotentialDisplayRequest",
        ExecutePotentialDisplayCommand
    },
    CommandEntry<ResultDumpRequest>{
        "result_dump",
        "Run result dump",
        "ResultDumpRequest",
        ExecuteResultDumpCommand
    },
    CommandEntry<MapSimulationRequest>{
        "map_simulation",
        "Run map simulation command",
        "MapSimulationRequest",
        ExecuteMapSimulationCommand
    },
    CommandEntry<RHBMTestRequest>{
        "rhbm_test",
        "Run RHBM simulation test",
        "RHBMTestRequest",
        ExecuteRHBMTestCommand
    },
    CommandEntry<ElementPredictionRequest>{
        "element_prediction",
        "Predict C, N, O or abstain using local geometry, JCE own signal and shell contrast from the original map",
        "ElementPredictionRequest",
        ExecuteElementPredictionCommand
    },
    CommandEntry<ElementModelTrainingRequest>{
        "element_model_training",
        "Fit a CNO open-set element model with leave-one-reconstruction-out calibration",
        "ElementModelTrainingRequest",
        ExecuteElementModelTrainingCommand
    },
};

#ifdef RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE
inline constexpr auto kExperimentalCommands = std::tuple{
    CommandEntry<MapVisualizationRequest>{
        "map_visualization",
        "Run map visualization",
        "MapVisualizationRequest",
        ExecuteMapVisualizationCommand
    },
    CommandEntry<PositionEstimationRequest>{
        "position_estimation",
        "Run atom position estimation",
        "PositionEstimationRequest",
        ExecutePositionEstimationCommand
    },
};
#endif

template <typename Visitor>
void VisitCommandCatalog(Visitor && visitor)
{
    std::apply([&visitor](const auto &... entries)
    {
        (static_cast<void>(visitor(entries)), ...);
    }, kStableCommands);
#ifdef RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE
    std::apply([&visitor](const auto &... entries)
    {
        (static_cast<void>(visitor(entries)), ...);
    }, kExperimentalCommands);
#endif
}

} // namespace rhbm_gem::core::command_internal

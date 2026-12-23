#pragma once

#include <cstddef>
#include <filesystem>
#include <string>
#include <unordered_map>
#include <vector>

#include <rhbm_gem/utils/domain/SamplingTypes.hpp>

namespace rhbm_gem::core {

enum class PainterType : int
{
    GAUS       = 0,
    COMPARISON = 2,
    DEMO       = 3,
    ATOM       = 4,
    SIGNAL     = 5,
    COLLECTIVE = 6
};

enum class PrinterType : int
{
    ATOM_POSITION  = 0,
    MAP_VALUE      = 1,
    GAUS_ESTIMATES = 2,
    ATOM_OUTLIER   = 3,
    JOINT_ESTIMATES = 4
};

enum class PotentialModel : int
{
    SINGLE_GAUS      = 0,
    FIVE_GAUS_CHARGE = 1,
    SINGLE_GAUS_USER = 2
};

enum class PartialCharge : int
{
    NEUTRAL = 0,
    PARTIAL = 1,
    AMBER   = 2
};

enum class TesterType : int
{
    BENCHMARK          = 0,
    DATA_OUTLIER       = 1,
    MEMBER_OUTLIER     = 2,
    MODEL_ALPHA_DATA   = 3,
    MODEL_ALPHA_MEMBER = 4
};

std::filesystem::path GetDefaultDataRootPath();
std::filesystem::path GetDefaultDatabasePath();

struct CommandDiagnostic
{
    std::string option_name;
    std::string message;
};

enum class CommandOutcome
{
    Completed,
    JointInitializationFailed,
    JointNotConverged,
    JointQualified,
    RhbmCompleted,
    RhbmReconstructionUnavailable,
    QScoreCompleted,
    QScorePartial,
    QScoreUnavailable
};

struct CommandResult
{
    bool succeeded{ false };
    std::vector<CommandDiagnostic> issues{};
    CommandOutcome outcome{ CommandOutcome::Completed };
};

struct CommandRequestBase
{
    int job_count{ 1 };
    int verbosity{ 3 };
    std::filesystem::path output_dir{};
};

struct PotentialJointRequest : public CommandRequestBase
{
    std::filesystem::path database_path{ GetDefaultDatabasePath() };
    std::filesystem::path model_file_path{};
    std::filesystem::path map_file_path{};
    std::vector<std::string> selected_chain_ids{};
    bool simulation_flag{ false };
    std::string saved_key_tag{ "model" };
};

struct PotentialRhbmRequest : public CommandRequestBase
{
    std::filesystem::path database_path{};
    std::string model_key_tag{ "model" };
    std::filesystem::path output_database{};
    std::filesystem::path model_file_path{};
};

struct QScoreRequest : public CommandRequestBase
{
    std::filesystem::path database_path{};
    std::string model_key_tag{ "model" };
    std::filesystem::path output_database{};
    std::filesystem::path map_file_path{};
};

struct PotentialDisplayRequest : public CommandRequestBase
{
    std::filesystem::path database_path{ GetDefaultDatabasePath() };
    PainterType painter_choice{ PainterType::GAUS };
    std::vector<std::string> model_key_tag_list{};
    std::unordered_map<std::string, std::vector<std::string>> reference_model_groups{};
    std::string pick_chain_id{};
    std::string veto_chain_id{};
    std::string pick_residue{};
    std::string veto_residue{};
    std::string pick_element{};
    std::string veto_element{};
    std::filesystem::path qscore_database{};
    std::filesystem::path joint_database{};
    std::unordered_map<std::string, std::filesystem::path> joint_databases{};
};

struct ResultDumpRequest : public CommandRequestBase
{
    std::filesystem::path database_path{ GetDefaultDatabasePath() };
    PrinterType printer_choice{ PrinterType::GAUS_ESTIMATES };
    std::vector<std::string> model_key_tag_list{};
    std::filesystem::path map_file_path{};
    std::filesystem::path joint_database{};
    std::unordered_map<std::string, std::filesystem::path> joint_databases{};
};

struct MapSimulationRequest : public CommandRequestBase
{
    std::filesystem::path model_file_path{};
    std::string map_file_name{ "sim_map" };
    PotentialModel potential_model_choice{ PotentialModel::FIVE_GAUS_CHARGE };
    PartialCharge partial_charge_choice{ PartialCharge::PARTIAL };
    bool exclude_hydrogen{ false };
    bool only_backbone{ false };
    double cutoff_distance{ 5.0 };
    double grid_spacing{ 0.5 };
    std::vector<double> blurring_width_list{ 1.50 };
};

struct RHBMTestRequest : public CommandRequestBase
{
    TesterType tester_choice{ TesterType::BENCHMARK };
    double alpha_r{ 0.1 };
    double alpha_g{ 0.2 };
};

struct ElementPredictionRequest : public CommandRequestBase
{
    std::filesystem::path database_path{};
    std::string model_key_tag{};
    std::filesystem::path atom_ids_path{};
    bool evaluate_labels{false};
    std::filesystem::path element_model_file{};
    bool coordinate_sensitivity{false};
    std::filesystem::path model_file_path{};
    std::filesystem::path map_file_path{};
    std::filesystem::path joint_database{};
};

struct ElementModelTrainingRequest : public CommandRequestBase
{
    std::filesystem::path training_manifest{};
};

#ifdef RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE
struct MapVisualizationRequest : public CommandRequestBase
{
    std::filesystem::path model_file_path{};
    std::filesystem::path map_file_path{};
    int atom_serial_id{ 1 };
    int sampling_size{ 100 };
    double window_size{ 5.0 };
};

struct PositionEstimationRequest : public CommandRequestBase
{
    std::filesystem::path map_file_path{};
    int iteration_count{ 15 };
    std::size_t knn_size{ 20 };
    double alpha{ 2.0 };
    double threshold_ratio{ 0.01 };
    double dedup_tolerance{ 1.0e-2 };
};
#endif

} // namespace rhbm_gem::core

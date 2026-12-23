#include "CoordinateSensitivity.hpp"
#include "PotentialAnalysis.hpp"
#include "SensitivityStatistics.hpp"
#include "core/estimator/joint_component/OriginalJointGrid.hpp"
#include "core/features/JointSignalFeatures.hpp"
#include "data/io/detail/JointResultJson.hpp"
#include "data/io/file/PdbFormat.hpp"
#include "utils/domain/FileFingerprint.hpp"

#include <rhbm_gem/data/io/ModelMapFileIO.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/FilePathHelper.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#include <boost/hash2/sha2.hpp>
#include <boost/json.hpp>

#include <algorithm>
#include <fstream>
#include <map>
#include <set>
#include <sstream>

#ifdef _WIN32
#include <process.h>
#else
#include <cerrno>
#include <spawn.h>
#include <sys/wait.h>
extern char **environ;
#endif

namespace rhbm_gem::core::command_internal {
namespace {

namespace fs = std::filesystem;
namespace json = boost::json;
using namespace classifier;
using Clock = std::chrono::steady_clock;
using Output = std::map<int, const AtomObject *>;

std::string Sha256(std::string_view bytes)
{
    boost::hash2::sha2_256 hash;
    hash.update(bytes.data(), bytes.size());
    return boost::hash2::to_string(hash.result());
}

void Helper(const std::vector<fs::path> & arguments)
{
    const auto script = FittedClassificationModel::BundledPath().parent_path().parent_path() / "element_sensitivity.py";
    if (!fs::is_regular_file(script))
        throw std::runtime_error("Missing installed coordinate sensitivity helper: " + script.string());
#ifdef _WIN32
    std::vector<std::wstring> args{L"python", L"-B", L"\"" + script.wstring() + L"\""};
    for (const auto & arg : arguments) args.push_back(L"\"" + arg.wstring() + L"\"");
    std::vector<const wchar_t *> argv;
    for (const auto & arg : args) argv.push_back(arg.c_str());
    argv.push_back(nullptr);
    if (_wspawnvp(_P_WAIT, argv.front(), argv.data()) == 0) return;
#else
    std::vector<std::string> args{"python3", "-B", script.string()};
    for (const auto & arg : arguments) args.push_back(arg.string());
    std::vector<char *> argv;
    for (auto & arg : args) argv.push_back(arg.data());
    argv.push_back(nullptr);
    pid_t pid{};
    if (posix_spawnp(&pid, argv.front(), nullptr, nullptr, argv.data(), environ) == 0)
    {
        int status{};
        pid_t result;
        do { result = waitpid(pid, &status, 0); } while (result < 0 && errno == EINTR);
        if (result == pid && WIFEXITED(status) && WEXITSTATUS(status) == 0) return;
    }
#endif
    throw std::runtime_error("Coordinate sensitivity helper failed during " + arguments.front().string() +
        ". Check Python on PATH and install dependencies with python3 -m pip install numpy gemmi matplotlib.");
}

json::object ReadJson(const fs::path & path)
{
    std::ifstream file(path);
    return json::parse(file).as_object();
}

void WriteJson(const fs::path & path, const json::object & data)
{
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open(path, std::ios::binary);
    out << json::serialize(data) << '\n';
    out.close();
}

void SelectOutput(ModelObject & model, const Output & output)
{
    model.SelectAtoms([&](const AtomObject & atom) {
        const auto it = output.find(atom.GetSerialID());
        if (it == output.end()) return false;
        const auto & expected = *it->second;
        if (atom.GetChainID() != expected.GetChainID() || atom.GetSequenceID() != expected.GetSequenceID() ||
            atom.GetComponentID() != expected.GetComponentID() || atom.GetAtomID() != expected.GetAtomID() ||
            atom.GetElement() == Element::HYDROGEN || atom.IsMainChainAtom() != expected.IsMainChainAtom() ||
            (IsUsableClassificationLabel(expected.GetElement()) && atom.GetElement() != expected.GetElement()))
            throw std::runtime_error("Output identity or label mismatch for serial " +
                std::to_string(atom.GetSerialID()));
        return true;
    });
    if (model.GetSelectedAtomCount() != output.size())
        throw std::runtime_error("Original non-hydrogen Output serials cannot be reconstructed.");
}

void VerifyBaseline(const ModelObject & snapshot, ModelObject & original, const MapObject & map, const Output & output)
{
    SelectOutput(original, output);
    // Geometry also uses atoms outside the Output selection.
    if (original.GetAtomList().size() != snapshot.GetAtomList().size())
        throw std::invalid_argument("Original model atom count differs from the Joint baseline.");
    for (const auto & atom : original.GetAtomList())
    {
        if (atom->GetElement() == Element::HYDROGEN) continue;
        const auto * saved = snapshot.FindAtomPtr(atom->GetSerialID());
        if (!saved || saved->GetElement() == Element::HYDROGEN || saved->GetPosition() != atom->GetPosition())
            throw std::invalid_argument("Original model position or atom identity differs for serial " +
                std::to_string(atom->GetSerialID()));
    }
    const detail::OriginalJointGrid grid(*snapshot.GetAnalysisView().GetJointResult(), &snapshot);
    for (const auto & [serial, atom] : output)
    {
        const auto samples = grid.Collect(atom->GetPosition());
        if (samples.empty()) throw std::invalid_argument("Missing baseline Output grid for serial " + std::to_string(serial));
        for (const auto & obs : samples)
        {
            if (obs.global_grid_index >= map.GetMapValueArraySize() || obs.map_value != map.GetMapValue(obs.global_grid_index))
                throw std::invalid_argument("Baseline grid sample differs from original map for serial " +
                    std::to_string(serial));
        }
    }
}

std::unique_ptr<ModelObject> PerturbedModel(const fs::path & source, const fs::path & folder,
    const json::object & report, int step, JointAnalysisMetadata & metadata)
{
    const bool pdb = path_helper::GetExtension(source) == ".pdb";
    const std::string name = pdb ? "vectors.txt" : std::to_string(step) + ".cif";
    const auto path = folder / name;
    const auto sha = FileSha256(path);
    if (report.at("files").as_object().at(name).as_string() != sha)
        throw std::runtime_error("Coordinate helper output SHA-256 mismatch: " + name);
    if (!pdb)
    {
        metadata.model_path = path.string();
        metadata.model_sha256 = sha;
        return ReadModel(path);
    }
    std::ifstream input(source, std::ios::binary), displacements(path);
    displacements.imbue(std::locale::classic());
    return PdbFormat(&displacements, step / 100.).ReadModel(input, source.string());
}

SensitivityRun DescribeRun(const JointAnalysisResult & fit, CommandOutcome outcome)
{
    SensitivityRun run;
    json::array sweeps;
    for (const auto & component : fit.components) sweeps.emplace_back(component.search_sweeps);
    run.sweeps = json::serialize(sweeps);
    if (outcome == CommandOutcome::JointQualified)
    {
        // Report the old availability denominator without reconstructing any Halo.
        if (fit.selection_domain->FittingCount() < fit.atom_ids.size())
        {
            const auto accepted = features::ExtractAcceptedJointSignal(fit);
            run.legacy_donor_unavailable = std::ranges::none_of(fit.target_evidence->point_atoms, [&](const auto & point) {
                return point.local_conditioning == "Adequate" &&
                    accepted.points.at(std::stoi(fit.atom_ids.at(point.atom))).boundary ==
                        joint_component::WidthBoundaryStatus::Interior;
            });
        }
        return run;
    }
    if (outcome == CommandOutcome::JointInitializationFailed)
    {
        run.exit_code = 2;
        run.reason = fit.initialization.reason;
    }
    else
    {
        run.exit_code = 3;
        for (const auto & check : fit.evidence)
            if ((check.status == JointCheckStatus::Failed || check.status == JointCheckStatus::Unavailable) &&
                !check.reason.empty())
                run.reason += check.name + "=" + check.reason + " ";
        for (const auto & component : fit.components)
            run.reason += component.id + "=" + component.stop_reason + " ";
    }
    if (run.reason.empty()) run.reason = "Joint result unavailable (exit " + std::to_string(run.exit_code) + ")";
    return run;
}

} // namespace

void ResolveSensitivityInputs(ElementPredictionRequest & request, const ModelObject & model)
{
    const auto & joint = model.GetAnalysisView().GetJointResult();
    if (!joint || PotentialOutcome(*joint) != CommandOutcome::JointQualified || joint->joint_run_id.empty())
        throw std::invalid_argument("Coordinate sensitivity requires a qualified Joint baseline with a run ID.");
    const auto & m = joint->metadata;
    if (!m.solver || m.solver->bcd_policy_version != BcdPolicyContractVersion || m.solver->bcd_maximum_sweeps != 1000)
        throw std::invalid_argument("Rebuild the baseline with potential_joint using BCD v3 and 1000 sweeps.");
    const auto resolve = [](fs::path & path, const std::string & stored, const std::string & option) {
        if (path.empty()) path = stored;
        if (!fs::is_regular_file(path))
            throw std::invalid_argument("Cannot locate the original file " + path.string() + ". Supply " + option + ".");
        path = fs::absolute(path);
    };
    resolve(request.model_file_path, m.model_path, "--model");
    resolve(request.map_file_path, m.map_path, "--map");
}

void RunCoordinateSensitivity(const ElementPredictionRequest & request, const ClassificationPublication & publication,
    const ModelObject & model, const ElementClassifier & classifier, std::span<const int> targets,
    const StratifiedClassificationEvaluation & baseline, const json::object & prediction_metadata)
{
    if (!baseline.all.labeled_count)
        throw std::invalid_argument("Coordinate sensitivity requires usable non-hydrogen labels among selected targets.");
    const auto & warnings = prediction_metadata.at("warnings").as_array();
    const auto & fit = *model.GetAnalysisView().GetJointResult();
    const auto & saved = fit.metadata;
    const auto & source = request.model_file_path;
    const auto & work = publication.Folder();
    const auto database_time = fs::last_write_time(request.database_path);
    const auto joint_time = request.joint_database.empty() ? fs::file_time_type{} : fs::last_write_time(request.joint_database);
    const auto ids_sha = request.atom_ids_path.empty() ? std::string{} : FileSha256(request.atom_ids_path);
    const auto verify_sources = [&] {
        if (FileSha256(source) != saved.model_sha256)
            throw std::invalid_argument("Original model SHA-256 mismatch. Verify --model.");
        if (FileSha256(request.map_file_path) != saved.map_sha256)
            throw std::invalid_argument("Original map SHA-256 mismatch. Verify --map.");
    };
    verify_sources();
    Output output;
    for (const auto * atom : model.GetSelectedAtoms())
        if (atom->GetElement() != Element::HYDROGEN) output.emplace(atom->GetSerialID(), atom);
    auto inputs = saved;
    inputs.model_path = source.string();
    inputs.map_path = request.map_file_path.string();
    // The workflow only reads these observations. Normalize the shared map once.
    auto map = LoadPotentialMap(inputs);
    if (inputs.grid_size != saved.grid_size || inputs.grid_spacing != saved.grid_spacing || inputs.origin != saved.origin ||
        inputs.map_normalization->requested != saved.map_normalization->requested ||
        inputs.map_normalization->applied != saved.map_normalization->applied ||
        inputs.map_normalization->divisor != saved.map_normalization->divisor)
        throw std::invalid_argument("Original map grid, origin, spacing or normalization differs from the Joint baseline.");
    VerifyBaseline(model, *ReadModel(source), *map, output);
    Helper({"check", work});

    std::string serials, labels, selected, chain_roles;
    for (const auto & [serial, atom] : output)
    {
        serials += std::to_string(serial) + "\n";
        labels += std::to_string(serial) + " " + std::to_string(static_cast<int>(atom->GetElement())) + "\n";
    }
    std::set<std::string> chains;
    std::vector<ElementPrediction> missing;
    for (int id : targets)
    {
        selected += std::to_string(id) + "\n";
        chain_roles += std::to_string(id) + (output.at(id)->IsMainChainAtom() ? " main\n" : " side\n");
        chains.insert(output.at(id)->GetChainID());
        missing.push_back(ElementPrediction{.serial = id});
    }
    const auto unavailable = EvaluateClassificationByChain(model, missing);
    auto control = DescribeRun(fit, CommandOutcome::JointQualified);
    control.evaluation = baseline;
    control.csv_sha256 = prediction_metadata.at("csv_sha256").as_string();
    control.seconds = prediction_metadata.at("seconds").as_object().at("total_to_metadata").to_number<double>();

    json::array vectors;
    json::object report;
    json::value software;
    const auto refit = [&](int seed, int step) {
        const auto folder = work / std::to_string(seed);
        if (step == 1)
        {
            fs::create_directory(folder);
            Helper({"prepare", folder, source, *saved.model_sha256, std::to_string(seed)});
            report = ReadJson(folder / "seed.json");
            if (report.at("seed").to_number<int>() != seed || report.at("source_sha256").as_string() != *saved.model_sha256 ||
                !report.at("eligible").to_number<std::size_t>() || report.at("vectors_sha256").as_string().size() != 64)
                throw std::runtime_error("Coordinate generation report does not match input.");
            vectors.emplace_back(report);
        }
        const auto start = Clock::now();
        Logger::Log(LogLevel::Info, "Coordinate sensitivity seed " + std::to_string(seed) +
            ", sigma " + std::to_string(step) + "/100 angstrom");
        auto metadata = inputs;
        auto perturbed = PerturbedModel(source, folder, report, step, metadata);
        SelectOutput(*perturbed, output);
        const auto outcome = FitPotentialModel(*perturbed, *map, std::move(metadata), request.job_count, true);
        const auto & result = *perturbed->GetAnalysisView().GetJointResult();
        if (software.is_null()) software = joint_result_io::Metadata(result.metadata).at("software");
        auto run = DescribeRun(result, outcome);
        if (!run.exit_code)
        {
            const auto features = PrepareClassificationFeatures(*perturbed, targets);
            const auto predictions = classifier.Predict(features.targets, request.job_count);
            run.evaluation = EvaluateClassificationByChain(model, predictions);
            std::ostringstream csv;
            csv.imbue(std::locale::classic());
            WritePredictionCsv(csv, *perturbed, features, predictions);
            run.csv_sha256 = Sha256(csv.view());
        }
        run.seconds = std::chrono::duration<double>(Clock::now() - start).count();
        if (step == 10) fs::remove_all(folder);
        return run;
    };

    const auto summary_path = publication.Staged(PredictionFile::Summary);
    const auto runs_path = publication.Staged(PredictionFile::Runs);
    const auto plot_path = publication.Staged(PredictionFile::Plot);
    std::ofstream runs(runs_path), summary(summary_path);
    runs.exceptions(std::ios::badbit | std::ios::failbit);
    summary.exceptions(std::ios::badbit | std::ios::failbit);
    auto metadata = EvaluateSensitivitySchedule(runs, summary, control, unavailable, refit);
    runs.close();
    summary.close();

    std::string selection = std::to_string(targets.size()) + "/" + std::to_string(output.size()) + " Output atoms";
    if (chains.size() == 1) selection += ", chain " + *chains.begin();
    else selection += ", " + std::to_string(chains.size()) + " chains";
    const auto description = work / "plot.json";
    WriteJson(description, {{"key",request.model_key_tag},{"selection",selection},{"classifier",classifier.Model().Version()},
        {"source",prediction_metadata.at("model_source")},{"k",kClassificationNeighbors},{"warnings",warnings}});
    Helper({"plot", summary_path, description, plot_path});

    metadata["output_format_version"] = 1;
    metadata["model_key"] = request.model_key_tag;
    metadata["joint_run_id"] = prediction_metadata.at("joint_run_id");
    metadata["baseline_csv_sha256"] = control.csv_sha256;
    metadata["artifact_sha256"] = classifier.Model().ArtifactSha256();
    metadata["model_version"] = classifier.Model().Version();
    metadata["model_source"] = prediction_metadata.at("model_source");
    metadata["k"] = kClassificationNeighbors;
    metadata["workers"] = request.job_count;
    metadata["baseline"] = joint_result_io::Metadata(saved);
    metadata["software"] = std::move(software);
    metadata["model_path"] = inputs.model_path;
    metadata["model_format"] = path_helper::GetExtension(source);
    metadata["model_sha256"] = *saved.model_sha256;
    metadata["map_path"] = inputs.map_path;
    metadata["map_sha256"] = *saved.map_sha256;
    metadata["map_bytes_reread"] = true;
    metadata["output_serial_sha256"] = Sha256(serials);
    metadata["output_labels_sha256"] = Sha256(labels);
    metadata["target_serial_sha256"] = Sha256(selected);
    metadata["target_chain_roles_sha256"] = Sha256(chain_roles);
    metadata["main_chain_count"] = baseline.main_chain.labeled_count + baseline.main_chain.excluded_label_count;
    metadata["side_chain_count"] = baseline.side_chain.labeled_count + baseline.side_chain.excluded_label_count;
    metadata["output_count"] = output.size();
    metadata["target_count"] = targets.size();
    metadata["labeled_count"] = baseline.all.labeled_count;
    metadata["excluded_label_count"] = baseline.all.excluded_label_count;
    metadata["selection"] = selection;
    metadata["rng"] = "Generator(PCG64([seed, int(model_sha256, 16)])).standard_normal((N, 3)), paired across sigma";
    metadata["vector_encoding"] = "eligible rows in source order, little-endian binary64, C order";
    metadata["vectors"] = std::move(vectors);
    metadata["packages"] = ReadJson(work / "packages.json");
    metadata["warnings"] = warnings;
    metadata["runs_sha256"] = FileSha256(runs_path);
    metadata["summary_sha256"] = FileSha256(summary_path);
    metadata["png_sha256"] = FileSha256(plot_path);
    verify_sources();
    const auto artifact = request.element_model_file.empty() ? FittedClassificationModel::BundledPath() : request.element_model_file;
    if (FileSha256(artifact) != classifier.Model().ArtifactSha256() ||
        (!ids_sha.empty() && FileSha256(request.atom_ids_path) != ids_sha) ||
        fs::last_write_time(request.database_path) != database_time ||
        (!request.joint_database.empty() && fs::last_write_time(request.joint_database) != joint_time))
        throw std::runtime_error("Classifier, target list or database changed during coordinate sensitivity.");
    WriteJson(publication.Staged(PredictionFile::SensitivityMetadata), metadata);
}

} // namespace rhbm_gem::core::command_internal

#include "core/classifier/ClassificationDataset.hpp"
#include "core/estimator/joint_component/ContributorReconstruction.hpp"
#include "utils/domain/FileFingerprint.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <boost/json.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <ranges>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace rhbm_gem::core::classifier {

namespace {

namespace json = boost::json;
using Clock = std::chrono::steady_clock;
using Status = JointCheckStatus;

struct ManifestSource
{
    ClassificationSource source;
    std::optional<std::string> model_sha256, map_sha256;
};

std::string ReadManifestText(const json::object & object, const char * key)
{
    auto result = json::value_to<std::string>(object.at(key));
    if (result.empty() || std::ranges::any_of(result, [](unsigned char c) { return c < 32; }))
        throw std::invalid_argument(std::string("Invalid manifest field: ") + key);
    return result;
}

std::optional<std::string> ReadFingerprint(const json::object & object, const char * key)
{
    if (!object.contains(key)) return std::nullopt;
    auto digest = ReadManifestText(object, key);
    if (digest.size() != 64 || !std::ranges::all_of(digest, [](char c)
        { return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f'); }))
        throw std::invalid_argument(std::string("Invalid SHA-256 in manifest field: ") + key);
    return digest;
}

std::vector<ManifestSource> ReadSources(const std::filesystem::path & manifest)
{
    std::ifstream input(manifest, std::ios::binary);
    if (!input) throw std::runtime_error("Cannot read dataset manifest: " + manifest.string());
    std::ostringstream contents;
    contents << input.rdbuf();
    const auto document = json::parse(contents.str());
    const auto & root = document.as_object();
    if (root.size() != 2 || json::value_to<int>(root.at("dataset_version")) != 1)
        throw std::invalid_argument("Expected dataset manifest version 1.");
    std::vector<ManifestSource> entries;
    std::set<std::pair<std::filesystem::path, std::string>> identities;
    for (const auto & value : root.at("sources").as_array())
    {
        const auto & fields = value.as_object();
        for (const auto & field : fields)
            if (field.key() != "database" && field.key() != "model_key" &&
                field.key() != "validation_group" && field.key() != "map_family" &&
                field.key() != "model_sha256" && field.key() != "map_sha256")
                throw std::invalid_argument("Unknown source manifest field: " + std::string(field.key()));
        ManifestSource entry;
        auto & source = entry.source;
        source.database = std::filesystem::canonical(
            manifest.parent_path() / ReadManifestText(fields, "database"));
        if (!std::filesystem::is_regular_file(source.database))
            throw std::invalid_argument("Expected a regular database file: " + source.database.string());
        source.model_key = ReadManifestText(fields, "model_key");
        source.validation_group = ReadManifestText(fields, "validation_group");
        if (fields.contains("map_family")) source.map_family = ReadManifestText(fields, "map_family");
        entry.model_sha256 = ReadFingerprint(fields, "model_sha256");
        entry.map_sha256 = ReadFingerprint(fields, "map_sha256");
        if (!identities.emplace(source.database, source.model_key).second)
            throw std::invalid_argument("Duplicate classification source: " + source.Identity());
        entries.push_back(std::move(entry));
    }
    if (entries.empty()) throw std::invalid_argument("The dataset manifest has no sources.");
    std::ranges::sort(entries, [](const auto & lhs, const auto & rhs) {
        return std::tie(lhs.source.database, lhs.source.model_key) <
            std::tie(rhs.source.database, rhs.source.model_key);
    });
    return entries;
}

double SecondsSince(Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

} // namespace

std::string ClassificationSource::Identity() const
{
    // Length framing keeps the string unambiguous for arbitrary paths and keys.
    const auto path = database.generic_string();
    return std::to_string(path.size()) + ":" + path + ":" + model_key;
}

bool ClassificationSample::HasLabel() const
{
    return element > Element::HYDROGEN && element <= Element::THORIUM;
}

std::vector<ClassificationSample> BuildClassificationSamples(
    const ModelObject & model, ClassificationSource & source, std::size_t source_index)
{
    auto & source_exclusions = source.exclusions;
    const auto & joint = model.GetAnalysisView().GetJointResult();
    std::map<int, std::size_t> output_indices;
    std::map<int, double> log_widths;
    std::optional<joint_component::WidthBounds> width_bounds;
    std::vector<const JointAtomPointValidation *> evidence;
    bool qualified = false;
    if (joint)
    {
        source.metadata = joint->metadata;
        source.joint_parameterization = joint->parameterization_contract;
        const auto & metadata = *source.metadata;
        if (!metadata.model_sha256) source_exclusions.emplace_back("missing-model-sha256");
        if (!metadata.map_sha256) source_exclusions.emplace_back("missing-map-sha256");
        if (!metadata.map_normalization) source_exclusions.emplace_back("missing-map-normalization");
        if (!metadata.software) source_exclusions.emplace_back("missing-software-provenance");
        if (!metadata.solver || metadata.solver->contract_version != JointSolverProvenanceContractVersion)
            source_exclusions.emplace_back("incompatible-or-missing-solver-contract");
        if (joint->parameterization_contract != JointBufferExpansionParameterizationContract ||
            !joint->selection_domain || !joint->selection_domain->IsValid(joint->atom_ids.size()) ||
            joint->selection_domain->contributor_policy != BufferExpansionContributorPolicy)
            source_exclusions.emplace_back("incompatible-or-missing-joint-selection-contract");
        if (joint->contributor_reconstruction)
        {
            const auto & reconstruction = *joint->contributor_reconstruction;
            source.reconstruction_contract = reconstruction.contract;
            if (reconstruction.contract != ContributorReconstructionContractVersion ||
                reconstruction.donor_policy != ContributorReconstructionDonorPolicy)
                source_exclusions.emplace_back("incompatible-reconstruction-contract");
        }
        if (joint->selection_domain)
            for (const auto index : joint->selection_domain->output_indices)
            {
                const auto & id = joint->atom_ids.at(index);
                const auto serial = std::stoi(id);
                if (std::to_string(serial) != id || !output_indices.emplace(serial, index).second)
                    throw std::invalid_argument("Invalid or duplicate Output atom identity: " + id);
            }
        qualified = IsQualifiedJointAnalysisResult(*joint);
        evidence.resize(joint->atom_ids.size());
        if (joint->target_evidence)
            for (const auto & point : joint->target_evidence->point_atoms)
                evidence.at(point.atom) = &point;
        if (qualified)
        {
            // Only classify widths against persisted calibration evidence.
            if (std::ranges::any_of(joint->evidence, [](const auto & check) {
                return check.name == "global-width-calibration" && check.status == Status::Passed;
            }))
                width_bounds = detail::AcceptedWidthBounds(*joint);
            for (const auto & component : joint->components)
            {
                if (!component.state) continue;
                const auto & atoms = component.layout ? component.layout->full_atoms : component.atoms;
                for (std::size_t local = 0; local < atoms.size(); ++local)
                {
                    const auto atom = atoms[local];
                    const int serial = std::stoi(joint->atom_ids.at(atom));
                    if (output_indices.contains(serial))
                        log_widths.emplace(serial, component.state->log_tau.at(local));
                }
            }
        }
    }
    else source_exclusions.emplace_back("missing-joint-result");

    // Selection remains available on failed/legacy entries with no Joint domain.
    const bool recorded_outputs = joint && joint->selection_domain.has_value();
    if (!recorded_outputs)
        for (const auto * atom : model.GetSelectedAtoms())
            if (atom->GetElement() != Element::HYDROGEN)
                output_indices.emplace(atom->GetSerialID(), 0);

    auto rows = qualified ? BuildLocalFittingFeatureRows(model) : std::vector<LocalFittingFeatureRow>{};
    std::map<int, LocalFittingFeatureRow *> by_serial;
    for (auto & row : rows)
        if (!by_serial.emplace(row.serial_id, &row).second)
            throw std::invalid_argument("Duplicate local fitting feature identity: " + std::to_string(row.serial_id));

    std::vector<ClassificationSample> samples;
    samples.reserve(output_indices.size());
    for (const auto & [serial, index] : output_indices)
    {
        const auto * atom = model.FindAtomPtr(serial);
        if (!atom || atom->GetElement() == Element::HYDROGEN)
            throw std::invalid_argument("Unknown or hydrogen Output atom: " + std::to_string(serial));
        ClassificationSample sample;
        sample.source_index = source_index;
        sample.element = atom->GetElement();
        auto & quality = sample.quality;
        quality.role = FittingRole::OutputTarget;
        if (joint)
        {
            quality.joint_qualification = qualified ? Status::Passed :
                (joint->runtime_convergence == Status::Failed || joint->target_runtime_convergence == Status::Failed ||
                    !joint->initialization.valid ? Status::Failed : Status::Unavailable);
            if (joint->contributor_reconstruction) quality.reconstruction = Status::Passed;
        }
        if (recorded_outputs && evidence[index])
        {
            quality.parameter_validity = evidence[index]->parameter_validity;
            quality.local_conditioning = evidence[index]->local_conditioning;
            quality.point_quality = evidence[index]->point_quality;
            quality.joint_reason = evidence[index]->reason;
        }
        const auto view = AtomLocalPotentialView::For(*atom);
        bool accepted = false;
        if (view.IsAvailable())
        {
            const auto & stage = view.GetJointStageEstimate();
            if (stage.source.method == EstimateMethod::JointComponents &&
                stage.source.role == FittingRole::OutputTarget)
            {
                sample.joint_run_id = stage.source.run_id;
                quality.local_convergence = stage.convergence;
                if (quality.joint_reason.empty()) quality.joint_reason = stage.reason;
                accepted = qualified && stage.convergence == Status::Passed && stage.point.has_value() &&
                    quality.parameter_validity == Status::Passed;
            }
        }
        if (accepted && width_bounds && log_widths.contains(serial))
            quality.width_boundary = width_bounds->Classify(log_widths.at(serial));

        sample.local_features.serial_id = serial;
        sample.local_features.features.fill(std::numeric_limits<double>::quiet_NaN());
        if (accepted && by_serial.contains(serial))
            sample.local_features = std::move(*by_serial.at(serial));
        if (!qualified) sample.exclusions.emplace_back("joint-result-unqualified");
        else if (!accepted) sample.exclusions.emplace_back("missing-accepted-joint-point");
        if (quality.reconstruction != Status::Passed)
            sample.exclusions.emplace_back("contributor-reconstruction-unavailable");
        if (sample.joint_run_id.empty()) sample.exclusions.emplace_back("missing-joint-run-id");
        if (!sample.HasLabel()) sample.exclusions.emplace_back("unsupported-or-unknown-element");
        for (std::size_t feature = 0; feature < kLocalFittingFeatureCount; ++feature)
        {
            if (std::isfinite(sample.local_features.features[feature])) continue;
            sample.missing.set(feature);
            std::string reason = "unavailable: " + std::string(kLocalFittingFeatureNames[feature]);
            const auto * detail_reason = feature == 2 ? &sample.local_features.signal_peeling_ratio_unavailable_reason :
                feature == 3 ? &sample.local_features.tail_peeling_ratio_unavailable_reason : nullptr;
            if (detail_reason && !detail_reason->empty()) reason += " (" + *detail_reason + ")";
            sample.exclusions.push_back(std::move(reason));
        }
        samples.push_back(std::move(sample));
    }
    return samples;
}

ClassificationDataset LoadClassificationDataset(const std::filesystem::path & manifest_path,
    const std::function<void(const ModelObject &, std::size_t)> & inspect_model)
{
    const auto manifest = std::filesystem::canonical(manifest_path);
    ClassificationDataset dataset;
    dataset.manifest_sha256 = FileSha256(manifest);
    auto entries = ReadSources(manifest);
    if (dataset.manifest_sha256 != FileSha256(manifest))
        throw std::runtime_error("Dataset manifest changed while being read.");
    std::map<std::pair<std::string, std::string>, std::string> fingerprints;
    std::unique_ptr<DataRepository> repository;
    std::filesystem::path database;
    for (auto & entry : entries)
    {
        auto & source = entry.source;
        try
        {
            const auto load_start = Clock::now();
            if (database != source.database)
            {
                repository = std::make_unique<DataRepository>(source.database, DataRepository::Access::ReadOnly);
                database = source.database;
            }
            const auto model = repository->LoadModel(source.model_key);
            dataset.loading_seconds += SecondsSince(load_start);

            const auto reconstruction_start = Clock::now();
            auto samples = BuildClassificationSamples(*model, source, dataset.sources.size());
            dataset.reconstruction_seconds += SecondsSince(reconstruction_start);
            const auto model_hash = source.metadata ? source.metadata->model_sha256 : std::nullopt;
            const auto map_hash = source.metadata ? source.metadata->map_sha256 : std::nullopt;
            if ((entry.model_sha256 && entry.model_sha256 != model_hash) ||
                (entry.map_sha256 && entry.map_sha256 != map_hash))
                throw std::invalid_argument("Expected input fingerprint does not match the saved Joint metadata.");
            if (model_hash && map_hash)
            {
                const auto [first, inserted] = fingerprints.emplace(
                    std::pair{*model_hash, *map_hash}, source.Identity());
                if (!inserted)
                    throw std::invalid_argument("Repeated Model/Map pair already present as " + first->second +
                        ". Choose one fitting run or chain selection for that pair.");
            }
            if (inspect_model) inspect_model(*model, dataset.sources.size());
            std::ranges::move(samples, std::back_inserter(dataset.samples));
        }
        catch (const std::exception & error)
        {
            throw std::runtime_error(source.Identity() + ": " + error.what());
        }
        dataset.sources.push_back(std::move(source));
    }
    return dataset;
}

} // namespace rhbm_gem::core::classifier

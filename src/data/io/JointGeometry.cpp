#include "JointGeometry.hpp"
#include "file/CifFormat.hpp"
#include "file/PdbFormat.hpp"
#include "utils/domain/FileFingerprint.hpp"

#include <rhbm_gem/data/io/ModelMapFileIO.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/FilePathHelper.hpp>

#include <boost/endian/conversion.hpp>
#include <boost/hash2/sha2.hpp>
#include <boost/json.hpp>
#include <bit>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <unordered_set>

namespace rhbm_gem {
namespace {
namespace fs = std::filesystem;
namespace json = boost::json;

bool IsCif(const fs::path & path)
{
    const auto ext = path_helper::GetExtension(path);
    return ext == ".cif" || ext == ".mmcif" || ext == ".mcif";
}

void ValidateGeometry(const ModelObject & model)
{
    if (model.GetAtomList().empty()) throw std::runtime_error("No usable Joint geometry.");
    for (const auto & atom : model.GetAtomList())
    {
        if (model.FindAtomPtr(atom->GetSerialID()) != atom.get())
            throw std::runtime_error("Duplicate serial in Joint geometry.");
        for (const auto coordinate : atom->GetPositionRef())
            if (!std::isfinite(coordinate)) throw std::runtime_error("Non-finite Joint coordinate.");
    }
}

std::string ManifestDigest(const json::object & payload)
{
    const auto bytes = json::serialize(payload);
    boost::hash2::sha2_256 hash;
    hash.update(bytes.data(), bytes.size());
    return boost::hash2::to_string(hash.result());
}

std::unique_ptr<ModelObject> ReadManifest(std::istream & input, JointAnalysisMetadata & metadata)
{
    const auto file = json::parse(input, {}, {.numbers = json::number_precision::precise});
    const auto & payload = file.at("geometry").as_object();
    if (payload.at("version").as_int64() != 1 || file.at("sha256").as_string() != ManifestDigest(payload))
        throw std::runtime_error("Invalid Joint geometry manifest version or checksum.");
    metadata.model_path = json::value_to<std::string>(payload.at("model_path"));
    metadata.model_sha256 = json::value_to<std::string>(payload.at("model_sha256"));
    if (!IsCif(metadata.model_path) || metadata.model_sha256->size() != 64 ||
        metadata.model_sha256->find_first_not_of("0123456789abcdef") != std::string::npos)
        throw std::runtime_error("Invalid original model identity in Joint geometry manifest.");
    json::value_to<int>(payload.at("model_number"));
    std::vector<std::unique_ptr<AtomObject>> atoms;
    std::size_t previous{};
    for (const auto & row : payload.at("atoms").as_array())
    {
        const auto index = json::value_to<std::size_t>(row.at("source_row"));
        if (index <= previous) throw std::runtime_error("Invalid row order in Joint geometry manifest.");
        previous = index;
        auto atom = std::make_unique<AtomObject>();
        atom->SetSerialID(json::value_to<int>(row.at("serial")));
        atom->SetPosition(json::value_to<std::array<double, 3>>(row.at("position")));
        atom->SetChainID(json::value_to<std::string>(row.at("chain")));
        if (row.at("hydrogen").as_bool()) atom->SetElement(Element::HYDROGEN);
        atoms.emplace_back(std::move(atom));
    }
    return std::make_unique<ModelObject>(std::move(atoms));
}

void HashSerial(boost::hash2::sha2_256 & hash, const AtomObject & atom)
{
    const auto serial = boost::endian::native_to_little(static_cast<std::int32_t>(atom.GetSerialID()));
    hash.update(&serial, sizeof(serial));
}
} // namespace

void WriteJointGeometryManifest(const fs::path & model_path, const fs::path & manifest_path)
{
    if (!IsCif(model_path) || path_helper::GetExtension(manifest_path) != ".json" ||
        (fs::exists(manifest_path) && fs::equivalent(model_path, manifest_path)))
        throw std::invalid_argument("Provide an mmCIF source and a separate .json geometry manifest.");
    const auto digest = FileSha256(model_path);
    std::ifstream input(model_path, std::ios::binary);
    CifGeometryRows rows;
    const auto model = CifFormat{}.ReadModel(input, model_path.string(), &rows);
    ValidateGeometry(*model);
    if (digest != FileSha256(model_path)) throw std::runtime_error("Original model changed during import.");
    json::array atoms;
    for (const auto & atom : model->GetAtomList())
        atoms.emplace_back(json::object{
            {"source_row", rows.atom_site_rows.at(atoms.size())},
            {"serial", atom->GetSerialID()}, {"chain", atom->GetChainID()},
            {"position", json::value_from(atom->GetPositionRef())},
            {"hydrogen", atom->GetElement() == Element::HYDROGEN}});
    const json::object geometry{{"version", 1}, {"model_path", fs::absolute(model_path).string()},
        {"model_sha256", digest}, {"model_number", rows.model_number}, {"atoms", std::move(atoms)}};
    std::ofstream output(manifest_path, std::ios::binary);
    output << json::object{{"sha256", ManifestDigest(geometry)}, {"geometry", geometry}};
    output.close();
    if (!output) throw std::runtime_error("Cannot write Joint geometry manifest: " + manifest_path.string());
}

std::unique_ptr<ModelObject> ReadJointGeometry(const fs::path & path, JointAnalysisMetadata * metadata)
{
    const auto digest = FileSha256(path);
    std::ifstream input(path, std::ios::binary);
    JointAnalysisMetadata source;
    source.model_path = fs::absolute(path).string();
    source.model_sha256 = digest;
    const auto extension = path_helper::GetExtension(path);
    std::unique_ptr<ModelObject> model;
    if (IsCif(path)) model = CifFormat{}.ReadGeometry(input, path.string());
    else if (extension == ".pdb") model = PdbFormat::ReadGeometry(input);
    else if (extension == ".json") model = ReadManifest(input, source);
    else throw std::invalid_argument("Expected a PDB, mmCIF or Joint geometry manifest: " + path.string());
    ValidateGeometry(*model);
    if (digest != FileSha256(path)) throw std::runtime_error("Joint geometry input changed during import.");
    if (metadata)
    {
        metadata->model_path = source.model_path;
        metadata->model_sha256 = source.model_sha256;
    }
    return model;
}

std::string JointGeometrySha256(const ModelObject & model)
{
    boost::hash2::sha2_256 hash;
    for (const auto & atom : model.GetAtomList())
    {
        HashSerial(hash, *atom);
        for (const auto x : atom->GetPositionRef())
        {
            // SQLite REAL storage does not preserve the sign of zero.
            const auto bits = boost::endian::native_to_little(std::bit_cast<std::uint64_t>(x == 0. ? 0. : x));
            hash.update(&bits, sizeof(bits));
        }
        const unsigned char hydrogen = atom->GetElement() == Element::HYDROGEN;
        hash.update(&hydrogen, sizeof(hydrogen));
    }
    return boost::hash2::to_string(hash.result());
}

std::string JointSelectionSha256(const ModelObject & model)
{
    boost::hash2::sha2_256 hash;
    for (const auto * atom : model.GetSelectedAtoms()) HashSerial(hash, *atom);
    return boost::hash2::to_string(hash.result());
}

std::unique_ptr<ModelObject> ReadJointAnnotations(const ModelObject & source, const fs::path & override_path)
{
    const auto & joint = source.GetAnalysisView().GetJointResult();
    if (!joint) throw std::invalid_argument("Missing Joint snapshot for annotations.");
    const auto & metadata = joint->metadata;
    const auto path = override_path.empty() ? fs::path(metadata.model_path) : override_path;
    if (!fs::is_regular_file(path))
        throw std::invalid_argument("Cannot locate the original annotated model. Supply -a <model>.");
    if (FileSha256(path) != metadata.model_sha256)
        throw std::invalid_argument("Original model SHA-256 mismatch. Verify --model.");
    auto annotated = ReadModel(path);
    if (FileSha256(path) != metadata.model_sha256 ||
        JointGeometrySha256(*annotated) != metadata.geometry_sha256 ||
        JointGeometrySha256(source) != metadata.geometry_sha256)
        throw std::invalid_argument("Annotated model geometry or provenance differs from the Joint snapshot.");
    std::unordered_set<int> selected;
    for (const auto * atom : source.GetSelectedAtoms()) selected.insert(atom->GetSerialID());
    annotated->SelectAtoms([&](const AtomObject & atom) {
        return atom.GetElement() != Element::HYDROGEN && selected.contains(atom.GetSerialID());
    });
    if (JointSelectionSha256(*annotated) != metadata.selection_sha256 ||
        JointSelectionSha256(source) != metadata.selection_sha256)
        throw std::invalid_argument("Annotated model selection differs from the Joint snapshot.");
    annotated->SetKeyTag(source.GetKeyTag());
    if (metadata.simulation) annotated->ApplySimulationMetadata(source.GetResolution());
    return annotated;
}

} // namespace rhbm_gem

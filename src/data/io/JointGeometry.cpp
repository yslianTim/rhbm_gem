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
#include <bit>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <unordered_set>

namespace rhbm_gem {
namespace {
namespace fs = std::filesystem;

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

void HashSerial(boost::hash2::sha2_256 & hash, const AtomObject & atom)
{
    const auto serial = boost::endian::native_to_little(static_cast<std::int32_t>(atom.GetSerialID()));
    hash.update(&serial, sizeof(serial));
}
} // namespace

std::unique_ptr<ModelObject> ReadJointGeometry(const fs::path & path, JointAnalysisMetadata * metadata)
{
    const auto extension = path_helper::GetExtension(path);
    if (extension != ".pdb" && extension != ".cif" && extension != ".mmcif" && extension != ".mcif")
        throw std::invalid_argument("Expected a PDB or mmCIF model: " + path.string());
    const auto digest = FileSha256(path);
    std::ifstream input(path, std::ios::binary);
    auto model = extension == ".pdb" ? PdbFormat::ReadGeometry(input)
                                     : CifFormat{}.ReadGeometry(input, path.string());
    ValidateGeometry(*model);
    if (digest != FileSha256(path)) throw std::runtime_error("Joint geometry input changed during import.");
    if (metadata)
    {
        metadata->model_path = fs::absolute(path).string();
        metadata->model_sha256 = digest;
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

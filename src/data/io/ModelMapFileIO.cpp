#include <rhbm_gem/data/io/ModelMapFileIO.hpp>

#include "JointGeometry.hpp"
#include "file/CCP4Format.hpp"
#include "file/CifFormat.hpp"
#include "file/MrcFormat.hpp"
#include "file/PdbFormat.hpp"
#include "utils/domain/FileFingerprint.hpp"
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/JointAnalysisResult.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/FilePathHelper.hpp>

#include <array>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace rhbm_gem {

namespace {

using MapReadFn = std::unique_ptr<MapObject> (*)(std::istream &, const std::string &);
using MapWriteFn = void (*)(std::ostream &, const MapObject &);

enum class ModelFormat { Pdb, MmCif, Unknown };

ModelFormat GetModelFormat(const std::filesystem::path & path)
{
    const auto extension = path_helper::GetExtension(path);
    if (extension == ".pdb") return ModelFormat::Pdb;
    if (extension == ".cif" || extension == ".mmcif" || extension == ".mcif") return ModelFormat::MmCif;
    return ModelFormat::Unknown;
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

struct MapCodec
{
    std::string_view extension;
    MapReadFn read;
    MapWriteFn write;
};

template <typename Format>
constexpr MapCodec MakeMapCodec(std::string_view extension)
{
    return {
        extension,
        [](std::istream & file, const std::string & filename)
        {
            Format codec;
            return codec.ReadMap(file, filename);
        },
        [](std::ostream & file, const MapObject & map)
        {
            Format codec;
            codec.WriteMap(map, file);
        }
    };
}

const auto & GetMapCodecs()
{
    static constexpr std::array<MapCodec, 3> codecs{
        MakeMapCodec<MrcFormat>(".mrc"),
        MakeMapCodec<CCP4Format>(".map"),
        MakeMapCodec<CCP4Format>(".ccp4") };
    return codecs;
}

template <typename CodecList>
const typename CodecList::value_type & ResolveCodec(
    const CodecList & codecs,
    const std::filesystem::path & filename)
{
    const auto extension{ path_helper::GetExtension(filename) };
    for (const auto & codec : codecs)
    {
        if (codec.extension == extension) return codec;
    }
    throw std::runtime_error("Unsupported file format: " + extension);
}

template <typename StreamType>
StreamType OpenBinaryFile(const std::filesystem::path & filename, std::ios::openmode mode)
{
    StreamType stream{ filename, mode };
    if (!stream)
    {
        throw std::runtime_error("Cannot open the file: " + filename.string());
    }
    return stream;
}

} // namespace

std::unique_ptr<ModelObject> ReadModel(const std::filesystem::path & filename)
{
    try
    {
        const auto format = GetModelFormat(filename);
        if (format == ModelFormat::Unknown)
            throw std::runtime_error("Unsupported file format: " + path_helper::GetExtension(filename));
        auto file{ OpenBinaryFile<std::ifstream>(filename, std::ios::binary) };
        return format == ModelFormat::Pdb ? PdbFormat{}.ReadModel(file, filename.string())
                                          : CifFormat{}.ReadModel(file, filename.string());
    }
    catch (const std::exception & ex)
    {
        throw std::runtime_error(
            "Failed to read model file '" + filename.string() + "': " + ex.what());
    }
}

std::unique_ptr<ModelObject> ReadJointGeometry(const std::filesystem::path & path, JointAnalysisMetadata * metadata)
{
    const auto format = GetModelFormat(path);
    if (format == ModelFormat::Unknown)
        throw std::invalid_argument("Expected a PDB or mmCIF model: " + path.string());
    const auto digest = FileSha256(path);
    auto input = OpenBinaryFile<std::ifstream>(path, std::ios::binary);
    auto model = format == ModelFormat::Pdb ? PdbFormat::ReadGeometry(input)
                                            : CifFormat{}.ReadGeometry(input, path.string());
    ValidateGeometry(*model);
    if (digest != FileSha256(path)) throw std::runtime_error("Joint geometry input changed during import.");
    if (metadata)
    {
        metadata->model_path = std::filesystem::absolute(path).string();
        metadata->model_sha256 = digest;
    }
    return model;
}

std::unique_ptr<MapObject> ReadMap(const std::filesystem::path & filename)
{
    try
    {
        const auto & codec{ ResolveCodec(GetMapCodecs(), filename) };
        auto file{ OpenBinaryFile<std::ifstream>(filename, std::ios::binary) };
        return codec.read(file, filename.string());
    }
    catch (const std::exception & ex)
    {
        throw std::runtime_error(
            "Failed to read map file '" + filename.string() + "': " + ex.what());
    }
}

void WriteMap(const std::filesystem::path & filename, const MapObject & map_object)
{
    try
    {
        const auto & codec{ ResolveCodec(GetMapCodecs(), filename) };
        auto outfile{ OpenBinaryFile<std::ofstream>(filename, std::ios::binary | std::ios::trunc) };
        codec.write(outfile, map_object);
        outfile.close();
        if (!outfile) throw std::runtime_error("Failed to flush map output.");
    }
    catch (const std::exception & ex)
    {
        throw std::runtime_error(
            "Failed to write map file '" + filename.string() + "': " + ex.what());
    }
}

} // namespace rhbm_gem

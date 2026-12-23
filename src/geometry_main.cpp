#include <rhbm_gem/data/io/ModelMapFileIO.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#include <exception>

int main(int argc, char * argv[])
{
    if (argc != 3)
    {
        Logger::Log(LogLevel::Error, "Usage: RHBM-GEM-geometry <model.cif> <manifest.json>");
        return 1;
    }
    try
    {
        rhbm_gem::WriteJointGeometryManifest(argv[1], argv[2]);
        return 0;
    }
    catch (const std::exception & error)
    {
        Logger::Log(LogLevel::Error, error.what());
        return 1;
    }
}

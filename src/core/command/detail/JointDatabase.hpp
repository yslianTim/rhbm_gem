#pragma once

#include "CommandRunner.hpp"

#include <filesystem>
#include <set>
#include <string>
#include <system_error>

namespace rhbm_gem::core::command_internal {

inline void ValidateJointDatabases(
    CommandRunner<PotentialDisplayRequest> & runner, const PotentialDisplayRequest & request)
{
    runner.RequireOptionalExistingPath(request, &PotentialDisplayRequest::joint_database);
    if (request.joint_databases.empty()) return;
    if (!request.joint_database.empty())
    {
        runner.AddFieldValidationError(&PotentialDisplayRequest::joint_databases,
            "Supply either --joint-database or --joint-database-for.");
        return;
    }

    std::set<std::string> keys(request.model_key_tag_list.begin(), request.model_key_tag_list.end());
    for (const auto & [group, members] : request.reference_model_groups)
        keys.insert(members.begin(), members.end());
    for (const auto & [key, path] : request.joint_databases)
    {
        std::error_code error;
        if (key.empty() || !keys.erase(key))
            runner.AddFieldValidationError(&PotentialDisplayRequest::joint_databases,
                "Unexpected model key '" + key + "'.");
        else if (!std::filesystem::is_regular_file(path, error))
            runner.AddFieldValidationError(&PotentialDisplayRequest::joint_databases,
                "Expected a Joint database file for key '" + key + "': " + path.string());
    }
    if (!keys.empty())
        runner.AddFieldValidationError(&PotentialDisplayRequest::joint_databases,
            "Missing Joint database for key '" + *keys.begin() + "'.");
}

inline const std::filesystem::path & JointDatabaseFor(
    const PotentialDisplayRequest & request, const std::string & key)
{
    return request.joint_databases.empty() ? request.joint_database : request.joint_databases.at(key);
}

} // namespace rhbm_gem::core::command_internal

#include <rhbm_gem/core/CommandSystem.hpp>

#include <rhbm_gem/utils/domain/Logger.hpp>
#include <rhbm_gem/utils/domain/ScopeTimer.hpp>
#include <rhbm_gem/utils/domain/StringHelper.hpp>

#include "detail/CommandCatalog.hpp"
#include "detail/CommandEnumCatalog.hpp"

#include <CLI/CLI.hpp>
#include <algorithm>
#include <cctype>
#include <charconv>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <type_traits>
#include <typeinfo>
#include <unordered_map>
#include <vector>

namespace rhbm_gem::core {

std::filesystem::path GetDefaultDataRootPath()
{
    if (const char * configured_root{ std::getenv("RHBM_GEM_DATA_DIR") };
        configured_root != nullptr && configured_root[0] != '\0')
    {
        return std::filesystem::path(configured_root);
    }

    if (const char * home{ std::getenv("HOME") };
        home != nullptr && home[0] != '\0')
    {
        return std::filesystem::path(home) / ".rhbmgem" / "data";
    }

    return std::filesystem::path(".rhbmgem") / "data";
}

std::filesystem::path GetDefaultDatabasePath()
{
    return GetDefaultDataRootPath() / "database.sqlite";
}

namespace {

template <typename FieldType>
struct VectorTraits
{
    static constexpr bool kIsVector{ false };
};

template <typename ElementType, typename Allocator>
struct VectorTraits<std::vector<ElementType, Allocator>>
{
    static constexpr bool kIsVector{ true };
    using Element = ElementType;
};

template <typename EnumType>
concept HasCommandEnumTraits = requires
{
    command_internal::CommandEnumTraits<EnumType>::kOptions;
};

template <typename Request>
void BindPathCliField(
    CLI::App & command,
    Request * request,
    const command_internal::RequestField<Request, std::filesystem::path> & field)
{
    auto & option{
        *command.add_option_function<std::string>(
            field.cli_flags,
            [request, field](const std::string & value)
            {
                if constexpr (std::is_same_v<Request, QScoreRequest> || std::is_same_v<Request, PotentialDisplayRequest>)
                    if (value.empty()) throw CLI::ValidationError(field.cli_flags, "Expected a nonempty file path.");
                if constexpr (std::is_same_v<Request, ElementPredictionRequest>)
                    if (value.empty() && (field.member == &ElementPredictionRequest::joint_database ||
                        field.member == &ElementPredictionRequest::element_model_file ||
                        field.member == &ElementPredictionRequest::model_file_path || field.member == &ElementPredictionRequest::map_file_path))
                        throw CLI::ValidationError(field.cli_flags, "Expected a nonempty file path.");
                request->*(field.member) = std::filesystem::path{ value };
            },
            field.help)
    };
    const auto & current_value{ request->*(field.member) };
    if (!current_value.empty())
    {
        option.default_val(current_value.string());
    }
}

template <typename Request, typename FieldType>
void BindReferenceGroupCliField(
    CLI::App & command,
    Request * request,
    const command_internal::RequestField<Request, FieldType> & field)
{
    static constexpr char kRefGroupAssignmentDelimiter{ '=' };
    static constexpr char kRefGroupItemDelimiter{ ',' };
    auto & option{
        *command.add_option_function<std::vector<std::string>>(
            field.cli_flags,
            [request,
             member = field.member,
             option_name = field.cli_flags](const std::vector<std::string> & values)
            {
                for (const auto & value : values)
                {
                    const auto delimiter_position{ value.find(kRefGroupAssignmentDelimiter) };
                    if (delimiter_position == std::string::npos)
                    {
                        throw CLI::ValidationError(
                            option_name,
                            "Expected value in the form <group>=key1,key2,...");
                    }

                    const std::string group_name{ value.substr(0, delimiter_position) };
                    const std::string member_text{ value.substr(delimiter_position + 1) };
                    if (group_name.empty())
                    {
                        throw CLI::ValidationError(
                            option_name,
                            "Reference group name cannot be empty.");
                    }

                    const auto members{
                        string_helper::ParseListOption<std::string>(
                            member_text,
                            kRefGroupItemDelimiter)
                    };
                    if (members.empty())
                    {
                        throw CLI::ValidationError(
                            option_name,
                            "Reference group members cannot be empty.");
                    }

                    auto & group_map{ request->*member };
                    auto & stored_members{ group_map[group_name] };
                    stored_members.insert(stored_members.end(), members.begin(), members.end());
                }
            },
            field.help)
    };
    // Reference groups accumulate repeated CLI occurrences into one logical map.
    option.multi_option_policy(CLI::MultiOptionPolicy::TakeAll);
}

template <typename Request, typename FieldType>
void BindVectorCliField(
    CLI::App & command,
    Request * request,
    const command_internal::RequestField<Request, FieldType> & field)
{
    using ElementType = typename VectorTraits<FieldType>::Element;
    static constexpr char kCsvListDelimiter{ ',' };
    if constexpr (std::is_same_v<Request, PotentialDisplayRequest> && std::is_same_v<ElementType, std::string>)
    {
        if (field.member == &PotentialDisplayRequest::model_key_tag_list)
        {
            command.add_option(field.cli_flags, request->*(field.member), field.help)->delimiter(kCsvListDelimiter);
            return;
        }
    }
    auto & option{
        *command.add_option_function<std::string>(
            field.cli_flags,
            [request, member = field.member](const std::string & value)
            {
                request->*member =
                    string_helper::ParseListOption<ElementType>(value, kCsvListDelimiter);
            },
            field.help)
    };
    const auto & current_value{ request->*(field.member) };
    if (!current_value.empty())
    {
        std::ostringstream default_value;
        for (std::size_t index = 0; index < current_value.size(); ++index)
        {
            if (index != 0)
            {
                default_value << kCsvListDelimiter;
            }
            default_value << current_value[index];
        }
        option.default_val(default_value.str());
    }
}

std::vector<std::string> ParseIdList(
    const std::string & value,
    const std::string & option_name,
    const std::string & label)
{
    std::vector<std::string> ids;
    std::size_t start{};
    while (start <= value.size())
    {
        const auto end{ value.find(',', start) };
        const auto token_end{ end == std::string::npos ? value.size() : end };
        const std::string token{ value.substr(start, token_end - start) };
        const auto first{ std::find_if_not(token.begin(), token.end(), [](unsigned char character)
        {
            return std::isspace(character) != 0;
        }) };
        if (first == token.end())
        {
            throw CLI::ValidationError(
                option_name, label + " IDs must be non-empty comma-separated values.");
        }
        const auto last{ std::find_if_not(token.rbegin(), token.rend(), [](unsigned char character)
        {
            return std::isspace(character) != 0;
        }).base() };
        ids.emplace_back(first, last);
        if (end == std::string::npos)
        {
            break;
        }
        start = end + 1;
    }
    return ids;
}

void BindSelectedChainCliField(
    CLI::App & command,
    PotentialJointRequest * request,
    const command_internal::RequestField<PotentialJointRequest, std::vector<std::string>> & field)
{
    command.add_option_function<std::string>(
        field.cli_flags,
        [request, member = field.member, option_name = std::string(field.cli_flags)](
            const std::string & value)
        {
            request->*member = ParseIdList(value, option_name, "Chain");
        },
        field.help);
}

void BindAtomIdsCliField(
    CLI::App & command,
    PotentialDisplayRequest * request,
    const command_internal::RequestField<PotentialDisplayRequest, std::vector<int>> & field)
{
    // Let CLI11 stop at the next flag instead of consuming it as a missing ID list.
    auto * option = command.add_option(field.cli_flags)->description(field.help)->type_name("TEXT")->expected(0, 1);
    command.parse_complete_callback([request, option, field]
    {
        if (option->count() == 0) return;
        const auto value = option->as<std::string>();
        if (value.empty()) throw CLI::ValidationError(field.cli_flags, "Expected an atom ID list.");
        if (request->painter_choice != PainterType::ATOM) return;
        for (const auto & token : ParseIdList(value, field.cli_flags, "Atom"))
        {
            int serial{};
            const auto [end, error] = std::from_chars(token.data(), token.data() + token.size(), serial);
            if (error != std::errc{} || end != token.data() + token.size() ||
                serial <= 0 || std::to_string(serial) != token)
                throw CLI::ValidationError(field.cli_flags, "Expected a positive atom serial, got '" + token + "'.");
            (request->*field.member).push_back(serial);
        }
    });
}

template <typename Request, typename FieldType>
void BindEnumCliField(
    CLI::App & command,
    Request * request,
    const command_internal::RequestField<Request, FieldType> & field)
{
    auto & option{
        *command.add_option(
            field.cli_flags,
            request->*(field.member),
            field.help)
    };
    option.default_val(request->*(field.member));

    std::map<std::string, FieldType> option_map;
    for (const auto & option_definition : command_internal::CommandEnumTraits<FieldType>::kOptions)
    {
        for (const auto alias : option_definition.cli_aliases)
        {
            option_map.emplace(std::string(alias), option_definition.value);
        }
    }
    option.transform(CLI::CheckedTransformer(option_map, CLI::ignore_case));
}

template <typename Request, typename FieldType>
void BindScalarCliField(
    CLI::App & command,
    Request * request,
    const command_internal::RequestField<Request, FieldType> & field)
{
    const auto & current_value{ request->*(field.member) };
    auto & option{
        *command.add_option(
            field.cli_flags,
            request->*(field.member),
            field.help)
    };
    if constexpr (std::is_same_v<FieldType, std::string>)
    {
        if (!current_value.empty())
        {
            option.default_val(current_value);
        }
    }
    else
    {
        option.default_val(current_value);
    }
}

template <typename Request, typename FieldType>
void BindCliField(
    CLI::App & command,
    Request * request,
    const command_internal::RequestField<Request, FieldType> & field)
{
    if constexpr (std::is_same_v<FieldType, std::filesystem::path>)
    {
        BindPathCliField(command, request, field);
    }
    else if constexpr (std::is_same_v<
        FieldType,
        std::unordered_map<std::string, std::vector<std::string>>>)
    {
        BindReferenceGroupCliField(command, request, field);
    }
    else if constexpr (std::is_same_v<FieldType, std::unordered_map<std::string, std::filesystem::path>>)
    {
        command.add_option_function<std::vector<std::string>>(
            field.cli_flags,
            [request, field](const std::vector<std::string> & values)
            {
                auto & paths{ request->*(field.member) };
                for (const auto & value : values)
                {
                    const auto split = value.find('=');
                    if (split == std::string::npos || split == 0 || split + 1 == value.size())
                        throw CLI::ValidationError(field.cli_flags, "Expected KEY=PATH.");
                    const auto key = value.substr(0, split);
                    if (!paths.emplace(key, value.substr(split + 1)).second)
                        throw CLI::ValidationError(field.cli_flags, "Duplicate Joint database for key '" + key + "'.");
                }
            },
            field.help)->multi_option_policy(CLI::MultiOptionPolicy::TakeAll);
    }
    else if constexpr (std::is_same_v<Request, PotentialDisplayRequest> && std::is_same_v<FieldType, std::vector<int>>)
    {
        BindAtomIdsCliField(command, request, field);
    }
    else if constexpr (VectorTraits<FieldType>::kIsVector)
    {
        if constexpr (std::is_same_v<Request, PotentialJointRequest>
            && std::is_same_v<FieldType, std::vector<std::string>>)
        {
            if (std::string(field.field_name) == "selected_chain_ids")
            {
                BindSelectedChainCliField(command, request, field);
            }
            else
            {
                BindVectorCliField(command, request, field);
            }
        }
        else
        {
            BindVectorCliField(command, request, field);
        }
    }
    else if constexpr (HasCommandEnumTraits<FieldType>)
    {
        BindEnumCliField(command, request, field);
    }
    else if constexpr (std::is_same_v<Request, ElementPredictionRequest> && std::is_same_v<FieldType, bool>)
    {
        command.add_flag(field.cli_flags, request->*(field.member), field.help);
    }
    else
    {
        BindScalarCliField(command, request, field);
    }
}

} // namespace

namespace command_internal {

CommandResult RunCommandByRequestType(
    const std::type_info & request_type,
    const CommandRequestBase & request)
{
    CommandResult result;
    result.succeeded = false;
    result.issues.push_back(CommandDiagnostic{ "request_type", "Unsupported command request type." });
    bool matched{ false };
    VisitCommandCatalog([&](const auto & entry)
    {
        if (matched) return;
        using RequestType = typename std::decay_t<decltype(entry)>::Request;
        if (request_type != typeid(RequestType)) return;

        result = entry.execute(static_cast<const RequestType &>(request));
        matched = true;
    });
    return result;
}

} // namespace command_internal

int RunCommandCLI(int argc, char * argv[])
{
    if (argc > 1 && std::string_view(argv[1]) == "potential_analysis")
    {
        Logger::Log(LogLevel::Error, "potential_analysis was removed. Run potential_joint, then potential_rhbm "
            "with -d <joint.sqlite> -k <key> --output-database <rhbm.sqlite>. "
            "Run qscore separately for Standard and Joint-peeled scores.");
        return 1;
    }
    CLI::App app{"RHBM-GEM"};
    app.require_subcommand(1);

    command_internal::VisitCommandCatalog([&](const auto & entry)
    {
        using RequestType = typename std::decay_t<decltype(entry)>::Request;
        CLI::App & command{
            *app.add_subcommand(std::string(entry.cli_name), std::string(entry.description))
        };
        auto request{ std::make_shared<RequestType>() };
        auto & base_request{ static_cast<CommandRequestBase &>(*request) };
        command_internal::RequestFieldCatalog<CommandRequestBase>::Visit([&](const auto & field)
        {
            BindCliField(command, &base_request, field);
        });
        command_internal::RequestFieldCatalog<RequestType>::Visit([&](const auto & field)
        {
            BindCliField(command, request.get(), field);
        });

        command.callback([request, execute = entry.execute]()
        {
            ScopeTimer timer("Command CLI callback");
            const auto result{ execute(*request) };
            if (!result.succeeded) throw CLI::RuntimeError(1);
            if (result.outcome == CommandOutcome::JointInitializationFailed)
                throw CLI::RuntimeError(2);
            if (result.outcome == CommandOutcome::JointNotConverged)
                throw CLI::RuntimeError(3);
            if (result.outcome == CommandOutcome::RhbmReconstructionUnavailable)
                throw CLI::RuntimeError(4);
        });
    });

    try
    {
        app.parse(argc, argv);
    }
    catch (const CLI::RuntimeError & error)
    {
        return app.exit(error);
    }
    catch (const CLI::ParseError & error)
    {
        const int code = app.exit(error);
        if (code != 0 && app.got_subcommand("potential_rhbm"))
        {
            for (const auto & argument : app.get_subcommand("potential_rhbm")->remaining())
                if (argument.starts_with("-m") || argument == "--map" || argument.starts_with("--map="))
                {
                    Logger::Log(LogLevel::Error, "potential_rhbm no longer accepts -m/--map. Use qscore for map sampling.");
                    break;
                }
            return 1;
        }
        if (code != 0 && (app.got_subcommand("potential_joint") || app.got_subcommand("qscore")))
            return 1;
        return code;
    }
    return 0;
}

} // namespace rhbm_gem::core

#include "detail/CommandRunner.hpp"
#include "core/embedding/UmapEmbeddingAlgorithm.hpp"
#include "core/embedding/AtomEmbeddingFeatures.hpp"
#include "core/embedding/AtomEmbeddingOutput.hpp"
#include "core/embedding/AtomEmbeddingPlot.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <cmath>
#include <exception>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace rhbm_gem::core {

namespace {

using embedding::PreparedAtomEmbeddingInput;
using embedding::AtomEmbeddingResult;

std::string JoinFeatureNames(const std::vector<std::string_view> & names)
{
    std::string result;
    for (std::size_t index = 0; index < names.size(); ++index)
    {
        if (index != 0) result += ", ";
        result += names[index];
    }
    return result;
}

void NormalizeAndValidateRequest(
    CommandRunner<AtomFeatureEmbeddingRequest> & runner,
    AtomFeatureEmbeddingRequest & request)
{
    runner.RequireExistingPath(request, &AtomFeatureEmbeddingRequest::database_path);
    runner.RequireNonEmptyList(request, &AtomFeatureEmbeddingRequest::model_key_tag);

    std::error_code file_error;
    if (!request.database_path.empty()
        && std::filesystem::exists(request.database_path, file_error)
        && !std::filesystem::is_regular_file(request.database_path, file_error))
    {
        runner.AddFieldValidationError(
            &AtomFeatureEmbeddingRequest::database_path,
            "database_path must name a regular file: " + request.database_path.string());
    }
    if (request.num_neighbors < 2)
    {
        runner.AddFieldValidationError(
            &AtomFeatureEmbeddingRequest::num_neighbors,
            "num_neighbors must be at least 2.");
    }
    if (!std::isfinite(request.min_dist)
        || request.min_dist < 0
        || request.min_dist > 1)
    {
        runner.AddFieldValidationError(
            &AtomFeatureEmbeddingRequest::min_dist,
            "min_dist must be a finite value within [0, 1].");
    }
    if (request.num_epochs < 0)
    {
        runner.AddFieldValidationError(
            &AtomFeatureEmbeddingRequest::num_epochs,
            "num_epochs must be non-negative.");
    }
}

void ValidatePreparedRequest(
    CommandRunner<AtomFeatureEmbeddingRequest> & runner,
    const AtomFeatureEmbeddingRequest & request,
    std::optional<PreparedAtomEmbeddingInput> & prepared_input,
    std::filesystem::path & output_path)
{
    std::unique_ptr<ModelObject> model_object;
    try
    {
        DataRepository repository{ request.database_path };
        try
        {
            model_object = repository.LoadModel(request.model_key_tag);
        }
        catch (const std::exception & error)
        {
            runner.AddFieldValidationError(
                &AtomFeatureEmbeddingRequest::model_key_tag,
                "Failed to load model key '" + request.model_key_tag
                    + "': " + error.what());
            return;
        }
    }
    catch (const std::exception & error)
    {
        runner.AddFieldValidationError(
            &AtomFeatureEmbeddingRequest::database_path,
            "Failed to open or validate database '"
                + request.database_path.string() + "': " + error.what());
        return;
    }

    std::string preparation_error;
    try
    {
        prepared_input = embedding::BuildAtomEmbeddingInput(
            *model_object, request.model_key_tag, request.num_neighbors, preparation_error);
    }
    catch (const std::exception & error)
    {
        runner.AddFieldValidationError(
            &AtomFeatureEmbeddingRequest::model_key_tag,
            "Failed to build UMAP features for model key '"
                + request.model_key_tag + "': " + error.what());
        return;
    }
    if (!prepared_input)
    {
        runner.AddFieldValidationError(
            &AtomFeatureEmbeddingRequest::model_key_tag,
            preparation_error);
        return;
    }

    output_path = embedding::GetEmbeddingOutputPath(request.output_dir, request.model_key_tag);

    if (!prepared_input->constant_features.empty())
    {
        runner.AddFieldNormalizationWarning(
            &AtomFeatureEmbeddingRequest::model_key_tag,
            "Constant feature columns were standardized to zero: "
                + JoinFeatureNames(prepared_input->constant_features) + ".");
    }
    if (prepared_input->effective_neighbors != request.num_neighbors)
    {
        runner.AddFieldNormalizationWarning(
            &AtomFeatureEmbeddingRequest::num_neighbors,
            "num_neighbors was limited to "
                + std::to_string(prepared_input->effective_neighbors)
                + " for " + std::to_string(prepared_input->feature_rows.size())
                + " data rows.");
    }
}

bool ExecutePreparedRequest(
    CommandRunner<AtomFeatureEmbeddingRequest> & runner,
    const AtomFeatureEmbeddingRequest & request,
    const PreparedAtomEmbeddingInput & prepared,
    const std::filesystem::path & output_path)
{
    AtomEmbeddingResult result;
    try
    {
        result.coordinates = embedding::RunUmap(prepared.features, prepared.effective_neighbors,
            request.min_dist, request.num_epochs, request.random_seed, request.job_count);
    }
    catch (const std::exception & error)
    {
        runner.RequirePrepareCondition(false,
            "UMAP embedding failed for model key '" + request.model_key_tag
                + "' in database '" + request.database_path.string()
                + "': " + error.what());
        return false;
    }

    if (!embedding::HasFiniteCoordinates(result.coordinates))
    {
        runner.RequirePrepareCondition(false,
            "UMAP produced a non-finite embedding coordinate for model key '"
                + request.model_key_tag + "' in database '"
                + request.database_path.string() + "'.");
        return false;
    }

    embedding::UmapSpatialScale scale;
    try
    {
        auto shifted{ embedding::RunUmapMeanShift(result.coordinates, prepared.feature_rows, request.job_count) };
        result.mean_shift_coordinates = std::move(shifted.coordinates);
        scale = shifted.scale;
    }
    catch (const std::exception & error)
    {
        runner.RequirePrepareCondition(false,
            "UMAP mean shift failed for model key '" + request.model_key_tag
                + "' in database '" + request.database_path.string()
                + "': " + error.what());
        return false;
    }
    if (!embedding::HasFiniteCoordinates(result.mean_shift_coordinates))
    {
        runner.RequirePrepareCondition(false,
            "UMAP mean shift produced a non-finite coordinate for model key '"
                + request.model_key_tag + "' in database '"
                + request.database_path.string() + "'.");
        return false;
    }

    try
    {
        result.binning = embedding::BinMeanShiftEmbedding(
            prepared.feature_rows, result.mean_shift_coordinates, scale);
        embedding::PopulateBinFeatureMedians(prepared.feature_rows, result.binning);
    }
    catch (const std::exception & error)
    {
        runner.RequirePrepareCondition(false,
            "UMAP binning failed for model key '" + request.model_key_tag
                + "' in database '" + request.database_path.string() + "': " + error.what());
        return false;
    }

    std::string write_error;
    if (!embedding::WriteEmbeddingOutputs(output_path, prepared, result, request, write_error)
        || !embedding::WriteEmbeddingPlots(output_path, prepared, result, write_error))
    {
        runner.AddFieldValidationError(&CommandRequestBase::output_dir, write_error);
        return false;
    }
    return true;
}

} // namespace

namespace command_internal {

CommandResult ExecuteAtomFeatureEmbeddingCommand(const AtomFeatureEmbeddingRequest & request)
{
    CommandRunner<AtomFeatureEmbeddingRequest> runner;
    std::optional<PreparedAtomEmbeddingInput> prepared_input;
    std::filesystem::path output_path;
    return runner.Run(
        request,
        NormalizeAndValidateRequest,
        [&prepared_input, &output_path](
            auto & validation_runner, const auto & prepared_request)
        {
            ValidatePreparedRequest(validation_runner, prepared_request, prepared_input, output_path);
        },
        [&runner, &prepared_input, &output_path](const auto & prepared_request)
        {
            return ExecutePreparedRequest(runner, prepared_request, *prepared_input, output_path);
        });
}

} // namespace command_internal

} // namespace rhbm_gem::core

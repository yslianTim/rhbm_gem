#pragma once

#include "core/classifier/ElementClassifier.hpp"
#include <rhbm_gem/core/CommandTypes.hpp>
#include <boost/json/array.hpp>
#include <chrono>

namespace rhbm_gem::core::command_internal {

enum class PredictionFile { Csv, Runs, Summary, Plot, SensitivityMetadata, Metadata };

class ClassificationPublication
{
public:
    ClassificationPublication(const ElementPredictionRequest & request, std::vector<std::filesystem::path> inputs);
    ~ClassificationPublication();
    ClassificationPublication(const ClassificationPublication &) = delete;
    ClassificationPublication & operator=(const ClassificationPublication &) = delete;

    const std::filesystem::path & Folder() const { return m_folder; }
    std::filesystem::path Staged(PredictionFile file) const;
    void Publish();

private:
    void Validate() const;
    std::filesystem::path m_folder;
    std::string m_stem;
    std::vector<std::filesystem::path> m_inputs, m_destinations;
    bool m_preserve{};
};

void CsvString(std::ostream & out, std::string_view value);
void WritePredictionCsv(std::ostream & out, const ModelObject & model,
    const classifier::PreparedClassificationFeatures & features, std::span<const classifier::ElementPrediction> predictions,
    bool annotations_available = true);
boost::json::object WriteClassificationOutput(const ClassificationPublication & publication,
    const ElementPredictionRequest & request, const ModelObject & model,
    const classifier::FittedClassificationModel & fitted,
    const classifier::PreparedClassificationFeatures & features, std::span<const classifier::ElementPrediction> predictions,
    const classifier::ClassificationPredictionTimings & timing, std::chrono::steady_clock::time_point start,
    double snapshot_seconds, double artifact_seconds, double index_seconds, double inference_seconds,
    const boost::json::array & warnings, bool annotations_available);

} // namespace rhbm_gem::core::command_internal

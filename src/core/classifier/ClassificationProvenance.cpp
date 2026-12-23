#include "core/classifier/ClassificationProvenance.hpp"

#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <boost/json.hpp>

#include <algorithm>
#include <set>

namespace rhbm_gem::core::classifier {
namespace {

std::string ReadText(const boost::json::object & object, std::string_view key)
{
    const auto * value = object.if_contains(key);
    return value && value->is_string() ? std::string(value->as_string()) : std::string{};
}

std::string CanonicalPdbId(std::string id)
{
    for (auto & c : id)
        if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
    return id;
}

bool Matches(const std::string & left, const std::string & right)
{
    return !left.empty() && left == right;
}

bool Conflicts(const std::string & left, const std::string & right)
{
    return !left.empty() && !right.empty() && left != right;
}

} // namespace

ClassificationSourceIdentity ReadClassificationSource(const ModelObject & model, std::string_view joint_run_id)
{
    ClassificationSourceIdentity source;
    source.joint_run_id = joint_run_id;
    source.pdb_id = CanonicalPdbId(model.GetPdbID());
    if (const auto & joint = model.GetAnalysisView().GetJointResult())
    {
        source.model_sha256 = joint->metadata.model_sha256.value_or("");
        source.map_sha256 = joint->metadata.map_sha256.value_or("");
    }
    return source;
}

ClassificationSourceIdentity ReadClassificationSource(const boost::json::object & source)
{
    return {ReadText(source, "joint_run_id"), ReadText(source, "model_sha256"), ReadText(source, "map_sha256"),
        CanonicalPdbId(ReadText(source, "pdb_id"))};
}

bool DuplicateTrainingReconstruction(const ClassificationSourceIdentity & left, const ClassificationSourceIdentity & right)
{
    return Matches(left.joint_run_id, right.joint_run_id) || Matches(left.map_sha256, right.map_sha256);
}

std::vector<std::string> ClassificationIndependenceWarnings(const FittedClassificationModel & model,
    const ClassificationSourceIdentity & query, std::span<const int> query_serials)
{
    const std::set<int> targets(query_serials.begin(), query_serials.end());
    std::vector<std::string> warnings;
    bool uncertain{};
    for (const auto & entry : model.Provenance().at("training_sources").as_array())
    {
        const auto & record = entry.as_object();
        const auto id = ReadText(record, "source_id");
        const auto source = ReadClassificationSource(record);
        const bool run = Matches(source.joint_run_id, query.joint_run_id);
        const bool map = Matches(source.map_sha256, query.map_sha256);
        const bool structure = Matches(source.model_sha256, query.model_sha256);
        const bool conflict = (run && (Conflicts(source.map_sha256, query.map_sha256) ||
            Conflicts(source.model_sha256, query.model_sha256))) ||
            ((run || structure) && Conflicts(source.pdb_id, query.pdb_id));

        // A shared observation alone does not establish a correspondence between serials.
        if (!conflict && (run || (structure && map)))
        {
            const auto references = std::ranges::equal_range(model.Identities(), id, {},
                &ClassificationReferenceIdentity::accession);
            const auto overlap = std::ranges::count_if(references, [&](const auto & reference) {
                return targets.contains(reference.serial);
            });
            if (overlap)
                warnings.push_back("Training-set evaluation includes " + std::to_string(overlap) +
                    (overlap == 1 ? " requested atom" : " requested atoms") + " from training source " + id + ".");
            else
                warnings.push_back("Evaluation uses disjoint targets from training reconstruction " + id + ".");
            continue;
        }
        if (map)
            warnings.push_back("Evaluation shares a density map with training source " + id +
                ". Shared observations may affect scores.");
        if (structure || Matches(source.pdb_id, query.pdb_id))
            warnings.push_back("Evaluation shares a structure with training source " + id +
                ". Scores may reflect that relationship.");
        uncertain |= conflict || source.model_sha256.empty() || query.model_sha256.empty() ||
            source.map_sha256.empty() || query.map_sha256.empty();
    }
    if (uncertain)
        warnings.emplace_back("Training and evaluation independence could not be confirmed from the available provenance.");
    return warnings;
}

} // namespace rhbm_gem::core::classifier

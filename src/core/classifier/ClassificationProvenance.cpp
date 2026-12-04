#include "core/classifier/ClassificationProvenance.hpp"

#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <boost/json.hpp>

#include <algorithm>
#include <map>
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
    auto run = ReadText(source, "joint_run_id");
    auto pdb = ReadText(source, "pdb_id");
    if (source.contains("joint_run"))
    {
        // The official v1 provenance used the accession as the source ID.
        if (run.empty()) run = ReadText(source, "joint_run");
        if (pdb.empty()) pdb = ReadText(source, "source_id");
    }
    return {std::move(run), ReadText(source, "model_sha256"), ReadText(source, "map_sha256"), CanonicalPdbId(std::move(pdb))};
}

bool SameClassificationReconstruction(const ClassificationSourceIdentity & left, const ClassificationSourceIdentity & right)
{
    return Matches(left.joint_run_id, right.joint_run_id) ||
        (Matches(left.model_sha256, right.model_sha256) && Matches(left.map_sha256, right.map_sha256));
}

std::vector<std::string> ClassificationIndependenceWarnings(const FittedClassificationModel & model,
    const ClassificationSourceIdentity & query, std::span<const int> query_serials)
{
    std::map<std::string, ClassificationSourceIdentity> sources;
    const auto * provenance = model.Provenance().if_contains("training_sources");
    if (provenance && provenance->is_array())
        for (const auto & entry : provenance->as_array())
            if (const auto * source = entry.if_object())
                sources.try_emplace(ReadText(*source, "source_id"), ReadClassificationSource(*source));

    const std::set<int> targets(query_serials.begin(), query_serials.end());
    std::set<std::string_view> reference_sources;
    for (const auto & identity : model.Identities()) reference_sources.insert(identity.accession);
    std::vector<std::string> warnings;
    bool missing_provenance{};
    for (const auto id : reference_sources)
    {
        const auto it = sources.find(std::string(id));
        if (it == sources.end())
        {
            missing_provenance = true;
            continue;
        }
        const auto & source = it->second;
        if (SameClassificationReconstruction(source, query))
        {
            const auto overlap = std::ranges::count_if(model.Identities(), [&](const auto & reference) {
                return reference.accession == id && targets.contains(reference.serial);
            });
            if (overlap)
                warnings.push_back("Training-set evaluation includes " + std::to_string(overlap) +
                    " requested atoms from training source " + it->first + ".");
            else
                warnings.push_back("Evaluation uses disjoint targets from training reconstruction " + it->first + ".");
        }
        else if (Matches(source.pdb_id, query.pdb_id) || Matches(source.model_sha256, query.model_sha256))
            warnings.push_back("Evaluation shares a structure with training source " + it->first +
                ". Scores may reflect that relationship.");
        else
        {
            const bool comparable_structure = (!source.pdb_id.empty() && !query.pdb_id.empty()) ||
                (!source.model_sha256.empty() && !query.model_sha256.empty());
            const bool comparable_reconstruction = (!source.joint_run_id.empty() && !query.joint_run_id.empty()) ||
                (!source.model_sha256.empty() && !query.model_sha256.empty() &&
                    !source.map_sha256.empty() && !query.map_sha256.empty());
            missing_provenance |= !comparable_structure || !comparable_reconstruction;
        }
    }
    if (missing_provenance)
        warnings.emplace_back("Training and evaluation independence could not be confirmed from the available provenance.");
    return warnings;
}

} // namespace rhbm_gem::core::classifier

auto ReadFixedJson(const fs::path & path)
{
    std::ifstream input(path);
    return json::parse(input).as_object();
}

void VerifyFixedFreeze(const fs::path & path, const json::object & expected)
{
    std::ifstream input(path, std::ios::binary);
    const std::string frozen{std::istreambuf_iterator<char>(input),{}};
    if (frozen != json::serialize(expected) + '\n')
        throw std::invalid_argument("Fixed baseline freeze does not match actual training state");
}

Ratio FixedCachedRatio(const json::value & value)
{
    if (value.is_null()) return {};
    const auto number = value.to_number<double>();
    if (!std::isfinite(number)) throw std::invalid_argument("Nonfinite fixed signal feature");
    return {number, RatioStatus::Available};
}

TransferCohort LoadFixedFeatures(const json::object & catalog, const json::object & ledger,
    const fs::path & evidence, std::string_view role)
{
    TransferCohort cohort;
    cohort.data.manifest_sha256 = json::value_to<std::string>(ledger.at("dataset_manifest_sha256"));
    cohort.geometry.names = {kLocalFittingFeatureNames[0],kLocalFittingFeatureNames[1]};
    std::map<std::string, json::object> sources, records;
    for (const auto & item : catalog.at("sources").as_array())
    {
        const auto & row = item.as_object();
        if (row.at("source_role").as_string() == role &&
            !sources.emplace(json::value_to<std::string>(row.at("source_id")), row).second)
            throw std::invalid_argument("Duplicate fixed classification source");
    }
    for (const auto & item : ledger.at("sources").as_array())
    {
        const auto & row = item.as_object();
        if (!records.emplace(json::value_to<std::string>(row.at("source")), row).second)
            throw std::invalid_argument("Duplicate fixed evidence source");
    }
    if (sources.size() != (role == "training" ? 8u : 3u))
        throw std::invalid_argument("Wrong fixed fitting or evaluation source count");
    for (const auto & [id, row] : sources)
    {
        const auto & record = records.at(id);
        const auto path = evidence / (id + ".jsonl");
        if (row.at("admission_status").as_string() != "in-scope" ||
            FileSha256(path) != record.at("features_sha256").as_string() ||
            record.at("role") != row.at("source_role") || record.at("selected_chains") != row.at("selected_chains"))
            throw std::invalid_argument("Changed fixed feature cache for " + id);
        ClassificationSource source;
        source.database = json::value_to<std::string>(row.at("model_path"));
        source.model_key = id;
        source.validation_group = json::value_to<std::string>(row.at("reconstruction_group_id"));
        source.map_family = json::value_to<std::string>(row.at("emdb_accession"));
        source.metadata.emplace();
        source.metadata->model_sha256 = json::value_to<std::string>(row.at("model_sha256"));
        source.metadata->map_sha256 = json::value_to<std::string>(row.at("map_sha256"));
        const auto source_index = cohort.data.sources.size();
        cohort.data.sources.push_back(std::move(source));
        const auto run = json::value_to<std::string>(record.at("joint_run"));
        const bool passed = record.at("qualification").as_string() == "Passed" && !run.empty();
        std::ifstream features(path);
        std::string line;
        std::array<std::size_t,4> counts{};
        int previous{};
        while (std::getline(features, line))
        {
            const auto entry = json::parse(line).as_array();
            const auto serial = entry.at(0).to_number<int>();
            const auto element = static_cast<Element>(entry.at(1).to_number<int>());
            const auto label = ClassIndex(kStudyElements, element);
            if (serial <= previous || !label || entry.size() != 8)
                throw std::invalid_argument("Invalid fixed feature identity for " + id);
            previous = serial;
            ++counts[*label];
            auto & sample = cohort.data.samples.emplace_back();
            sample.source_index = source_index;
            sample.local_features.serial_id = serial;
            sample.element = element;
            sample.missing.set();
            sample.joint_run_id = run;
            if (passed)
            {
                sample.quality.role = FittingRole::OutputTarget;
                sample.quality.joint_qualification = sample.quality.local_convergence =
                    sample.quality.parameter_validity = sample.quality.reconstruction = JointCheckStatus::Passed;
            }
            auto & geometry = cohort.geometry.rows.emplace_back();
            if (!entry[2].is_null())
            {
                const auto & coords = entry[2].as_array();
                geometry = FeatureVector{coords.at(0).to_number<double>(),coords.at(1).to_number<double>()};
            }
            cohort.records.emplace_back();
            cohort.parameters.push_back({FixedCachedRatio(entry[3]),FixedCachedRatio(entry[4]),FixedCachedRatio(entry[5])});
            cohort.responses.push_back({Ratio{},FixedCachedRatio(entry[6]),FixedCachedRatio(entry[7])});
            if (!passed && std::ranges::any_of(std::span(entry.begin() + 3, entry.end()),
                [](const auto & field) { return !field.is_null(); }))
                throw std::invalid_argument("Unqualified fixed signal must remain unavailable");
        }
        const auto & support = row.at("target_inventory").as_object().at("elements").as_object();
        for (std::size_t i = 0; i < counts.size(); ++i)
        {
            const auto * value = support.if_contains(Label(kStudyElements[i]));
            if (counts[i] != (value ? value->to_number<std::size_t>() : 0))
                throw std::invalid_argument("Changed fixed feature class support for " + id);
        }
    }
    return cohort;
}

struct FixedLayouts
{
    ClassificationDataset geometry;
    std::array<ClassificationDataset, 2> standalone;
    std::array<GeometrySignalCohort, 2> integrated;
};

struct FixedStandalonePolicy { std::size_t k; bool robust; double alpha; };

auto FixedStandalonePolicies(const json::object & previous, std::size_t count)
{
    std::array<FixedStandalonePolicy,2> result{};
    for (const auto & item : previous.at("policies").as_array())
    {
        const auto & row = item.as_object();
        if (row.at("task").as_string() != (count == 3 ? "CNO" : "CNOS")) continue;
        const auto name = row.at("name").as_string();
        if (name != "V-Y2" && name != "V-Y5") continue;
        if (row.at("classifier").as_string() != "exact-knn" || row.at("scaler").as_string() != "S0" ||
            row.contains("group_weighted"))
            throw std::invalid_argument("Historical standalone policy contract changed");
        result[name == "V-Y2" ? 0 : 1] = {row.at("k").to_number<std::size_t>(),
            row.at("robust").as_bool(),row.contains("alpha") ? row.at("alpha").to_number<double>() : 0.};
    }
    if (!result[0].k || !result[1].k) throw std::invalid_argument("Historical standalone policies are absent");
    return result;
}

FixedLayouts PrepareFixedLayouts(const TransferCohort & cohort, std::span<const FixedStandalonePolicy,2> policy)
{
    return {TransferLayout(cohort,"F1",false),
        {TransferLayout(cohort,"Y2",policy[0].robust),TransferLayout(cohort,"Y5",policy[1].robust)},
        {TransferBlocks(cohort,"Y2"),TransferBlocks(cohort,"Y5")}};
}

struct FixedPolicyFit
{
    FoldTraining full;
    std::array<FoldTraining, 2> standalone, qualified, integrated;
};

struct FixedTimings
{
    double geometry_fit{}, signal_fit{}, neighbor_search{}, reranking{}, voting{};
};

template<typename Operation>
auto TimedFixed(double & seconds, Operation operation)
{
    const auto start = Clock::now();
    auto result = operation();
    seconds += std::chrono::duration<double>(Clock::now() - start).count();
    return result;
}

auto FitFixedPolicies(const FixedLayouts & layouts, std::span<const std::size_t> training,
    std::span<const Element> classes, FixedTimings & timing)
{
    FixedPolicyFit fit;
    fit.full = TimedFixed(timing.geometry_fit,[&] {
        return PrepareFoldTraining(layouts.geometry, training, classes, FeatureRepresentation::F1);
    });
    for (std::size_t j = 0; j < fit.standalone.size(); ++j)
    {
        fit.standalone[j] = TimedFixed(timing.signal_fit,[&] {
            return PrepareFoldTraining(layouts.standalone[j], training, classes);
        });
        fit.integrated[j] = TimedFixed(timing.signal_fit,[&] {
            return FitGeometrySignalBlock(layouts.integrated[j], training, classes, 2);
        });
        const auto & qualified = fit.integrated[j].sample_indices;
        fit.qualified[j] = qualified == fit.full.sample_indices ? fit.full : TimedFixed(timing.geometry_fit,[&] {
            return PrepareFoldTraining(layouts.geometry, qualified, classes, FeatureRepresentation::F1);
        });
    }
    return fit;
}

auto FixedTrainingState(const ClassificationDataset & data, const FoldTraining & fit, BlockWeights weights)
{
    std::map<std::string,json::array> ranges;
    for (const auto index : fit.sample_indices)
    {
        const auto & sample = data.samples[index];
        const auto serial = sample.local_features.serial_id;
        auto & ids = ranges[data.sources[sample.source_index].model_key];
        if (!ids.empty() && ids.back().as_array()[1].to_number<int>() + 1 == serial)
            ids.back().as_array()[1] = serial;
        else
            ids.push_back(json::array{serial,serial});
    }
    json::object identities;
    for (auto & [source, serials] : ranges) identities[source] = std::move(serials);
    return json::object{{"scaler",FrozenBlockFit(fit,weights)},{"identities",std::move(identities)},
        {"pooled_class_priors",json::value_from(FitVoteMeasure(data,fit,false).class_prior)}};
}

auto FreezeFixedBaseline(const json::object & catalog, const json::object & ledger, const fs::path & evidence,
    const TransferCohort & training, const json::object & previous, std::string_view prior_sha, std::string_view revision)
{
    std::vector<std::size_t> all(training.data.samples.size());
    std::iota(all.begin(), all.end(), std::size_t{});
    json::array states;
    for (const auto count : {3u,4u})
    {
        const auto policy = FixedStandalonePolicies(previous,count);
        const auto layouts = PrepareFixedLayouts(training,policy);
        FixedTimings timing;
        const auto fit = FitFixedPolicies(layouts, all, std::span(kStudyElements).first(count),timing);
        json::array standalone, integrated;
        for (std::size_t j = 0; j < 2; ++j)
        {
            standalone.push_back(json::object{{"name",j == 0 ? "B2" : "B3"},{"representation",j == 0 ? "Y2" : "Y5"},
                {"k",policy[j].k},{"alpha",policy[j].alpha},{"robust",policy[j].robust},
                {"state",FixedTrainingState(training.data,fit.standalone[j],{1.,1.})}});
            integrated.push_back(json::object{{"name",j == 0 ? "B4" : "B5"},
                {"representation",j == 0 ? "Y2" : "Y5"},{"k",15},{"kg",51},{"alpha",.5},
                {"signal_weight",.1},{"peeling_weight",0.},{"candidate_policy","MT-M1"},
                {"state",FixedTrainingState(training.data,fit.integrated[j],{0.,.1})},
                {"matched_geometry",FixedTrainingState(training.data,fit.qualified[j],{})}});
        }
        states.push_back(json::object{{"task",count == 3 ? "CNO" : "CNOS"},{"standalone",std::move(standalone)},
            {"integrated",std::move(integrated)},{"full_geometry",FixedTrainingState(training.data,fit.full,{})}});
    }
    return json::object{{"contract","TD-U8-to-VD-U3-fixed-baseline-v1"},{"revision",revision},
        {"dataset_manifest_sha256",ledger.at("dataset_manifest_sha256")},
        {"joint_inventory_sha256",FileSha256(evidence / "fixed_unsharpened_joint_inventory.json")},
        {"prior_standalone_policy_sha256",prior_sha},{"sources",catalog.at("sources")},
        {"primary","B4"},{"secondary",json::array{"B0","B1","B2","B3","B5"}},
        {"B0",json::object{{"k",3},{"alpha",0.}}},{"B1",json::object{{"k",15},{"alpha",.5}}},
        {"scaler_contract","S0 MAD; fit on the applicable training rows"},
        {"ordering","exact squared distance, then PDB accession and deposited serial; canonical C,N,O,S class ties"},
        {"fallback","Full same-k same-alpha geometry for natural eligibility failures only"},
        {"acceptance",json::object{{"metric","Per-source CNOS full-target end-to-end BA and Accuracy"},
            {"threshold",.85},{"required_sources",json::array{"8DQV","9EVX","6CVM"}}}},
        {"benchmark_exposure","Previously used fixed target-domain benchmark"},
        {"nested_registration",json::object{{"activate","Only if no eligible fixed baseline passes all three joint gates"},
            {"k",json::array{3,9,15,25}},{"kg",json::array{25,51}},{"alpha",json::array{0.,.5}},
            {"signal_weight",json::array{.01,.05,.1}},{"representations",json::array{"Y2","Y5"}},
            {"staging","Select Geometry k and alpha within each selection context, then test the registered signal grid at that k and alpha"},
            {"ordering","Higher mean BA, worst BA, mean accuracy, coverage, then Geometry complexity, then canonical candidate order; zero tolerance"}}},
        {"fitted_states",std::move(states)}};
}

struct FixedSearch
{
    std::optional<KnnClassifier> model;
    std::vector<KnnNeighbors> rows;
    VoteMeasure measure;
};

auto SearchFixedPolicy(const ClassificationDataset & train, const ClassificationDataset & test,
    const FoldTraining & fit, std::span<const std::size_t> targets, std::size_t k, BlockWeights weights, int jobs)
{
    const auto metric = PackedMetric(fit.scaler, weights);
    FixedSearch result;
    result.model = FitBlockKnn(fit, metric);
    result.measure = FitVoteMeasure(train,fit,false);
    if (result.model)
    {
        const auto queries = PrepareFoldQueries(test, targets, fit.scaler, fit.transformation);
        result.rows = SearchBlockKnn(*result.model, metric, queries, std::min(fit.features.size(),k), jobs);
    }
    else
        result.rows.assign(targets.size(), KnnNeighbors{{},fit.failure.empty() ? "no-active-distances" : fit.failure});
    return result;
}

struct FixedVote
{
    ClassificationPrediction prediction;
    std::vector<double> adjusted;
};

auto VoteFixedPolicy(const FixedSearch & search, const KnnNeighbors & neighbors, std::size_t k, double alpha)
{
    if (!neighbors.failure.empty()) return FixedVote{ClassificationPrediction{.failure=neighbors.failure},{}};
    if (k > neighbors.rows.size()) return FixedVote{ClassificationPrediction{.failure="insufficient-training-neighbors"},{}};
    if (alpha == 0.)
    {
        auto prediction = search.model->Vote(neighbors,k);
        return FixedVote{prediction,prediction.probabilities};
    }
    auto vote = BalanceVotes(*search.model,neighbors,k,search.measure,false,alpha);
    return FixedVote{AdjustedDecision(vote),std::move(vote.scores)};
}

bool FixedFallbackAllowed(std::string_view failure)
{
    return failure == "query-signal-unavailable" || failure == "missing-geometry-candidate" ||
        failure == "insufficient-eligible-geometry-candidates" || failure == "missing-training-class";
}

struct FixedPrediction
{
    std::string_view policy, branch;
    FixedVote vote;
    std::vector<KnnNeighbor> neighbors;
    bool truth_in_candidates{};
    std::string integrated_failure;
};

using FixedPredictions = std::vector<std::vector<FixedPrediction>>;

auto FixedNeighborList(const ClassificationDataset & train, std::span<const KnnNeighbor> rows)
{
    json::array neighbors;
    for (const auto & n : rows)
    {
        const auto & atom = train.samples[n.sample_index];
        neighbors.push_back(json::array{train.sources[atom.source_index].model_key,
            atom.local_features.serial_id,n.squared_distance});
    }
    return neighbors;
}

FixedPredictions PredictFixedPolicies(const FixedLayouts & train, const FixedLayouts & test, const FixedPolicyFit & fit,
    std::span<const std::size_t> targets, std::span<const Element> classes,
    std::span<const FixedStandalonePolicy,2> policies, int jobs, FixedTimings & timing,
    std::ostream * geometry_candidates = nullptr)
{
    const auto search = [&](const ClassificationDataset & layout, const FoldTraining & state,
                            std::size_t k, BlockWeights weights) {
        return TimedFixed(timing.neighbor_search,[&] {
            return SearchFixedPolicy(train.geometry,layout,state,targets,k,weights,jobs);
        });
    };
    const auto vote = [&](const FixedSearch & state, const KnnNeighbors & nearest, std::size_t k, double alpha) {
        return TimedFixed(timing.voting,[&] { return VoteFixedPolicy(state,nearest,k,alpha); });
    };
    const auto geom = search(test.geometry,fit.full,51,{});
    FixedPredictions result(targets.size());
    for (std::size_t i = 0; i < targets.size(); ++i)
    {
        const auto & neighbors = geom.rows[i];
        const auto names = std::array{"B0","B1"};
        for (std::size_t j = 0; j < names.size(); ++j)
        {
            const auto k = j == 0 ? 3u : 15u;
            const auto prefix = std::span(neighbors.rows).first(std::min<std::size_t>(neighbors.rows.size(),k));
            result[i].push_back({names[j],"geometry",vote(geom,neighbors,k,j == 0 ? 0. : .5),
                {prefix.begin(),prefix.end()},false,{}});
        }
    }
    for (std::size_t j = 0; j < 2; ++j)
    {
        const auto policy = policies[j];
        const auto signal = search(test.standalone[j],fit.standalone[j],policy.k,{1.,1.});
        std::optional<FixedSearch> restricted;
        if (fit.qualified[j].sample_indices != fit.full.sample_indices)
            restricted = search(test.geometry,fit.qualified[j],51,{});
        const auto & eligible = restricted ? *restricted : geom;
        const auto & block = fit.integrated[j];
        const auto & test_block = test.integrated[j].ForMask(2);
        const auto queries = block.failure.empty() ?
            PrepareFoldQueries(test_block,targets,block.scaler,block.transformation) : std::vector<FoldQuery>{};
        const auto index = TrainingRowIndex(block,train.geometry.samples.size());
        const auto metric = PackedMetric(block.scaler,{0.,.1});
        for (std::size_t i = 0; i < targets.size(); ++i)
        {
            const auto & nearest = signal.rows[i];
            const auto & candidates = eligible.rows[i];
            if (geometry_candidates)
            {
                const auto & sample = test.geometry.samples[targets[i]];
                *geometry_candidates << json::serialize(json::object{
                    {"task",classes.size() == 3 ? "CNO" : "CNOS"},{"policy",j == 0 ? "B4" : "B5"},
                    {"source",test.geometry.sources[sample.source_index].model_key},
                    {"serial",sample.local_features.serial_id},{"failure",candidates.failure},
                    {"neighbors",FixedNeighborList(train.geometry,candidates.rows)}}) << '\n';
            }
            const auto truth = ClassIndex(classes,test.geometry.samples[targets[i]].element).value();
            const auto truth_available = std::ranges::any_of(candidates.rows,[&](const auto & n) { return n.label == truth; });
            KnnNeighbors rank;
            if (!EligibleFeatures(test.geometry,targets[i])) rank.failure = "query-geometry-unavailable";
            else if (!EligibleFeatures(test_block,targets[i])) rank.failure = "query-signal-unavailable";
            else if (!block.failure.empty()) rank.failure = block.failure;
            else if (block.sample_indices.size() < 51) rank.failure = "insufficient-eligible-geometry-candidates";
            else rank = TimedFixed(timing.reranking,[&] {
                return Rerank(candidates,51,15,&queries[i],block.features,index,metric,{0.,.1});
            });
            auto predicted = vote(eligible,rank,15,.5);
            const auto & full = result[i][1].vote;
            const bool geometry_unavailable = !EligibleFeatures(test.geometry,targets[i]);
            const bool bad_geometry = !full.prediction.predicted_class && !geometry_unavailable;
            if (bad_geometry)
                predicted = FixedVote{ClassificationPrediction{.failure=full.prediction.failure},{}};
            const auto fallback = full.prediction.predicted_class && FixedFallbackAllowed(predicted.prediction.failure);
            const auto integrated = predicted.prediction.predicted_class.has_value();
            const auto branch = bad_geometry ? "integrity-failure" : integrated ? "integrated" :
                fallback ? "geometry-fallback" : geometry_unavailable ? "unavailable" : "integrity-failure";
            result[i].push_back({j == 0 ? "B2" : "B3","signal-only",
                vote(signal,nearest,policy.k,policy.alpha),nearest.rows,false,{}});
            result[i].push_back({j == 0 ? "B4-G" : "B5-G","qualified-geometry",
                vote(eligible,candidates,15,.5),{},truth_available,{}});
            result[i].push_back({j == 0 ? "B4-I" : "B5-I",integrated ? "integrated" : "unavailable",
                predicted,rank.rows,truth_available,predicted.prediction.failure});
            result[i].push_back({j == 0 ? "B4" : "B5",branch,fallback ? full : predicted,
                fallback ? result[i][1].neighbors : rank.rows,truth_available,predicted.prediction.failure});
        }
    }
    return result;
}

void WriteFixedPredictions(std::ostream & out, std::string_view fold, const ClassificationDataset & train,
    const ClassificationDataset & test, std::span<const std::size_t> targets,
    std::span<const Element> classes, const FixedPredictions & predictions)
{
    for (std::size_t i = 0; i < targets.size(); ++i)
    {
        const auto & sample = test.samples[targets[i]];
        for (const auto & row : predictions[i])
        {
            const auto & decision = row.vote.prediction;
            out << json::serialize(json::object{{"fold",fold},{"task",classes.size() == 3 ? "CNO" : "CNOS"},
                {"policy",row.policy},{"source",test.sources[sample.source_index].model_key},
                {"serial",sample.local_features.serial_id},{"truth",Label(sample.element)},
                {"prediction",decision.predicted_class ? Label(classes[*decision.predicted_class]) : ""},
                {"branch",decision.predicted_class ? row.branch :
                    row.branch == "integrity-failure" ? row.branch : "unavailable"},
                {"failure",decision.failure},{"integrated_failure",row.integrated_failure},
                {"truth_candidate_available",row.truth_in_candidates},{"neighbors",FixedNeighborList(train,row.neighbors)},
                {"raw_votes",json::value_from(decision.probabilities)},{"adjusted_scores",json::value_from(row.vote.adjusted)}}) << '\n';
        }
    }
}

auto FixedTaskTargets(const ClassificationDataset & data, std::span<const Element> classes)
{
    std::vector<std::size_t> targets;
    for (std::size_t i = 0; i < data.samples.size(); ++i)
        if (ClassIndex(classes,data.samples[i].element)) targets.push_back(i);
    return targets;
}

void RunFixedBaseline(const fs::path & manifest, const fs::path & evidence, const fs::path & historical,
    const fs::path & output, std::string_view revision, int jobs, const fs::path & frozen_path,
    bool export_geometry_candidates)
{
    const auto start = Clock::now();
    const auto catalog = ReadFixedJson(manifest);
    const auto ledger = ReadFixedJson(evidence / "fixed_unsharpened_joint_inventory.json");
    if (catalog.at("contract").as_string() != "fixed-unsharpened-v1" ||
        ledger.at("feature_contract").as_string() != "F1/Y2/Y5-fixed-v1" ||
        FileSha256(manifest) != ledger.at("dataset_manifest_sha256").as_string() ||
        catalog.at("target_inventory_sha256") != ledger.at("target_inventory_sha256"))
        throw std::invalid_argument("Fixed dataset and prepared evidence disagree");
    const auto previous = ReadFixedJson(historical);
    const auto training = LoadFixedFeatures(catalog,ledger,evidence,"training");
    auto loaded = std::chrono::duration<double>(Clock::now() - start).count();
    const auto verification_start = Clock::now();
    const auto state = FreezeFixedBaseline(catalog,ledger,evidence,training,previous,FileSha256(historical),revision);
    if (frozen_path.empty())
    {
        Output(output / "fixed_unsharpened_baseline_policy_manifest.json") << json::serialize(state) << '\n';
        return;
    }
    VerifyFixedFreeze(frozen_path,state);
    const auto validation_start = Clock::now();
    const auto validation = LoadFixedFeatures(catalog,ledger,evidence,"validation");
    loaded += std::chrono::duration<double>(Clock::now() - validation_start).count();
    RequireIndependentCohorts(training.data,validation.data);
    auto predictions = Output(output / "fixed_baseline_query_predictions.jsonl");
    std::optional<std::ofstream> geometry_candidates;
    if (export_geometry_candidates)
        geometry_candidates.emplace(Output(output / "fixed_baseline_geometry_candidates.jsonl"));
    FixedTimings timing;
    for (const auto count : {3u,4u})
    {
        const auto classes = std::span(kStudyElements).first(count);
        const auto policy = FixedStandalonePolicies(previous,count);
        const auto train = PrepareFixedLayouts(training,policy);
        const auto test = PrepareFixedLayouts(validation,policy);
        const auto targets = FixedTaskTargets(validation.data,classes);
        const auto fit = FitFixedPolicies(train,FixedTaskTargets(training.data,classes),classes,timing);
        WriteFixedPredictions(predictions,"VD-U3",training.data,validation.data,targets,classes,
            PredictFixedPolicies(train,test,fit,targets,classes,policy,jobs,timing,
                geometry_candidates ? &*geometry_candidates : nullptr));
    }
    Output(output / "fixed_baseline_timings.json") << json::serialize(json::object{
        {"workers",jobs},{"dataset_loading_seconds",loaded},
        {"freeze_verification_seconds",std::chrono::duration<double>(validation_start - verification_start).count()},
        {"geometry_fitting_seconds",timing.geometry_fit},{"signal_fitting_seconds",timing.signal_fit},
        {"neighbor_search_seconds",timing.neighbor_search},{"reranking_seconds",timing.reranking},
        {"voting_seconds",timing.voting},{"total_seconds",std::chrono::duration<double>(Clock::now() - start).count()}}) << '\n';
}

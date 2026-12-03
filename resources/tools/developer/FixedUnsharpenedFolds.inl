auto FixedGroups(const ClassificationDataset & data, const json::object & catalog, bool parent)
{
    auto grouped = data;
    for (auto & source : grouped.sources)
    {
        const auto & rows = catalog.at("sources").as_array();
        const auto found = std::ranges::find_if(rows,[&](const auto & item) {
            return item.as_object().at("source_id").as_string() == source.model_key;
        });
        if (found == rows.end() || found->as_object().at("source_role").as_string() != "training")
            throw std::invalid_argument("Only TD-U8 can enter grouped fitting");
        const auto & row = found->as_object();
        if (parent) source.validation_group = json::value_to<std::string>(row.at("experimental_parent_id"));
    }
    auto groups = BuildIndependentGroups(grouped);
    std::ranges::sort(groups,{},&IndependentGroup::id);
    if (groups.size() != (parent ? 4u : 8u) ||
        (!parent && std::ranges::any_of(groups,[](const auto & group) { return group.sources.size() != 1; })))
        throw std::invalid_argument("Unexpected reconstruction or experimental-parent grouping");
    return groups;
}

auto FixedClassTargets(const ClassificationDataset & data, std::span<const std::size_t> indices,
    std::span<const Element> classes)
{
    std::vector<std::size_t> targets;
    for (const auto index : indices)
        if (ClassIndex(classes,data.samples[index].element)) targets.push_back(index);
    return targets;
}

auto FixedFoldManifest(const ClassificationDataset & data, std::span<const IndependentGroup> groups,
    std::span<const NestedGroupedFold> folds)
{
    const auto source_ids = [&](std::span<const std::size_t> samples) {
        std::set<std::string> ids;
        for (const auto i : samples) ids.insert(data.sources[data.samples[i].source_index].model_key);
        return ids;
    };
    const auto describe = [&](const GroupedFold & fold) {
        const auto train = source_ids(fold.training), test = source_ids(fold.test);
        if (std::ranges::any_of(test,[&](const auto & source) { return train.contains(source); }))
            throw std::invalid_argument("Fixed fold has overlapping source identities");
        std::array<std::size_t,4> support{};
        for (const auto i : fold.training)
            if (const auto c = ClassIndex(kStudyElements,data.samples[i].element)) ++support[*c];
        return json::object{{"group",groups[fold.held_out_group].id},{"training_sources",json::value_from(train)},
            {"test_sources",json::value_from(test)},{"training_targets",fold.training.size()},
            {"test_targets",fold.test.size()},{"training_CNOS_support",json::value_from(support)}};
    };
    std::vector<int> counts(data.samples.size());
    json::array manifest;
    for (const auto & fold : folds)
    {
        auto outer = describe(fold.outer);
        const auto outer_test = source_ids(fold.outer.test);
        for (const auto i : fold.outer.test) ++counts.at(i);
        json::array inner;
        if (fold.inner.size() + 1 != groups.size())
            throw std::invalid_argument("Unexpected fixed inner fold count");
        for (const auto & current : fold.inner)
        {
            const auto from_outer = [&](const auto i) {
                return outer_test.contains(data.sources[data.samples[i].source_index].model_key);
            };
            if (std::ranges::any_of(current.test,from_outer) || std::ranges::any_of(current.training,from_outer))
                throw std::invalid_argument("Outer held-out reconstruction entered inner selection");
            inner.emplace_back(describe(current));
        }
        outer["inner_structure"] = std::move(inner);
        manifest.emplace_back(std::move(outer));
    }
    if (std::ranges::any_of(counts,[](const auto n) { return n != 1; }))
        throw std::invalid_argument("Every fixed target must enter exactly one outer test fold");
    return manifest;
}

void RunFixedFolds(const fs::path & manifest, const fs::path & evidence, const fs::path & historical,
    const fs::path & output, const fs::path & frozen_path, int jobs)
{
    const auto start = Clock::now();
    const auto catalog = ReadFixedJson(manifest);
    const auto ledger = ReadFixedJson(evidence / "fixed_unsharpened_joint_inventory.json");
    const auto previous = ReadFixedJson(historical);
    const auto frozen = ReadFixedJson(frozen_path);
    if (frozen.at("dataset_manifest_sha256").as_string() != FileSha256(manifest))
        throw std::invalid_argument("Fixed group validation dataset does not match the baseline freeze");
    const auto training = LoadFixedFeatures(catalog,ledger,evidence,"training");
    VerifyFixedFreeze(frozen_path,FreezeFixedBaseline(catalog,ledger,evidence,training,previous,
        FileSha256(historical),frozen.at("revision").as_string()));
    const auto reconstruction = FixedGroups(training.data,catalog,false);
    const auto parent = FixedGroups(training.data,catalog,true);
    const auto loro = BuildGroupedFolds(reconstruction);
    const auto parent_folds = BuildGroupedFolds(parent);
    Output(output / "apoferritin_reconstruction_fold_manifest.json") << json::serialize(json::object{
        {"dataset_manifest_sha256",FileSha256(manifest)},{"baseline_manifest_sha256",FileSha256(frozen_path)},
        {"biological_family","apoferritin"},{"reconstruction",FixedFoldManifest(training.data,reconstruction,loro)},
        {"experimental_parent",FixedFoldManifest(training.data,parent,parent_folds)}}) << '\n';
    auto predictions = Output(output / "apoferritin_reconstruction_predictions.jsonl");
    auto fitted_states = Output(output / "apoferritin_reconstruction_fitted_states.jsonl");
    auto timings = Output(output / "apoferritin_reconstruction_timings.csv");
    timings << "task,held_out_group,geometry_fitting_seconds,signal_fitting_seconds,neighbor_search_seconds,"
        "reranking_seconds,voting_seconds,fitting_seconds,inference_seconds\n";
    for (const auto count : {3u,4u})
    {
        const auto classes = std::span(kStudyElements).first(count);
        const auto policy = FixedStandalonePolicies(previous,count);
        const auto layouts = PrepareFixedLayouts(training,policy);
        const auto evaluate = [&](auto & folds, auto & groups) {
            for (const auto & nested : folds)
            {
                const auto & fold = nested.outer;
                const auto & id = groups[fold.held_out_group].id;
                const auto queries = FixedClassTargets(training.data,fold.test,classes);
                const auto fitting = Clock::now();
                FixedTimings timing;
                const auto fit = FitFixedPolicies(layouts,fold.training,classes,timing);
                json::array signals;
                for (std::size_t i = 0; i < fit.integrated.size(); ++i)
                    signals.push_back(json::object{{"representation",i == 0 ? "Y2" : "Y5"},
                        {"standalone",FixedTrainingState(training.data,fit.standalone[i],{1.,1.})},
                        {"qualified_geometry",FixedTrainingState(training.data,fit.qualified[i],{})},
                        {"integrated",FixedTrainingState(training.data,fit.integrated[i],{0.,.1})}});
                fitted_states << json::serialize(json::object{{"fold",id},{"task",count == 3 ? "CNO" : "CNOS"},
                    {"geometry",FixedTrainingState(training.data,fit.full,{})},{"signals",std::move(signals)}}) << '\n';
                const auto inference = Clock::now();
                const auto result = PredictFixedPolicies(layouts,layouts,fit,queries,classes,policy,jobs,timing);
                timings << (count == 3 ? "CNO" : "CNOS") << ',' << id << ','
                    << timing.geometry_fit << ',' << timing.signal_fit << ',' << timing.neighbor_search << ','
                    << timing.reranking << ',' << timing.voting << ','
                    << std::chrono::duration<double>(inference - fitting).count() << ','
                    << std::chrono::duration<double>(Clock::now() - inference).count() << '\n' << std::flush;
                WriteFixedPredictions(predictions,id,training.data,training.data,queries,classes,result);
                std::cout << id << ' ' << (count == 3 ? "CNO" : "CNOS") << " evaluated\n" << std::flush;
            }
        };
        evaluate(loro,reconstruction);
        evaluate(parent_folds,parent);
    }
    std::cout << "Fixed grouped validation wall seconds: "
        << std::chrono::duration<double>(Clock::now() - start).count() << '\n';
}

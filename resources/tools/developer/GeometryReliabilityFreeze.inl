void CheckReliabilityInventory(const json::object & registry)
{
    const auto & sources = registry.at("sources").as_array();
    if (sources.size() < 3) throw std::invalid_argument("V4 requires at least three predeclared families");
    std::set<std::string> accessions, families, parents, models, maps;
    for (const auto & value : sources)
    {
        const auto & row = value.as_object();
        const auto insert = [&](auto & set, const char * key) {
            return set.insert(json::value_to<std::string>(row.at(key))).second;
        };
        const auto resolution = row.at("resolution_angstrom").to_number<double>();
        if (row.at("tier").as_string() != "V4" || !(resolution > 0. && resolution < 2.) ||
            row.at("resolution_method").as_string() != "FSC 0.143 CUT-OFF" ||
            !insert(accessions,"pdb") || !insert(families,"family") || !insert(parents,"experimental_parent") ||
            !insert(models,"model_sha256") || !insert(maps,"map_sha256"))
            throw std::invalid_argument("V4 depends on independent source, family and parent provenance");
    }
}

json::array FreezeGeometrySignalMatrix(const TransferCohort & training, std::span<const std::size_t> targets)
{
    json::array policies;
    for (const auto task : {"CNO","CNOS"})
    {
        const auto classes = std::span(kStudyElements).first(std::string_view(task) == "CNO" ? 3 : 4);
        for (const auto rep : {"F1","Y2","Y5"})
        {
            const auto candidate = std::string_view(rep) == "F1" ? kStressGeometry : kStressSignal;
            const auto blocks = TransferBlocks(training,rep);
            const auto geometry = FitGeometrySignalBlock(blocks,targets,classes,0);
            const auto signal = BlockMask(candidate.weights)
                ? FitGeometrySignalBlock(blocks,targets,classes,2) : geometry;
            if (geometry.sample_indices != signal.sample_indices)
                throw std::invalid_argument("Frozen V-GS requires an explicit distinct common-training geometry policy");
            if (!geometry.failure.empty() || !signal.failure.empty())
                throw std::invalid_argument("Frozen V-GS training blocks unavailable");
            const auto name = std::string_view(rep) == "F1" ? "V-GS-G1" : std::string("V-GS-")+rep;
            policies.push_back(json::object{{"task",task},{"name",name},{"representation",rep},{"robust",true},
                {"scaler","S0"},{"k",candidate.k},{"kg",candidate.kg},{"alpha",candidate.alpha},
                {"signal",candidate.weights.own_signal},{"peeling",candidate.weights.peeling},
                {"block_preprocessing",FitFrozenBlockPreprocessing(blocks,targets,classes,candidate)},
                {"common_training_geometry","V-GS-G1 (same eligible training identities)"}});
        }
    }
    return policies;
}

std::vector<std::size_t> StressRepresentativeTargets(const ClassificationDataset & data)
{
    std::vector<std::size_t> targets;
    for (std::size_t i = 0; i < data.samples.size(); ++i)
    {
        const auto & family = data.sources.at(data.samples[i].source_index).map_family;
        if (family == "emd-19436" || family == "emd-11103" || family == "emd-22972" || family == "emd-31910")
            targets.push_back(i);
    }
    return targets;
}

json::array StressTrainingSources(const TransferCohort & replay)
{
    json::array sources;
    for (std::size_t i = 0; i < replay.data.sources.size(); ++i)
    {
        const auto & source = replay.data.sources[i];
        sources.push_back(json::object{{"model_key",source.model_key},{"map_family",source.map_family},
            {"experimental_parent",source.validation_group},{"chains",json::value_from(replay.scopes[i].chains)},
            {"joint_run",replay.scopes[i].signal.run_id},
            {"model_sha256",json::value_from(source.metadata->model_sha256)},
            {"map_sha256",json::value_from(source.metadata->map_sha256)}});
    }
    return sources;
}

TransferCohort ReadStressTraining(const fs::path & config_path, const fs::path & output)
{
    const auto config = ReadFrozenPolicy(config_path);
    const auto dataset = config_path.parent_path()/"classification_dataset_manifest.json";
    if (FileSha256(dataset) != config.at("dataset_sha256").as_string() ||
        !config.at("model_only").as_array().empty())
        throw std::invalid_argument("Frozen stress training requires a verified replay dataset and full Joint runs");
    auto replay = BuildObservedReplayCohort(LoadGeometryCohort(dataset),output);
    if (replay.data.sources.size() != 4 || StressRepresentativeTargets(replay.data).size() != replay.data.samples.size())
        throw std::invalid_argument("Unexpected stress training source inventory");
    return replay;
}

void FreezeGeometryReliability(const fs::path & manifest, const fs::path & ledger, const fs::path & previous,
    const fs::path & candidate_registry, const fs::path & design, const fs::path & output, std::string_view revision)
{
    auto frozen = ReadFrozenPolicy(previous);
    if (frozen.at("policy_version").to_number<int>() != 3)
        throw std::invalid_argument("Prior frozen V3 state is required");
    const auto training = LoadTransferCohort(manifest,ledger,output/"training-audit",true);
    CheckFrozenTraining(frozen,training);
    const auto candidates = ReadFrozenPolicy(candidate_registry);
    CheckReliabilityInventory(candidates);
    const auto contract = ReadFrozenPolicy(design);
    const auto & known = contract.at("V_Known").as_array();
    for (const auto & entry : candidates.at("sources").as_array())
    {
        const auto & row = entry.as_object();
        if (row.at("family").as_string() == "apoferritin" || std::ranges::any_of(known,[&](const auto & item) {
            const auto & source = item.as_object();
            for (const auto field : {"pdb","emdb","family","experimental_parent","model_sha256","map_sha256"})
                if (const auto * value = source.if_contains(field); value && *value == row.at(field)) return true;
            return false;
        })) throw std::invalid_argument("V4 includes a previously evaluated family or source");
    }
    std::vector<std::size_t> training_indices(training.data.samples.size());
    std::iota(training_indices.begin(),training_indices.end(),std::size_t{});
    json::array policies;
    for (const auto & element : frozen.at("policies").as_array())
    {
        const auto & row = element.as_object();
        const auto name = row.at("name").as_string();
        if (name == "V-F1" || name == "V-F1-B" || name == "V-Y2" || name == "V-Y5" ||
            (name == "V-Y5-B" && row.at("task").as_string() == "CNO"))
            policies.push_back(element);
    }
    for (auto & row : FreezeGeometrySignalMatrix(training,training_indices)) policies.push_back(std::move(row));
    json::array stress_training;
    const auto representative_targets = StressRepresentativeTargets(training.data);
    if (representative_targets.size() != 6074)
        throw std::invalid_argument("Frozen stress training target inventory changed");
    const auto d1 = FreezeGeometrySignalMatrix(training,representative_targets);
    for (const auto & element : contract.at("stress_training_inputs").as_array())
    {
        const auto path = fs::path(json::value_to<std::string>(element));
        const auto configuration = ReadFrozenPolicy(path);
        const auto replay = ReadStressTraining(path,output/path.parent_path().filename());
        const auto replay_sources = StressTrainingSources(replay);
        for (const auto & item : replay_sources)
        {
            const auto & source = item.as_object();
            const auto match = std::ranges::find(training.data.sources,json::value_to<std::string>(source.at("map_family")),
                &ClassificationSource::map_family);
            if (match == training.data.sources.end() ||
                source.at("map_sha256") != json::value_from(match->metadata->map_sha256) ||
                source.at("experimental_parent").as_string() != match->validation_group)
                throw std::invalid_argument("Frozen stress source changed its fixed original Map or parent");
        }
        std::vector<std::size_t> selected(replay.data.samples.size());
        std::iota(selected.begin(),selected.end(),std::size_t{});
        const auto identity = [](const ClassificationDataset & data,std::span<const std::size_t> indices) {
            std::set<std::tuple<std::string,std::string,int,Element>> result;
            for (const auto i : indices)
            {
                const auto & item = data.samples[i];
                const auto & source = data.sources.at(item.source_index);
                if (!result.emplace(source.validation_group,source.map_family,item.local_features.serial_id,item.element).second)
                    throw std::invalid_argument("Duplicate frozen stress identity");
            }
            return result;
        };
        if (identity(training.data,representative_targets) != identity(replay.data,selected))
            throw std::invalid_argument("Frozen stress train/test contrast would change the target inventory");
        stress_training.push_back(json::object{{"sigma",configuration.at("sigma")},{"seed",configuration.at("seed")},
            {"cohort_sha256",FileSha256(path)},{"dataset_sha256",configuration.at("dataset_sha256")},
            {"sources",replay_sources},{"GS-D1",d1},{"GS-D2",FreezeGeometrySignalMatrix(replay,selected)}});
    }
    frozen["policies"] = std::move(policies);
    frozen["revision"] = revision;
    frozen["previous_policy_sha256"] = FileSha256(previous);
    frozen["geometry_reliability"] = json::object{
        {"research_version",1},{"development_domain","TD0"},{"expanded_training_authorized",false},
        {"candidate_registry_sha256",FileSha256(candidate_registry)},{"candidate_registry",candidates},
        {"design_sha256",FileSha256(design)},{"design",contract},{"stress_training",std::move(stress_training)},
        {"training_condition","clean, eight apoferritin sources; original v3 preprocessing for retained baselines"},
        {"raw_margin","first minus second raw k=15 vote proportion"},
        {"adjusted_margin","first minus second prior-adjusted normalized score"},
        {"fallback","none; feature failures remain in target denominator"},
        {"primary_metric","protein-family-average end-to-end supported-class BA"},
        {"required_contrasts",json::array{"V-GS-Y2 versus V-GS-G1","V-GS-Y5 versus V-GS-G1"}},
    };
    Output(output/"geometry_reliability_frozen_policy_manifest.json") << json::serialize(frozen) << '\n';
}

void VerifyReliabilityExternalLedger(const json::object & freeze, const fs::path & ledger_path,
    const std::optional<std::pair<double,unsigned>> & condition, std::string_view locked_tier = "V4")
{
    const auto test = ReadFrozenPolicy(ledger_path);
    const auto & rows = test.at("sources").as_array();
    const auto & locked = freeze.at("candidate_registry").as_object().at("sources").as_array();
    const auto root = fs::path(json::value_to<std::string>(test.at("data_directory")));
    const bool uses_lock = std::ranges::any_of(rows,[&](const auto & r) { return r.as_object().at("tier").as_string()==locked_tier; });
    if (uses_lock && rows.size() != locked.size()) throw std::invalid_argument("External ledger omitted a predeclared source");
    std::set<std::string> seen;
    const auto & candidates = uses_lock ? locked : freeze.at("design").as_object().at("V_Known").as_array();
    for (const auto & item : rows)
    {
        const auto & row = item.as_object();
        const auto pdb = json::value_to<std::string>(row.at("pdb"));
        const auto match = std::ranges::find_if(candidates,[&](const auto & r) {
            return r.as_object().at("pdb").as_string()==pdb;
        });
        if (match == candidates.end() || !seen.insert(pdb).second)
            throw std::invalid_argument("Invalid research external source role: "+pdb);
        for (const auto field : {"tier","emdb","family","resolution_angstrom"})
            if (row.at(field) != match->as_object().at(field))
                throw std::invalid_argument("External source role or resolution changed: "+pdb);
        if (uses_lock)
        {
            const auto & pinned = match->as_object();
            const auto * replay = row.if_contains("replay");
            if (row.at("chains") != pinned.at("chains") || row.at("map_sha256") != pinned.at("map_sha256") ||
                row.at("map") != pinned.at("map"))
                throw std::invalid_argument("Locked Map or selection changed after policy freeze: "+pdb);
            if (condition && !replay && row.at("admission").as_string() == "unavailable" &&
                row.at("model_sha256") == pinned.at("model_sha256"))
                continue;
            if ((!condition && row.at("model_sha256") != pinned.at("model_sha256")) ||
                (condition && (!replay || replay->as_object().at("original_model_sha256") != pinned.at("model_sha256"))))
                throw std::invalid_argument("Locked Model changed after policy freeze: "+pdb);
            if (condition)
            {
                const auto & metadata = replay->as_object();
                const auto model = root / json::value_to<std::string>(row.at("model"));
                const auto map = root / json::value_to<std::string>(row.at("map"));
                if (!fs::is_regular_file(model) || FileSha256(model) != row.at("model_sha256").as_string())
                    throw std::invalid_argument("Locked perturbed Model missing or changed: "+pdb);
                if (!fs::is_regular_file(map) || FileSha256(map) != row.at("map_sha256").as_string())
                    throw std::invalid_argument("Locked fixed Map missing or changed: "+pdb);
                const auto index = static_cast<std::size_t>(match - candidates.begin());
                if (metadata.at("source_index").to_number<std::size_t>() != index)
                    throw std::invalid_argument("Locked replay source index changed: "+pdb);
            }
        }
        else
        {
            const auto & pinned = match->as_object();
            if (row.at("map_sha256") != pinned.at("map_sha256") ||
                (!condition && row.at("model_sha256") != pinned.at("model_sha256")) ||
                (condition && row.at("replay").as_object().at("original_model_sha256") != pinned.at("model_sha256")))
                throw std::invalid_argument("Previously evaluated external input changed fingerprint: "+pdb);
        }
        if (condition)
        {
            const auto & replay = row.at("replay").as_object();
            if (replay.at("sigma").to_number<double>() != condition->first ||
                replay.at("seed").to_number<unsigned>() != condition->second ||
                replay.at("map_sha256") != row.at("map_sha256") ||
                replay.at("model_sha256") != row.at("model_sha256") ||
                replay.at("selected_chains") != row.at("chains"))
                throw std::invalid_argument("External fixed-Map replay condition changed: "+pdb);
        }
    }
}

json::array MissingnessFrozenFits(const TransferCohort & train, std::span<const std::size_t> targets)
{
    json::array matrix;
    for (const auto rep : {"Y2","Y5"})
    {
        const auto blocks = TransferBlocks(train,rep);
        for (const auto count : {3u,4u})
        {
            const auto classes = std::span(kStudyElements).first(count);
            const auto full = FitGeometrySignalBlock(blocks,targets,classes,0);
            const auto signal = FitGeometrySignalBlock(blocks,targets,classes,2);
            const auto qualified = full.sample_indices == signal.sample_indices ? full :
                FitGeometrySignalBlock(blocks,signal.sample_indices,classes,0);
            if (!full.failure.empty() || !signal.failure.empty() || !qualified.failure.empty() ||
                signal.sample_indices.size() < kStressSignal.kg)
                throw std::invalid_argument("Unavailable frozen missingness training state");
            const auto identities = [&](const FoldTraining & fit) {
                std::map<std::string,json::array> by_source;
                for (const auto i : fit.sample_indices)
                {
                    const auto & atom = train.data.samples[i];
                    auto & runs = by_source[train.data.sources[atom.source_index].model_key];
                    const auto serial = atom.local_features.serial_id;
                    if (!runs.empty() && runs.back().as_array()[1].to_number<int>() + 1 == serial)
                        runs.back().as_array()[1] = serial;
                    else runs.push_back(json::array{serial,serial});
                }
                json::object rows;
                for (auto & [source,ids] : by_source) rows[source] = std::move(ids);
                return rows;
            };
            auto full_ids = identities(full);
            auto signal_ids = identities(signal);
            const bool equal = full_ids == signal_ids;
            matrix.push_back(json::object{{"representation",rep},{"task",count == 3 ? "CNO" : "CNOS"},
                {"geometry_identities",std::move(full_ids)},
                {"signal_identities",equal ? json::value("same-as-geometry") : json::value(std::move(signal_ids))},
                {"full_geometry",FrozenBlockFit(full,{})},{"qualified_geometry",FrozenBlockFit(qualified,{})},
                {"qualified_signal",FrozenBlockFit(signal,kStressSignal.weights)},
                {"full_prior",json::value_from(FitVoteMeasure(train.data,full,false).class_prior)},
                {"qualified_prior",json::value_from(FitVoteMeasure(train.data,signal,false).class_prior)}});
        }
    }
    return matrix;
}

void FreezeMissingness(const fs::path & dataset, const fs::path & audit, const fs::path & historical,
    const fs::path & at025, const fs::path & at05, const fs::path & output, std::string_view revision)
{
    const auto prior = ReadFrozenPolicy(historical);
    const auto train = LoadTransferCohort(dataset,audit,output/"training-audit",true);
    CheckFrozenTraining(prior,train);
    std::vector<std::size_t> all(train.data.samples.size());
    std::iota(all.begin(),all.end(),std::size_t{});
    const auto reps = StressRepresentativeTargets(train.data);
    const auto & reliability = prior.at("geometry_reliability").as_object();
    json::array variants;
    const auto gs_d1 = MissingnessFrozenFits(train,reps);
    for (const auto & path : {at025,at05})
    {
        const auto digest = FileSha256(path);
        const auto & historical_variants = reliability.at("stress_training").as_array();
        const auto known = std::ranges::find_if(historical_variants,[&](const auto & entry) {
            return entry.as_object().at("cohort_sha256").as_string() == digest;
        });
        if (known == historical_variants.end()) throw std::invalid_argument("Unknown frozen stress training cohort");
        const auto shifted = ReadStressTraining(path,output/path.parent_path().filename());
        const auto sources = StressTrainingSources(shifted);
        const auto & state = known->as_object();
        if (sources != state.at("sources")) throw std::invalid_argument("Frozen stress training identities changed");
        const auto target = StressRepresentativeTargets(shifted.data);
        variants.push_back(json::object{{"cohort_sha256",digest},{"sigma",state.at("sigma")},{"seed",state.at("seed")},
            {"sources",sources},{"GS-D1",gs_d1},{"GS-D2",MissingnessFrozenFits(shifted,target)}});
    }
    if (variants[0].as_object().at("sigma") == variants[1].as_object().at("sigma"))
        throw std::invalid_argument("Freeze requires both fixed stress levels");
    auto out = Output(output/"missingness_tolerant_frozen_policy_manifest.json");
    out << json::serialize(json::object{{"contract","td0-missingness-frozen-v1"},{"revision",revision},
        {"training_domain","TD0"},{"TD1_authorized",false},{"biological_family","apoferritin"},
        {"training_dataset_sha256",FileSha256(dataset)},{"training_ledger_sha256",FileSha256(audit)},
        {"historical_policy_sha256",FileSha256(historical)},{"training_sources",StressTrainingSources(train)},
        {"training_eligibility","qualified only, no imputation, full kg required"},
        {"training_identity_encoding","source key to ordered inclusive atom serial ranges"},
        {"k",kStressSignal.k},{"kg",kStressSignal.kg},{"alpha",kStressSignal.alpha},
        {"own_signal_weight",kStressSignal.weights.own_signal},{"peeling_weight",kStressSignal.weights.peeling},
        {"primary","MT-M1-FB/Y2"},{"secondary","MT-M1-FB/Y5"},
        {"diagnostics",json::array{"G1","MT-M0","MT-M1","MT-M2","MT-M0-FB","MT-M2-FB","G-M1","G-M2"}},
        {"historical_controls",json::array{"V-F1","V-Y2","V-Y5"}},
        {"canonical_order","squared distance then canonical training identity, canonical class on tied vote"},
        {"fallback",json::array{"query-signal-unavailable","insufficient-eligible-geometry-candidates",
            "missing-training-class","missing-geometry-candidate"}},
        {"fallback_state","same-task full G1, availability only; require independently verified same-condition geometry"},
        {"signed_profiles","Not Run"},
        {"primary_metric","equal-family-weight full-target supported-class balanced accuracy"},
        {"paired_compensation","recompute both gains on the intersection eligible in clean and stress"},
        {"contrasts",json::array{"MT-M1 vs MT-M0","MT-M1 vs G-M1 on common queries","MT-M1-FB vs MT-M1",
            "MT-M1-FB vs G1 on full queries","stress vs clean on common-qualified-both"}},
        {"clean",MissingnessFrozenFits(train,all)},{"stress",std::move(variants)}}) << '\n';
}

void ReplayFrozenMissingness(const fs::path & dataset, const fs::path & audit, const fs::path & historical,
    const fs::path & frozen_path, const fs::path & test_data, const fs::path & test_ledger,
    std::string_view design, const fs::path & stress_path, const fs::path & output, int jobs,
    const fs::path & v5_lock)
{
    const auto freeze = ReadFrozenPolicy(frozen_path);
    const auto prior = ReadFrozenPolicy(historical);
    if (freeze.at("contract").as_string() != "td0-missingness-frozen-v1" ||
        FileSha256(dataset) != freeze.at("training_dataset_sha256").as_string() ||
        FileSha256(audit) != freeze.at("training_ledger_sha256").as_string() ||
        FileSha256(historical) != freeze.at("historical_policy_sha256").as_string() ||
        freeze.at("primary").as_string() != "MT-M1-FB/Y2" ||
        freeze.at("k").to_number<std::size_t>() != kStressSignal.k ||
        freeze.at("kg").to_number<std::size_t>() != kStressSignal.kg ||
        freeze.at("alpha").to_number<double>() != kStressSignal.alpha ||
        freeze.at("own_signal_weight").to_number<double>() != kStressSignal.weights.own_signal ||
        freeze.at("peeling_weight").to_number<double>() != kStressSignal.weights.peeling)
        throw std::invalid_argument("Invalid frozen missingness policy or training provenance");
    const auto original = LoadTransferCohort(dataset,audit,output/"training-audit",true);
    CheckFrozenTraining(prior,original);
    if (StressTrainingSources(original) != freeze.at("training_sources"))
        throw std::invalid_argument("Clean missingness training sources changed");
    const auto * state = &freeze.at("clean");
    std::optional<TransferCohort> shifted;
    std::optional<std::pair<double,unsigned>> condition;
    const bool clean_reference = design == "clean-reference";
    if (design != "clean")
    {
        if (design != "GS-D1" && design != "GS-D2" && !clean_reference)
            throw std::invalid_argument("Unknown missingness replay design");
        const auto digest = FileSha256(stress_path);
        const auto & variants = freeze.at("stress").as_array();
        const auto match = std::ranges::find_if(variants,[&](const auto & row) {
            return row.as_object().at("cohort_sha256").as_string() == digest;
        });
        if (match == variants.end()) throw std::invalid_argument("Missingness stress training cohort not frozen");
        const auto & row = match->as_object();
        state = &row.at(clean_reference ? "GS-D1" : design);
        if (!clean_reference) condition.emplace(row.at("sigma").to_number<double>(),row.at("seed").to_number<unsigned>());
        if (design == "GS-D2")
        {
            shifted.emplace(ReadStressTraining(stress_path,output/"perturbed-training-audit"));
            if (StressTrainingSources(*shifted) != row.at("sources"))
                throw std::invalid_argument("Frozen missingness replay training changed");
        }
    }
    const auto & train = shifted ? *shifted : original;
    auto fitting = StressRepresentativeTargets(train.data);
    if (design == "clean")
    {
        fitting.resize(train.data.samples.size());
        std::iota(fitting.begin(),fitting.end(),std::size_t{});
    }
    if (MissingnessFrozenFits(train,fitting) != *state)
        throw std::invalid_argument("Training identities or fitted missingness preprocessing changed");
    const auto & historical_guard = prior.at("geometry_reliability").as_object();
    if (v5_lock.empty())
        VerifyReliabilityExternalLedger(historical_guard,test_ledger,condition);
    else
    {
        const auto inventory = ReadFrozenPolicy(v5_lock);
        if (inventory.at("frozen_policy_sha256").as_string() != FileSha256(frozen_path))
            throw std::invalid_argument("V5 source lock does not reference the exact missingness freeze");
        const auto & locked = inventory.at("sources").as_array();
        if (locked.size() < 3) throw std::invalid_argument("V5 requires three predeclared independent families");
        const auto audited = ReadFrozenPolicy(test_ledger);
        if (audited.at("sources").as_array().size() != locked.size())
            throw std::invalid_argument("V5 ledger omitted a predeclared source");
        const auto & known = historical_guard.at("design").as_object().at("V_Known").as_array();
        const auto & v4 = historical_guard.at("candidate_registry").as_object().at("sources").as_array();
        const auto development = ReadFrozenPolicy(audit);
        for (const auto field : {"pdb","emdb","family","experimental_parent","model_sha256","map_sha256"})
        {
            std::set<std::string> values;
            for (const auto * cohort : {&known,&v4,&development.at("sources").as_array()})
                for (const auto & item : *cohort)
                    if (const auto * found = item.as_object().if_contains(field); found && found->is_string())
                        values.insert(json::value_to<std::string>(*found));
            if (std::string_view(field) == "family") values.insert("apoferritin");
            for (const auto & row : locked)
                if (!values.insert(json::value_to<std::string>(row.as_object().at(field))).second)
                    throw std::invalid_argument("V5 reused a development or evaluation identity: " + std::string(field));
        }
        for (const auto & entry : locked)
        {
            const auto & row = entry.as_object();
            const auto resolution = row.at("resolution_angstrom").to_number<double>();
            if (row.at("tier").as_string() != "V5" || !(resolution > 0. && resolution < 2.) ||
                row.at("resolution_method").as_string() != "FSC 0.143 CUT-OFF")
                throw std::invalid_argument("V5 requires deposited FSC 0.143 below 2 angstrom");
        }
        json::object guard{{"candidate_registry",inventory},{"design",historical_guard.at("design")}};
        VerifyReliabilityExternalLedger(guard,test_ledger,condition,"V5");
    }
    const auto external = LoadTransferCohort(test_data,test_ledger,output/"external-audit",false,false,condition.has_value());
    RequireIndependentCohorts(train.data,external.data);
    MissingnessOutputs outputs(output);
    const auto groups = BuildIndependentGroups(external.data);
    for (const auto rep : {"Y2","Y5"})
    {
        const auto training = TransferBlocks(train,rep), test = TransferBlocks(external,rep);
        for (const auto count : {3u,4u})
            for (const auto & group : groups)
                WriteMissingnessFold(outputs,MissingnessContext("external",count == 3 ? "CNO" : "CNOS",
                    rep,design,condition ? condition->second : 20261201,condition ? condition->first : 0.,group.id),
                    training,test,fitting,group.samples,std::span(kStudyElements).first(count),jobs);
    }
}

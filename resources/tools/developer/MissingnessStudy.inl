struct MissingnessOutputs
{
    std::ofstream predictions, preprocessing, timings, masks;

    explicit MissingnessOutputs(const fs::path & output)
        : predictions(Output(output/"missingness_query_predictions.csv")),
          preprocessing(Output(output/"missingness_training_support.jsonl")),
          timings(Output(output/"missingness_timings.csv")), masks(Output(output/"missingness_masks.csv"))
    {
        predictions << "condition,task,representation,design,seed,sigma,group,source,map_sha256,serial,element,"
            "geometry_feature_available,query_signal_available,original_eligible,original_kg_squared,"
            "m1_candidates,m2_candidates,m2_kg_squared,m2_last_rank,m2_skipped,m2_distance_ratio,m2_distance_status,"
            "m1_candidate_classes,m2_candidate_classes,m1_candidate_sources,m2_candidate_sources,"
            "G0,G1,G-M1,G-M2,MT-M0,MT-M1,MT-M2,G1_failure,MT-M0_failure,MT-M1_failure,MT-M2_failure,"
            "G1_raw_votes,MT-M0_raw_votes,MT-M1_raw_votes,MT-M2_raw_votes\n";
        timings << "condition,task,representation,design,seed,sigma,group,strict_total_seconds,"
            "tolerant_preprocessing_seconds,tolerant_candidate_search_and_locality_seconds,"
            "tolerant_rerank_seconds,tolerant_voting_seconds\n";
        masks << "condition,seed,group,side,source,serial\n";
    }
};

std::string MissingnessContext(std::string_view condition, std::string_view task, std::string_view rep,
    std::string_view design, unsigned seed, double sigma, std::string_view group)
{
    std::ostringstream out;
    out << condition << ',' << task << ',' << rep << ',' << design << ',' << seed << ',' << sigma << ',' << group;
    return out.str();
}

void WriteMissingnessFold(MissingnessOutputs & output, const std::string & context,
    const GeometrySignalCohort & train, const GeometrySignalCohort & test, std::span<const std::size_t> fitting,
    std::span<const std::size_t> targets, std::span<const Element> classes, int jobs)
{
    const auto start = Clock::now();
    const auto strict = PredictGeometryStress(train, test, fitting, targets, classes, jobs);
    const auto strict_seconds = std::chrono::duration<double>(Clock::now() - start).count();
    const auto tolerant = PredictTolerant(train, test, strict.fold, targets, classes, jobs);
    const auto & g = strict.fold.blocks[0].training;
    const auto & s = strict.fold.blocks[2].training;
    const auto gp = FitVoteMeasure(train.data,g,false);
    const auto sp = FitVoteMeasure(train.data,s,false);
    output.preprocessing << json::serialize(json::object{{"context",context},{"k",kStressSignal.k},
        {"kg",kStressSignal.kg},{"alpha",kStressSignal.alpha},{"signal_weight",kStressSignal.weights.own_signal},
        {"full_geometry",FrozenBlockFit(g,{})},{"qualified_geometry",FrozenBlockFit(tolerant.qualified_geometry,{})},
        {"qualified_signal",FrozenBlockFit(s,kStressSignal.weights)},{"full_prior",json::value_from(gp.class_prior)},
        {"qualified_prior",json::value_from(sp.class_prior)}}) << '\n';
    output.timings << context << ',' << strict_seconds << ',' << tolerant.preprocessing_seconds
        << ',' << tolerant.search_seconds << ',' << tolerant.rerank_seconds << ',' << tolerant.voting_seconds << '\n';
    auto & out = output.predictions;
    constexpr auto kg = kStressSignal.kg;
    const auto composition = [&](const std::array<const KnnNeighbors *,2> & neighbors) {
        for (const auto * item : neighbors)
        {
            std::array<std::size_t,4> count{};
            for (const auto & row : item->rows) ++count[row.label];
            out << ',' << count[0] << '|' << count[1] << '|' << count[2] << '|' << count[3];
        }
        for (const auto * item : neighbors)
        {
            std::map<std::string,std::size_t> sources;
            for (const auto & row : item->rows)
                ++sources[train.data.sources[train.data.samples[row.sample_index].source_index].map_family];
            out << ',';
            const char * separator = "";
            for (const auto & [key, count] : sources) { out << separator << key << '=' << count; separator = "|"; }
        }
    };
    for (std::size_t q = 0; q < targets.size(); ++q)
    {
        const auto i = targets[q];
        const auto & sample = test.data.samples[i];
        if (!ClassIndex(classes,sample.element)) continue;
        const auto & source = test.data.sources[sample.source_index];
        const auto & m1 = tolerant.candidates_m1[q];
        const auto & m2 = tolerant.candidates_m2[q];
        const auto full = strict.fold.geometry_neighbors.empty() ? std::span<const KnnNeighbor>{} :
            std::span(strict.fold.geometry_neighbors[q].rows);
        const auto rank = tolerant.last_rank[q];
        out << context << ',' << source.map_family << ',' << *source.metadata->map_sha256 << ','
            << sample.local_features.serial_id << ',' << Label(sample.element) << ','
            << EligibleFeatures(test.geometry,i) << ',' << EligibleFeatures(test.ForMask(2),i) << ','
            << tolerant.original_eligible[q] << ',';
        if (full.size() >= kg) out << full[kg-1].squared_distance;
        out << ',' << m1.rows.size() << ',' << m2.rows.size() << ',';
        if (!m2.rows.empty()) out << m2.rows.back().squared_distance;
        out << ',';
        if (rank) out << rank;
        out << ',';
        if (rank) out << rank-kg;
        out << ',';
        if (rank && full[kg-1].squared_distance > 0.)
            out << std::sqrt(m2.rows.back().squared_distance / full[kg-1].squared_distance);
        out << ',' << (!rank ? "unavailable" : full[kg-1].squared_distance > 0. ? "available" : "zero-full-distance");
        composition({&m1,&m2});
        for (const auto * policy : {&strict.natural,&strict.geometry,&tolerant.matched_m1,&tolerant.matched_m2,
                                   &strict.integrated,&tolerant.m1,&tolerant.m2})
        {
            out << ',';
            if (const auto prediction = (*policy)[q].predicted_class) out << Label(classes[*prediction]);
        }
        for (const auto * policy : {&strict.geometry,&strict.integrated,&tolerant.m1,&tolerant.m2})
            out << ',' << (*policy)[q].failure;
        for (const auto * policy : {&strict.geometry,&strict.integrated,&tolerant.m1,&tolerant.m2})
        {
            out << ',';
            const char * separator = "";
            for (const auto raw : (*policy)[q].probabilities) { out << separator << raw; separator = "|"; }
        }
        out << '\n';
    }
}

void ControlledMissingness(const fs::path & manifest, const fs::path & ledger, const fs::path & previous,
    const fs::path & output, int jobs)
{
    const auto clean = LoadTransferCohort(manifest, ledger, output/"clean", true);
    CheckFrozenTraining(ReadFrozenPolicy(previous), clean);
    auto groups = BuildIndependentGroups(clean.data);
    for (auto & group : groups)
        std::erase_if(group.samples, [&](auto i) {
            const auto & family = clean.data.sources[clean.data.samples[i].source_index].map_family;
            return family != "emd-19436" && family != "emd-11103" &&
                family != "emd-22972" && family != "emd-31910";
        });
    if (groups.size() != 4 || std::accumulate(groups.begin(),groups.end(),std::size_t{},
            [](auto n, const auto & g) {return n + g.samples.size();}) != 6074)
        throw std::invalid_argument("Controlled missingness requires the fixed 6,074-target inventory");
    MissingnessOutputs outputs(output);
    for (const auto & held : groups)
    {
        std::vector<std::size_t> fitting;
        for (const auto & group : groups)
            if (group.id != held.id) fitting.insert(fitting.end(), group.samples.begin(), group.samples.end());
        for (const auto rep : {"Y2","Y5"})
        {
            const auto original = TransferBlocks(clean, rep);
            const auto run = [&](std::string condition, unsigned seed, unsigned training_rate,
                                 unsigned query_rate, std::span<const std::size_t> cluster = {}) {
                auto train = original;
                auto test = original;
                const auto mask = [&](auto & cohort, std::span<const std::size_t> indices, unsigned rate,
                                      std::string_view side, unsigned side_seed) {
                    if (!rate) return;
                    std::mt19937_64 random(seed + side_seed);
                    for (const auto i : indices)
                    {
                        if (rate < 100 && random() % 100 >= rate) continue;
                        auto & values = cohort.without_peeling.research->rows[i];
                        if (!values) continue;
                        values.reset();
                        if (std::string_view(rep) != "Y2") continue;
                        const auto & sample = clean.data.samples[i];
                        outputs.masks << condition << ',' << seed << ',' << held.id << ',' << side << ','
                            << clean.data.sources[sample.source_index].map_family << ','
                            << sample.local_features.serial_id << '\n';
                    }
                };
                mask(train, cluster.empty() ? std::span<const std::size_t>(fitting) : cluster,
                    training_rate,"training",0);
                mask(test,held.samples,query_rate,"query",1009);
                for (const auto count : {3u,4u})
                    WriteMissingnessFold(outputs,MissingnessContext(condition,count == 3 ? "CNO" : "CNOS",
                        rep,"controlled",seed,0.,held.id),train,test,fitting,held.samples,
                        std::span(kStudyElements).first(count),jobs);
            };
            run("CM0",20261201,0,0);
            for (const auto seed : {20261201u,20261202u,20261203u})
                for (const auto rate : {1u,5u,10u,25u})
                {
                    const auto suffix = "-" + std::to_string(rate);
                    run("CM1"+suffix,seed,rate,0);
                    run("CM3"+suffix,seed,0,rate);
                    run("CM4"+suffix,seed,rate,rate);
                }
            for (const auto & group : groups)
                if (group.id != held.id) run("CM2-"+group.id,20261201,100,0,group.samples);
            run("all-training",20261201,100,0);
            run("all-query",20261201,0,100);
        }
    }
}

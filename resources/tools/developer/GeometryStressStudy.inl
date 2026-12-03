SimulationCohort LoadStressReplays(const fs::path & dataset, const json::array & unavailable)
{
    SimulationCohort result;
    if (!ReadFrozenPolicy(dataset).at("sources").as_array().empty())
        result = LoadGeometryCohort(dataset, true);
    else
        result.geometry.names = {kLocalFittingFeatureNames[0],kLocalFittingFeatureNames[1]};
    for (const auto & entry : unavailable)
    {
        const auto & row = entry.as_object();
        const auto & replay = row.at("replay").as_object();
        const auto path = fs::path(json::value_to<std::string>(row.at("model")));
        const auto model_sha = json::value_to<std::string>(replay.at("model_sha256"));
        if (FileSha256(path) != model_sha) throw std::invalid_argument("Model-only stress replay changed fingerprint");
        auto model = ReadModel(path);
        const auto chains = json::value_to<std::set<std::string>>(row.at("chains"));
        model->SelectAtoms([&](const AtomObject & atom) {
            return atom.GetElement() != Element::HYDROGEN && chains.contains(atom.GetChainID());
        });
        auto scope = CaptureRun(*model);
        if (model->GetPdbID() != row.at("pdb").as_string() ||
            model->GetResolution() != row.at("resolution_angstrom").to_number<double>() ||
            scope.chains != chains)
            throw std::invalid_argument("Model-only stress replay changed its source or selected scope");
        const auto geometry = ComputeGeometry(CaptureGeometry(*model));
        ClassificationSource source;
        source.database = fs::canonical(path);
        source.model_key = json::value_to<std::string>(row.at("model_key"));
        source.validation_group = json::value_to<std::string>(row.at("validation_group"));
        source.map_family = json::value_to<std::string>(row.at("map_family"));
        auto samples = BuildClassificationSamples(*model,source,result.data.sources.size());
        source.metadata.emplace();
        source.metadata->model_sha256 = model_sha;
        source.metadata->map_sha256 = json::value_to<std::string>(replay.at("map_sha256"));
        for (auto & sample : samples)
        {
            auto & features = result.geometry.rows.emplace_back();
            const auto found = geometry.find(sample.local_features.serial_id);
            if (found != geometry.end() && std::isfinite(found->second.geometry.sum) &&
                std::isfinite(found->second.geometry.distance))
                features = FeatureVector{found->second.geometry.sum,found->second.geometry.distance};
            result.estimated.emplace_back();
            result.data.samples.push_back(std::move(sample));
        }
        result.data.sources.push_back(std::move(source));
        result.scopes.push_back(std::move(scope));
    }
    return result;
}

void MultiScaleGeometryStress(const fs::path & original, const fs::path & ledger, const fs::path & frozen_path,
    const fs::path & cohort, const fs::path & output, int jobs, bool missingness = false)
{
    using Identity = std::tuple<std::string, std::string, std::string, int, Element>;
    const auto identity = [](const ClassificationDataset & data, std::size_t i) -> Identity {
        const auto & sample = data.samples[i];
        const auto & source = data.sources[sample.source_index];
        return {source.validation_group,source.map_family,*source.metadata->map_sha256,
            sample.local_features.serial_id,sample.element};
    };
    const auto clean = LoadTransferCohort(original, ledger, output / "clean", true, true);
    CheckFrozenTraining(ReadFrozenPolicy(frozen_path), clean);
    const auto config = ReadFrozenPolicy(cohort);
    const auto sigma = config.at("sigma").to_number<double>();
    const auto seed = config.at("seed").to_number<unsigned>();
    if ((sigma != .025 && sigma != .05 && sigma != .1) || seed < 20261201 || seed > 20261203)
        throw std::invalid_argument("Unexpected coordinate stress condition");
    const auto dataset = cohort.parent_path() / "classification_dataset_manifest.json";
    if (FileSha256(dataset) != config.at("dataset_sha256").as_string())
        throw std::invalid_argument("Stress dataset changed after replay inventory reconciliation");
    const auto shifted = BuildObservedReplayCohort(LoadStressReplays(dataset, config.at("model_only").as_array()), output / "shifted");
    WriteAudit(output / "shifted",shifted.data,shifted.scopes);
    const auto & provenance = config.at("perturbations").as_array();
    if (shifted.data.sources.size() != 4 || provenance.size() != 4)
        throw std::invalid_argument("Expected all four representative sources prior to classifier fitting");
    std::set<std::string> families;
    const std::map<std::string, unsigned> representatives{{"emd-19436",0},{"emd-11103",1},{"emd-22972",6},{"emd-31910",7}};
    for (const auto & source : shifted.data.sources)
    {
        const auto record = std::ranges::find_if(provenance, [&](const auto & row) {
            return row.as_object().at("key").as_string() == source.model_key;
        });
        const auto baseline = std::ranges::find(clean.data.sources, source.map_family, &ClassificationSource::map_family);
        const auto i = static_cast<std::size_t>(&source - shifted.data.sources.data());
        const auto j = static_cast<std::size_t>(baseline - clean.data.sources.begin());
        if (!families.insert(source.map_family).second || !representatives.contains(source.map_family)
            || !source.metadata || record == provenance.end() || baseline == clean.data.sources.end()
            || source.validation_group != baseline->validation_group
            || clean.scopes[j].chains != shifted.scopes[i].chains)
            throw std::invalid_argument("Unexpected stress source or selected chains");
        const auto & row = record->as_object();
        if (row.at("sigma").to_number<double>() != sigma || row.at("seed").to_number<unsigned>() != seed
            || row.at("source_index").to_number<unsigned>() != representatives.at(source.map_family)
            || row.at("original_model_sha256") != json::value_from(baseline->metadata->model_sha256)
            || row.at("model_sha256") != json::value_from(source.metadata->model_sha256)
            || row.at("map_sha256") != json::value_from(source.metadata->map_sha256)
            || source.metadata->map_sha256 != baseline->metadata->map_sha256)
            throw std::invalid_argument("Fixed-Map replay provenance changed");
    }
    std::map<Identity, std::size_t> paired;
    for (std::size_t i = 0; i < clean.data.samples.size(); ++i)
        if (families.contains(clean.data.sources[clean.data.samples[i].source_index].map_family)
            && !paired.emplace(identity(clean.data, i), i).second)
            throw std::invalid_argument("Duplicate clean atom identity");
    const auto test_groups = BuildIndependentGroups(shifted.data);
    auto clean_groups = BuildIndependentGroups(clean.data);
    for (auto & group : clean_groups)
        std::erase_if(group.samples, [&](auto i) { return !paired.contains(identity(clean.data, i)); });
    if (paired.size() != shifted.data.samples.size() || test_groups.size() != 4 || clean_groups.size() != 4)
        throw std::invalid_argument("Unpaired full target population");
    std::vector<std::size_t> original_index;
    std::set<Identity> perturbed;
    for (std::size_t i = 0; i < shifted.data.samples.size(); ++i)
    {
        const auto key = identity(shifted.data, i);
        if (!perturbed.insert(key).second) throw std::invalid_argument("Duplicate perturbed atom identity");
        original_index.push_back(paired.at(key));
    }

    auto shifts = Output(output / "geometry_stress_feature_shifts.csv");
    shifts << "group,map_family,map_sha256,serial,element,sigma,seed,geometry_sum,nearest_distance,A,tau,C,"
        "relative_A,relative_width,global_charge,relative_M,integral_charge_fraction,signal_peeling,tail_peeling,"
        "observed_tail,fitted_tail,observed_minus_fitted,signal_support,tail_support,clean_run,shifted_run\n";
    for (std::size_t i = 0; i < original_index.size(); ++i)
    {
        const auto & sample = shifted.data.samples[i];
        const auto & source = shifted.data.sources[sample.source_index];
        const auto j = original_index[i];
        const auto & before = clean.data.samples[j];
        const auto & pre = clean.records[j];
        const auto & post = shifted.records[i];
        const auto & x = clean.parameters[j];
        const auto & y = shifted.parameters[i];
        const auto & t0 = TailFor(clean.scopes,before);
        const auto & t1 = TailFor(shifted.scopes,sample);
        shifts << source.validation_group << ',' << source.map_family << ',' << *source.metadata->map_sha256
            << ',' << sample.local_features.serial_id << ',' << Label(sample.element) << ',' << sigma << ',' << seed;
        const auto difference = [&](std::optional<double> a, std::optional<double> b) {
            shifts << ',';
            if (a && b) Value(shifts,std::optional{*b-*a});
        };
        for (const auto axis : {0u,1u})
            difference(clean.geometry.rows[j] ? std::optional{(*clean.geometry.rows[j])[axis]} : std::nullopt,
                       shifted.geometry.rows[i] ? std::optional{(*shifted.geometry.rows[i])[axis]} : std::nullopt);
        difference(pre.point ? std::optional{pre.point->amplitude} : std::nullopt,
                   post.point ? std::optional{post.point->amplitude} : std::nullopt);
        difference(pre.point ? std::optional{pre.point->width} : std::nullopt,
                   post.point ? std::optional{post.point->width} : std::nullopt);
        difference(pre.point ? std::optional{pre.point->charge} : std::nullopt,
                   post.point ? std::optional{post.point->charge} : std::nullopt);
        difference(x.amplitude.value,y.amplitude.value);
        difference(x.width.value,y.width.value);
        difference(x.charge.value,y.charge.value);
        difference(clean.responses[j][2].value,shifted.responses[i][2].value);
        difference(clean.responses[j][1].value,shifted.responses[i][1].value);
        for (const auto f : {2u,3u})
            difference(before.missing[f] ? std::nullopt : std::optional{before.local_features.features[f]},
                       sample.missing[f] ? std::nullopt : std::optional{sample.local_features.features[f]});
        difference(t0.observed.value,t1.observed.value);
        difference(t0.fitted.value,t1.fitted.value);
        difference(t0.difference.value,t1.difference.value);
        shifts << ',' << static_cast<long long>(t1.available[0])-static_cast<long long>(t0.available[0])
            << ',' << static_cast<long long>(t1.available[1])-static_cast<long long>(t0.available[1])
            << ',' << clean.scopes[before.source_index].signal.run_id
            << ',' << shifted.scopes[sample.source_index].signal.run_id << '\n';
    }
    auto results = Output(output / "geometry_stress_predictions.csv");
    results << "task,group,representation,design,seed,sigma,map_family,map_sha256,serial,element,"
        "G0,G1,G2,GS,standalone,geometry_eligible,signal_eligible,geometry_training,signal_training,"
        "raw_vote_gap,raw_vote_k,adjusted_margin,nearest_squared,kth_squared,true_class_candidate,"
        "geometry_distance_contribution,signal_distance_contribution,scaled_geometry_shift,scaled_signal_shift,"
        "GS_common_training,GS_failure,GS_common_training_failure\n";
    auto preprocessing = Output(output / "geometry_stress_preprocessing.jsonl");
    std::optional<MissingnessOutputs> missing;
    if (missingness) missing.emplace(output);
    auto timing = Output(output / "geometry_stress_timings.csv");
    timing << "clean_load,clean_reconstruction,shifted_load,shifted_reconstruction,extraction,fit_query_write\n";
    const auto start = Clock::now();
    for (const std::string_view rep : {"Y2", "Y5", "Y6"})
    {
        if (rep == "Y6" && (missingness || sigma != .025 || seed != 20261201)) continue;
        const auto clean_blocks = TransferBlocks(clean, rep);
        const auto shifted_blocks = TransferBlocks(shifted, rep);
        const auto clean_only = TransferLayout(clean, rep, false);
        const auto shifted_only = TransferLayout(shifted, rep, false);
        for (const auto count : {3u,4u})
        {
            const auto task = count == 3 ? "CNO" : "CNOS";
            const auto classes = std::span(kStudyElements).first(count);
            for (const auto & c : clean_groups)
            {
                const auto shifted_group = std::ranges::find(test_groups, c.id, &IndependentGroup::id);
                if (shifted_group == test_groups.end() || c.samples.size() != shifted_group->samples.size())
                    throw std::invalid_argument("Experimental parent pairing changed");
                for (const std::string_view design : {"clean", "GS-D1", "GS-D2"})
                {
                    const bool fit_perturbed = design == "GS-D2", test_clean = design == "clean";
                    const auto & train = fit_perturbed ? shifted_blocks : clean_blocks;
                    const auto & test = test_clean ? clean_blocks : shifted_blocks;
                    std::vector<std::size_t> fitting;
                    for (const auto & group : (fit_perturbed ? test_groups : clean_groups))
                        if (group.id != c.id) fitting.insert(fitting.end(), group.samples.begin(), group.samples.end());
                    const auto & targets = test_clean ? c.samples : shifted_group->samples;
                    if (missing)
                    {
                        WriteMissingnessFold(*missing,MissingnessContext("real",task,rep,design,
                            seed,test_clean ? 0. : sigma,c.id),train,test,fitting,targets,classes,jobs);
                        continue;
                    }
                    const auto result = PredictGeometryStress(train, test, fitting, targets, classes, jobs);
                    const auto & g = result.fold.blocks[0];
                    const auto & s = result.fold.blocks[2];
                    const auto & standalone_train = fit_perturbed ? shifted_only : clean_only;
                    const auto & standalone_test = test_clean ? clean_only : shifted_only;
                    auto fit = PrepareFoldTraining(standalone_train, fitting, classes, FeatureRepresentation::F6);
                    const auto baseline = PredictKnn(standalone_test, targets, fit, 15, jobs);
                    preprocessing << json::serialize(json::object{{"group",c.id},{"task",task},{"representation",rep},
                        {"design",design},{"geometry",FrozenBlockFit(g.training, {})},
                        {"integrated",FrozenBlockFit(s.training, kStressSignal.weights)},
                        {"standalone",FrozenBlockFit(fit, {})},
                        {"geometry_prior",json::value_from(g.training.class_counts)},
                        {"signal_prior",json::value_from(s.training.class_counts)}}) << '\n';

                    std::vector<std::size_t> before;
                    for (const auto i : targets) before.push_back(test_clean ? i : original_index[i]);
                    const auto reference = s.training.failure.empty() ?
                        PrepareFoldQueries(clean_blocks.ForMask(2), before, s.training.scaler, s.training.transformation) :
                        std::vector<FoldQuery>{};
                    const auto train_positions = TrainingRowIndex(s.training, train.data.samples.size());
                    const auto metric = PackedMetric(s.training.scaler, kStressSignal.weights);
                    std::vector<std::size_t> active_columns;
                    for (const auto column : ScalerFeatureIndices(s.training.scaler))
                        if (s.training.scaler.columns[column].active) active_columns.push_back(column);
                    for (std::size_t q = 0; q < targets.size(); ++q)
                    {
                        const auto i = targets[q];
                        const auto & sample = test.data.samples[i];
                        const auto truth = ClassIndex(classes,sample.element);
                        if (!truth) continue;
                        const auto & source = test.data.sources[sample.source_index];
                        results << task << ',' << c.id << ',' << rep << ',' << design << ',' << seed << ','
                            << (test_clean ? 0. : sigma) << ',' << source.map_family << ',' << *source.metadata->map_sha256
                            << ',' << sample.local_features.serial_id << ',' << Label(sample.element);
                        for (const auto * predictions : {&result.natural,&result.geometry,&result.common_geometry,&result.integrated,
                            &baseline})
                        {
                            results << ',';
                            if ((*predictions)[q].predicted_class) results << Label(classes[*(*predictions)[q].predicted_class]);
                        }
                        results << ',' << EligibleFeatures(test.geometry,i) << ','
                            << EligibleFeatures(test.ForMask(2),i) << ',' << g.training.sample_indices.size()
                            << ',' << s.training.sample_indices.size() << ',';
                        const auto neighbors = result.fold.geometry_neighbors.empty()
                            ? std::span<const KnnNeighbor>{} : std::span(result.fold.geometry_neighbors[q].rows);
                        if (neighbors.size() >= kStressGeometry.k)
                        {
                            std::array<int,4> votes{};
                            for (const auto & n : neighbors.first(kStressGeometry.k)) ++votes[n.label];
                            std::ranges::sort(votes, std::greater{});
                            results << votes[0] - votes[1] << ',' << kStressGeometry.k << ',';
                            Value(results,result.adjusted_margin[q]);
                            results << ',' << neighbors.front().squared_distance << ','
                                << neighbors[kStressGeometry.k-1].squared_distance << ','
                                << std::ranges::any_of(neighbors.first(std::min(neighbors.size(),kStressSignal.kg)),
                                    [&](const auto & n) {return n.label == *truth;});
                        }
                        else results << ",,,,,";
                        results << ',';
                        if (result.integrated[q].predicted_class)
                        {
                            std::array<double,2> distances{};
                            for (const auto & n : std::span(result.reranked[q].rows).first(kStressSignal.k))
                                for (std::size_t axis = 0; axis < metric.dimensions; ++axis)
                                {
                                    const auto column = metric.retained[axis];
                                    const auto gap = ((*s.queries[q].features)[column] -
                                        s.training.features[train_positions[n.sample_index]][column]) * metric.scales[axis];
                                    distances[active_columns.at(column) >= 4] += gap * gap / kStressSignal.k;
                                }
                            results << distances[0] << ',' << distances[1];
                        }
                        else results << ',';
                        results << ',';
                        if (!s.queries.empty() && !reference.empty() && s.queries[q].features && reference[q].features)
                        {
                            std::array<double,2> scaled_shifts{};
                            for (std::size_t axis = 0; axis < active_columns.size(); ++axis)
                            {
                                const auto delta = (*s.queries[q].features)[axis] - (*reference[q].features)[axis];
                                scaled_shifts[active_columns[axis] >= 4] += delta*delta;
                            }
                            results << std::sqrt(scaled_shifts[0]) << ',' << std::sqrt(scaled_shifts[1]);
                        }
                        else results << ',';
                        results << ',';
                        if (result.common_integrated[q].predicted_class)
                            results << Label(classes[*result.common_integrated[q].predicted_class]);
                        results << ',' << result.integrated[q].failure << ',' << result.common_integrated[q].failure << '\n';
                    }
                }
            }
        }
    }
    double extraction{};
    for (const auto * data : {&clean,&shifted})
        for (const auto & scope : data->scopes) extraction += scope.extraction_seconds;
    timing << clean.data.loading_seconds << ',' << clean.data.reconstruction_seconds << ','
        << shifted.data.loading_seconds << ',' << shifted.data.reconstruction_seconds << ',' << extraction << ','
        << std::chrono::duration<double>(Clock::now()-start).count() << '\n';
}

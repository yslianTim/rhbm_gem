void EvaluatePhysicalSignal(const fs::path & input, const fs::path & output, int jobs)
{
    if (ReadFrozenPolicy(input/"signal_simulation_manifest.json").at("contract").as_string() !=
        "physical-elemental-response-v1")
        throw std::invalid_argument("Expected qualified physical-elemental fixture inventory");
    std::map<std::string,SimulationCohort> simulations;
    LoadSimulation(input,simulations,true);
    auto oracle_file = std::ifstream(input/"physical_oracle_peeling.csv");
    if (!oracle_file) throw std::runtime_error("Missing physical oracle peeling evidence");
    std::map<std::pair<std::string,int>,std::array<std::optional<double>,2>> oracle;
    std::string line;
    std::getline(oracle_file,line);
    while (std::getline(oracle_file,line))
    {
        std::istringstream in(line);
        std::array<std::string,9> cell;
        for (auto & field : cell)
            if (!std::getline(in,field,',')) throw std::runtime_error("Incomplete physical oracle row");
        const auto value = [](const auto & s) {return s.empty() ? std::nullopt : std::optional{std::stod(s)};};
        if (!oracle.emplace(std::pair{cell[1],std::stoi(cell[2])},
            std::array{value(cell[6]),value(cell[8])}).second)
            throw std::runtime_error("Duplicate physical oracle atom identity");
    }
    std::map<std::string,TransferCohort> cohorts;
    for (auto & [name,sim] : simulations)
        cohorts.emplace(name,BuildObservedReplayCohort(std::move(sim),output/name));
    auto scores = Output(output/"physical_classification_results.csv");
    scores << "training_condition,test_condition,representation,scaler,parent,targets,eligible,predicted,ba,accuracy\n";
    auto preprocessing = Output(output/"physical_feature_scaling.jsonl");
    auto predictions = Output(output/"physical_query_predictions.csv");
    predictions << "training_condition,test_condition,representation,scaler,parent,source,serial,element,prediction\n";
    auto distances = Output(output/"physical_standardized_separation.csv");
    distances << "condition,representation,scaler,parent,source,serial,element,nearest_same_squared,nearest_other_squared\n";
    for (const std::string_view rep : {"Y0","Y2","Y5","YC","Y6","Y7","Y6-oracle","Y7-oracle"})
        for (const bool floor : {false,true})
        {
            std::map<std::string,ClassificationDataset> layouts;
            for (const auto & [name,cohort] : cohorts)
            {
                const bool use_oracle = rep.ends_with("-oracle");
                auto layout = TransferLayout(cohort,use_oracle ? "Y5" : rep,false);
                auto & features = *layout.research;
                if (use_oracle)
                {
                    const auto axis = features.names.size();
                    features.names.emplace_back(rep.starts_with("Y6") ? "oracle tail fraction" : "oracle minus fitted tail");
                    for (std::size_t i = 0; i < layout.samples.size(); ++i)
                        if (auto & row = features.rows[i]; row)
                        {
                            const auto & sample = layout.samples[i];
                            const auto & id = layout.sources[sample.source_index].model_key;
                            const auto & value = oracle.at({id,sample.local_features.serial_id})[rep.starts_with("Y7")];
                            if (value) (*row)[axis] = *value;
                            else row.reset();
                        }
                }
                if (floor)
                {
                    const auto steps = rep == "Y0" ? std::array{.216,.021,.006,.01} :
                        rep == "Y2" ? std::array{.03,.03,.0004083333333333333,.01} : std::array{.03,.03,.01,.01};
                    for (auto row : features.rows)
                    {
                        if (row)
                            for (std::size_t axis = 0; axis < features.names.size(); ++axis)
                                (*row)[axis] += steps.at(axis)/1.4826;
                        features.perturbations.push_back(row);
                    }
                }
                layouts.emplace(name,std::move(layout));
            }
            const auto scaler = floor ? "reference-floor" : "S0";
            for (const auto & [training,train] : layouts)
            {
                const auto groups = BuildIndependentGroups(train);
                if (groups.size() != 4) throw std::runtime_error("Expected four independent physical parents");
                for (const auto & fold : BuildGroupedFolds(groups))
                {
                    const auto & design = fold.outer;
                    const auto & parent = groups[design.held_out_group].id;
                    const auto fit = PrepareFoldTraining(train,design.training,kStudyElements);
                    preprocessing << json::serialize(json::object{{"condition",training},{"representation",rep},
                        {"scaler",scaler},{"parent",parent},{"preprocessing",FrozenBlockFit(fit,{1.,1.})}}) << '\n';
                    for (const auto & [testing,test] : layouts)
                    {
                        if (training != testing && (training == "PR0" || testing == "PR0" ||
                            (training != "PR1" && testing != "PR1"))) continue;
                        const auto test_groups = BuildIndependentGroups(test);
                        const auto held = std::ranges::find(test_groups,parent,&IndependentGroup::id);
                        if (held == test_groups.end()) throw std::runtime_error("Missing physical test parent");
                        const auto pred = PredictKnn(test,held->samples,fit,15,jobs);
                        if (training == testing && fit.failure.empty())
                        {
                            const auto model = KnnClassifier::Fit(fit.features,fit.labels,fit.sample_indices,
                                fit.scaler.dimensions,kStudyElements.size());
                            for (const auto & query : PrepareFoldQueries(test,held->samples,fit.scaler,fit.transformation))
                            {
                                if (!query.features) continue;
                                const auto & sample = test.samples[query.sample_index];
                                const auto truth = ClassIndex(kStudyElements,sample.element);
                                const auto nearest = model.Nearest(*query.features,1,truth);
                                distances << training << ',' << rep << ',' << scaler << ',' << parent << ','
                                    << test.sources[sample.source_index].model_key << ',' << sample.local_features.serial_id
                                    << ',' << Label(sample.element) << ',';
                                if (nearest.nearest_same) distances << nearest.nearest_same->squared_distance;
                                distances << ',';
                                if (nearest.nearest_different) distances << nearest.nearest_different->squared_distance;
                                distances << '\n';
                            }
                        }
                        const auto obs = EvaluationObservations(test,kStudyElements,held->samples,pred);
                        const auto metric = ComputeClassificationMetrics(obs,kStudyElements.size());
                        scores << training << ',' << testing << ',' << rep << ',' << scaler << ',' << parent << ','
                            << metric.target << ',' << metric.eligible << ',' << metric.predicted << ',';
                        Value(scores,metric.end_to_end_balanced_accuracy); scores << ',';
                        Value(scores,metric.end_to_end_accuracy); scores << '\n';
                        for (std::size_t i = 0; i < held->samples.size(); ++i)
                        {
                            const auto & sample = test.samples[held->samples[i]];
                            predictions << training << ',' << testing << ',' << rep << ',' << scaler << ',' << parent << ','
                                << test.sources[sample.source_index].model_key << ',' << sample.local_features.serial_id
                                << ',' << Label(sample.element) << ',';
                            if (pred[i].predicted_class) predictions << Label(kStudyElements[*pred[i].predicted_class]);
                            predictions << '\n';
                        }
                    }
                }
            }
        }
}

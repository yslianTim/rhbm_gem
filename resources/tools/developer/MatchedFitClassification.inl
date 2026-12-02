void EvaluateMatchedFit(const fs::path & input, const fs::path & output, int jobs)
{
    const auto preregistration = ReadFrozenPolicy(input / "matched_fit_simulation_manifest.json");
    if (preregistration.at("contract").as_string() != "matched-fit-signal-v1")
        throw std::invalid_argument("Expected preregistered matched-fit generator");
    std::map<std::string, SimulationCohort> cohorts;
    LoadSimulation(input, cohorts, true);
    auto scores = Output(output / "matched_fit_classification_results.csv");
    auto predictions = Output(output / "matched_fit_predictions.csv");
    auto preprocessing = Output(output / "matched_fit_preprocessing.jsonl");
    scores << "condition,representation,scaler,parent,k,targets,eligible,predicted,end_to_end_ba,accuracy\n";
    predictions << "condition,representation,scaler,parent,source,serial,element,prediction,eligible,p_C,p_N,p_O,p_S\n";
    const auto & reference_floor = preregistration.at("reference_floor").as_object();
    for (auto & [name, simulation] : cohorts)
    {
        const auto cohort = BuildObservedReplayCohort(std::move(simulation),output/name);
        const auto groups = BuildIndependentGroups(cohort.data);
        if (groups.size() != 4) throw std::runtime_error("Expected four independent synthetic parents");
        for (const auto & field : reference_floor)
            for (const bool reference : {false,true})
            {
                const auto rep = field.key();
                const auto & floor = field.value().as_array();
                auto data = TransferLayout(cohort,rep,false);
                if (!data.research || data.research->names.size() != floor.size()) throw std::runtime_error("Expected a research signal representation");
                const auto scaler = reference ? "reference-floor" : "S0";
                if (reference)
                {
                    // A fixed physical sensitivity control with the existing S1 paired-floor semantics.
                    for (auto row : data.research->rows)
                    {
                        if (row)
                            for (std::size_t axis = 0; axis < data.research->names.size(); ++axis)
                                (*row)[axis] += floor[axis].to_number<double>() / 1.4826;
                        data.research->perturbations.push_back(row);
                    }
                }
                for (const auto & fold : BuildGroupedFolds(groups))
                {
                    const auto & design = fold.outer;
                    const auto & group = groups[design.held_out_group].id;
                    const auto fit = PrepareFoldTraining(data,design.training,kStudyElements);
                    const auto pred = PredictKnn(data,design.test,fit,15,jobs);
                    const auto obs = EvaluationObservations(data,kStudyElements,design.test,pred);
                    const auto m = ComputeClassificationMetrics(obs,kStudyElements.size());
                    scores << name << ',' << rep << ',' << scaler << ',' << group << ",15,"
                        << m.target << ',' << m.eligible << ',' << m.predicted << ',';
                    Value(scores,m.end_to_end_balanced_accuracy); scores << ',';
                    Value(scores,m.end_to_end_accuracy); scores << '\n';
                    preprocessing << json::serialize(json::object{{"condition",name},{"representation",rep},
                        {"scaler",scaler},{"parent",group},{"preprocessing",FrozenBlockFit(fit,{1.,1.})}}) << '\n';
                    for (std::size_t q = 0; q < design.test.size(); ++q)
                    {
                        const auto & sample = data.samples[design.test[q]];
                        predictions << name << ',' << rep << ',' << scaler << ',' << group << ','
                            << data.sources[sample.source_index].model_key << ',' << sample.local_features.serial_id
                            << ',' << Label(sample.element) << ',';
                        if (pred[q].predicted_class) predictions << Label(kStudyElements[*pred[q].predicted_class]);
                        predictions << ',' << obs[q].classifier_eligible;
                        for (std::size_t c = 0; c < kStudyElements.size(); ++c)
                        {
                            predictions << ',';
                            if (c < pred[q].probabilities.size()) predictions << pred[q].probabilities[c];
                        }
                        predictions << '\n';
                    }
                }
            }
    }
}

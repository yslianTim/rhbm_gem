void WriteReliabilityQueries(const TransferCohort & cohort, std::ostream & out, std::string_view design, int jobs)
{
    const auto groups = BuildIndependentGroups(cohort.data);
    for (const auto rep : {"Y2","Y5"})
    {
        const auto blocks = TransferBlocks(cohort,rep);
        for (const auto count : {3u,4u})
        {
            if (design != "clean" && count != 4) continue;
            const auto classes = std::span(kStudyElements).first(count);
            for (const auto & fold : BuildGroupedFolds(groups))
            {
                const auto & f = fold.outer;
                const auto result = PredictGeometryStress(blocks,blocks,f.training,f.test,classes,jobs);
                for (std::size_t q = 0; q < f.test.size(); ++q)
                {
                    const auto i = f.test[q];
                    const auto & sample = cohort.data.samples[i];
                    const auto s = sample.source_index;
                    const auto truth = ClassIndex(classes,sample.element);
                    if (!truth) continue;
                    out << (count == 3 ? "CNO" : "CNOS") << ',' << groups[f.held_out_group].id << ',' << rep
                        << ',' << design << ",,0," << cohort.data.sources[s].model_key << ','
                        << sample.local_features.serial_id << ',' << Label(sample.element) << ',';
                    if (result.geometry[q].predicted_class) out << Label(classes[*result.geometry[q].predicted_class]);
                    out << ',';
                    if (result.integrated[q].predicted_class) out << Label(classes[*result.integrated[q].predicted_class]);
                    out << ',' << EligibleFeatures(blocks.geometry,i) << ',' << EligibleFeatures(blocks.ForMask(2),i) << ',';
                    const auto neighbors = result.fold.geometry_neighbors.empty()
                        ? std::span<const KnnNeighbor>{} : std::span(result.fold.geometry_neighbors[q].rows);
                    if (neighbors.size() >= kStressGeometry.k)
                    {
                        std::array<int,4> votes{};
                        for (const auto & n : neighbors.first(kStressGeometry.k)) ++votes[n.label];
                        std::ranges::sort(votes,std::greater{});
                        out << votes[0]-votes[1] << ',' << kStressGeometry.k << ',';
                        Value(out,result.adjusted_margin[q]);
                        out << ',' << std::ranges::any_of(neighbors.first(std::min(neighbors.size(),kStressSignal.kg)),
                            [&](const auto & n) {return n.label == *truth;});
                    }
                    else out << ",,,";
                    out << '\n';
                }
            }
        }
    }
}

void StudyReliabilityQueries(const fs::path & input, const fs::path & output, int jobs,
    const fs::path & ledger = {}, const fs::path & previous = {})
{
    auto out = Output(output / "geometry_reliability_queries.csv");
    out << "task,group,representation,design,seed,sigma,map_family,serial,element,G1,GS,geometry_eligible,"
        "signal_eligible,raw_vote_gap,raw_vote_k,adjusted_margin,true_class_candidate\n";
    if (!ledger.empty())
    {
        const auto cohort = LoadTransferCohort(input,ledger,output/"clean-audit",true);
        CheckFrozenTraining(ReadFrozenPolicy(previous),cohort);
        WriteReliabilityQueries(cohort,out,"clean",jobs);
    }
    else
    {
        std::map<std::string,SimulationCohort> cohorts;
        const auto config = ReadFrozenPolicy(input/"signal_simulation_manifest.json");
        const bool matched = config.at("contract").as_string() == "matched-fit-signal-v1";
        LoadSimulation(input,cohorts,true,matched ? "" : "M1");
        for (auto & [name, data] : cohorts)
            WriteReliabilityQueries(BuildObservedReplayCohort(std::move(data),output/name),out,name,jobs);
    }
}

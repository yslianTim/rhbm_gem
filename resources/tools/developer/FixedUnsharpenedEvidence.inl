using FixedAtomIdentity = std::tuple<Element, std::string, int, std::string, std::string,
    std::array<double, 3>>;

auto FixedAtoms(const ModelObject & model, bool selected)
{
    std::map<int, FixedAtomIdentity> atoms;
    std::set<const AtomObject *> output;
    if (selected)
        for (const auto * atom : model.GetSelectedAtoms()) output.insert(atom);
    for (const auto & atom : model.GetAtomList())
    {
        if (atom->GetElement() == Element::HYDROGEN || (selected && !output.contains(atom.get()))) continue;
        if (!atoms.emplace(atom->GetSerialID(), FixedAtomIdentity{atom->GetElement(), atom->GetChainID(),
                atom->GetSequenceID(), atom->GetComponentID(), atom->GetAtomID(), atom->GetPosition()}).second)
            throw std::invalid_argument("Nonunique deposited atom serial");
    }
    return atoms;
}

auto FixedJointChecks(const JointAnalysisResult & result)
{
    json::array checks;
    for (const auto & check : result.evidence)
        if (check.status == JointCheckStatus::Failed || check.status == JointCheckStatus::Unavailable)
            checks.push_back(json::object{{"stage","JointStage"},{"check",check.name},{"reason",check.reason},
                {"status",check.status == JointCheckStatus::Failed ? "Failed" : "Unavailable"}});
    return checks;
}

void CheckFixedJoint(const json::object & row, const json::object & plan, const ModelObject & deposited,
    const ModelObject & fitted, const JointAnalysisResult & joint)
{
    const auto & m = joint.metadata;
    const auto & normalization = m.map_normalization;
    const auto & solver = m.solver;
    if (fitted.GetPdbID() != deposited.GetPdbID() || fitted.GetEmdID() != deposited.GetEmdID() ||
        fitted.GetResolution() != deposited.GetResolution() ||
        fitted.GetResolutionMethod() != deposited.GetResolutionMethod() ||
        m.model_sha256 != json::value_to<std::string>(row.at("model_sha256")) ||
        m.map_sha256 != json::value_to<std::string>(row.at("map_sha256")) || m.simulation || !normalization ||
        !normalization->requested || !normalization->applied || !std::isfinite(normalization->divisor) ||
        !(normalization->divisor > 0.) || !solver ||
        solver->contract_version != JointSolverProvenanceContractVersion || solver->sparse_backend != "EIGEN" ||
        solver->search_method != "gauss-seidel-bcd" || solver->bcd_policy_version != BcdPolicyContractVersion ||
        solver->bcd_core_atoms != 12 || solver->bcd_maximum_sweeps != 300 ||
        solver->bcd_order != "forward" || solver->bcd_local_search != BcdBoundedLocalSearchName || !m.software ||
        m.software->configuration_sha256.empty() || m.software->source_sha256.empty())
        throw std::invalid_argument("Joint Model/Map identity, production configuration or normalization disagrees");
    if (m.grid_size != json::value_to<std::array<int,3>>(row.at("grid_dimensions")) ||
        m.grid_spacing != json::value_to<std::array<double,3>>(row.at("voxel_spacing_angstrom")) ||
        m.origin != json::value_to<std::array<double,3>>(row.at("origin_header_angstrom")))
        throw std::invalid_argument("Joint and locked MRC grid provenance disagree");
    const auto full = FixedAtoms(deposited, false);
    const auto selected = FixedAtoms(deposited, true);
    if (FixedAtoms(fitted, false) != full || FixedAtoms(fitted, true) != selected)
        throw std::invalid_argument("Joint deposited contributor scope or selected Output identities disagree");
    if (!joint.selection_domain && !IsQualifiedJointAnalysisResult(joint)) return;
    if (joint.parameterization_contract != JointBufferExpansionParameterizationContract ||
        !joint.selection_domain || !joint.selection_domain->IsValid(joint.atom_ids.size()) ||
        joint.selection_domain->contributor_policy != BufferExpansionContributorPolicy)
        throw std::invalid_argument("Joint selection or Buffer Expansion contract disagrees");
    const auto & domain = *joint.selection_domain;
    std::set<std::string> output_serials, all_serials;
    for (const auto index : domain.output_indices) output_serials.insert(joint.atom_ids.at(index));
    for (const auto & [serial, atom] : full) all_serials.insert(std::to_string(serial));
    if (output_serials.size() != selected.size() || !std::ranges::all_of(selected, [&](const auto & item) {
            return output_serials.contains(std::to_string(item.first)); }) ||
        !std::ranges::all_of(joint.atom_ids, [&](const auto & id) { return all_serials.contains(id); }))
        throw std::invalid_argument("Joint Output or contributor identities disagree");
    if (!IsQualifiedJointAnalysisResult(joint)) return;
    const auto & reconstruction = joint.contributor_reconstruction;
    if (!reconstruction || reconstruction->joint_run_id.empty() ||
        reconstruction->contract != ContributorReconstructionContractVersion ||
        reconstruction->donor_policy != ContributorReconstructionDonorPolicy)
        throw std::invalid_argument("Joint Contributor Reconstruction provenance disagrees");
    if (const auto * expected = plan.if_contains("joint_run"); expected &&
        !expected->is_null() && reconstruction->joint_run_id != expected->as_string())
        throw std::invalid_argument("Unexpected Joint run identity");
    for (const std::string_view required : {"global-width-calibration", "endpoint-verification", "independent-replay"})
        if (std::ranges::none_of(joint.evidence,[&](const auto & check) {
            return check.name == required && check.status == JointCheckStatus::Passed;
        })) throw std::invalid_argument("Missing qualified Joint evidence: " + std::string(required));
    for (const auto * atom : fitted.GetSelectedAtoms())
    {
        if (atom->GetElement() == Element::HYDROGEN) continue;
        const auto view = AtomLocalPotentialView::For(*atom);
        if (!view.IsAvailable()) throw std::invalid_argument("Missing qualified Output estimate");
        const auto & stage = view.GetJointStageEstimate();
        if (stage.source.method != EstimateMethod::JointComponents || stage.source.role != FittingRole::OutputTarget ||
            stage.source.run_id != reconstruction->joint_run_id || stage.convergence != JointCheckStatus::Passed ||
            !stage.point)
            throw std::invalid_argument("Output estimate does not identify the accepted Joint run");
        if (const auto & peeling = view.GetPostFitPeeling(); peeling &&
            (peeling->mode != PostFitPeelingContract || peeling->source.run_id != reconstruction->joint_run_id))
            throw std::invalid_argument("Original-grid peeling provenance disagrees");
    }
}

auto FixedFeatureRow(const std::optional<FeatureVector> & row, std::size_t count)
{
    return row ? json::value_from(std::span(*row).first(count)) : json::value{};
}

void PrepareFixedEvidence(const fs::path & manifest, const fs::path & plan_path, const fs::path & output)
{
    std::ifstream manifest_stream(manifest), plan_stream(plan_path);
    const auto catalog = json::parse(manifest_stream).as_object();
    const auto plan = json::parse(plan_stream).as_object();
    const auto manifest_sha = FileSha256(manifest);
    if (manifest_sha != plan.at("dataset_manifest_sha256").as_string())
        throw std::invalid_argument("Joint plan does not match the locked dataset");
    json::array ledger;
    auto availability = Output(output / "fixed_unsharpened_feature_coverage.csv");
    availability << "source,task,full_targets,geometry_available,Y2_available,Y5_available\n";
    auto statistics = Output(output / "fixed_unsharpened_run_local_statistics.csv");
    statistics << "source,run,accepted_output,accepted_buffer,fixed_halo,lower_bound,upper_bound,median_A,median_tau,median_M\n";
    auto timings = Output(output / "fixed_unsharpened_evidence_timings.csv");
    timings << "source,input_loading_seconds,joint_qualification_seconds,run_local_statistics_seconds,"
        "feature_extraction_and_output_seconds,total_seconds\n";
    for (const auto & source : catalog.at("sources").as_array())
    {
        const auto start = Clock::now();
        const auto & row = source.as_object();
        const auto pdb = json::value_to<std::string>(row.at("source_id"));
        if (row.at("admission_status").as_string() != "in-scope")
            throw std::invalid_argument("Cannot prepare an unadmitted fixed source: " + pdb);
        if (FileSha256(json::value_to<std::string>(row.at("map_path"))) != row.at("map_sha256").as_string())
            throw std::invalid_argument("Changed fixed Map: " + pdb);
        const auto deposited = ReadFixedSourceModel(row);
        const auto atoms = FixedAtoms(*deposited, true);
        const auto & joint_plan = plan.at("sources").as_object().at(pdb).as_object();
        json::object evidence{{"source",pdb},{"role",row.at("source_role")},{"selected_chains",row.at("selected_chains")},
            {"full_targets",row.at("target_inventory").as_object().at("CNOS")},
            {"selected_non_hydrogen",atoms.size()},{"contributor_model_non_hydrogen",FixedAtoms(*deposited, false).size()},
            {"disposition",joint_plan.at("disposition")},{"qualification","Unavailable"}};
        JointSignalRun run;
        const auto qualification_start = Clock::now();
        if (const auto * database = joint_plan.if_contains("database"); database &&
            fs::is_regular_file(json::value_to<std::string>(*database)))
        {
            DataRepository repository(json::value_to<std::string>(*database), DataRepository::Access::ReadOnly);
            const auto fitted = repository.LoadModel(json::value_to<std::string>(joint_plan.at("key")));
            if (fitted)
            {
                const auto & joint = fitted->GetAnalysisView().GetJointResult();
                if (joint)
                {
                    CheckFixedJoint(row, joint_plan, *deposited, *fitted, *joint);
                    evidence["failed_checks"] = FixedJointChecks(*joint);
                    evidence["qualification"] = IsQualifiedJointAnalysisResult(*joint) ? "Passed" : "Failed";
                    evidence["normalization_divisor"] = joint->metadata.map_normalization->divisor;
                    evidence["source_build_sha256"] = joint->metadata.software->build_sha256;
                    evidence["source_config_sha256"] = joint->metadata.software->configuration_sha256;
                    run = ExtractJointSignal(*joint);
                    if (IsQualifiedJointAnalysisResult(*joint) && !run.complete)
                        throw std::invalid_argument("Incomplete accepted contributor statistics for " + pdb);
                }
            }
        }
        if (!run.complete)
        {
            evidence["availability_reason"] = "No qualified Joint fit for the locked source";
            run.points.clear();
        }
        const auto statistics_start = Clock::now();
        const auto param = ExtractJointParameterScale(run);
        const auto response = ExtractJointResponseScale(run);
        using Boundary = rhbm_gem::core::joint_component::WidthBoundaryStatus;
        std::size_t accepted_output{}, lower{}, upper{};
        for (const auto & [serial, point] : run.points)
        {
            accepted_output += point.role == FittingRole::OutputTarget;
            lower += point.boundary == Boundary::LowerBound;
            upper += point.boundary == Boundary::UpperBound;
        }
        const auto feature_start = Clock::now();
        statistics << pdb << ',' << run.run_id << ',' << accepted_output << ',' << run.points.size() - accepted_output
            << ',' << run.fixed_halos << ',' << lower << ',' << upper << ',';
        Value(statistics, param.amplitude); statistics << ',';
        Value(statistics, run.median); statistics << ',';
        Value(statistics, response.integrated_magnitude); statistics << '\n';
        evidence["joint_run"] = run.run_id;
        evidence["accepted_output"] = accepted_output;
        evidence["accepted_buffer"] = run.points.size() - accepted_output;
        evidence["fixed_halo"] = run.fixed_halos;
        evidence["width_bound"] = lower + upper;
        evidence["qualification_seconds"] = std::chrono::duration<double>(Clock::now() - start).count();
        const auto geometry = ComputeGeometry(CaptureGeometry(*deposited));
        const auto feature_path = output / (pdb + ".jsonl");
        auto features = Output(feature_path);
        std::array<std::array<std::size_t, 4>, 2> counts{};
        for (const auto & [serial, atom] : atoms)
        {
            const auto element = std::get<0>(atom);
            const auto label = ClassIndex(kStudyElements, element);
            if (!label) continue;
            std::optional<FeatureVector> f1;
            if (const auto it = geometry.find(serial); it != geometry.end())
            {
                const auto & g = it->second.geometry;
                if (std::isfinite(g.sum) && std::isfinite(g.distance)) f1 = FeatureVector{g.sum,g.distance};
            }
            const auto record = ExtractDerivedSignal(run, serial);
            if (record.point && record.point->role != FittingRole::OutputTarget)
                throw std::invalid_argument("Signal for a fixed Output has an unexpected contributor role");
            const auto relative = RelativeJointParameters(run, param, record);
            const auto it = response.responses.find(serial);
            const auto bounded = it == response.responses.end() ? BoundedJointResponse{} : it->second;
            const auto response_relative = RelativeIntegratedMagnitude(bounded, response);
            const bool y2 = relative.amplitude.value && relative.width.value && relative.charge.value;
            const bool y5 = response_relative.value && relative.width.value && bounded.integral_fraction.value;
            for (const auto task : {0u, 1u})
                if (task == 0 || *label < 3)
                {
                    ++counts[task][0]; counts[task][1] += f1.has_value();
                    counts[task][2] += y2; counts[task][3] += y5;
                }
            features << json::serialize(json::array{serial, static_cast<int>(element), FixedFeatureRow(f1, 2),
                json::value_from(relative.amplitude.value), json::value_from(relative.width.value),
                json::value_from(relative.charge.value), json::value_from(bounded.integral_fraction.value),
                json::value_from(response_relative.value)}) << '\n';
        }
        features.close();
        if (counts[0][0] != evidence.at("full_targets").to_number<std::size_t>())
            throw std::invalid_argument("Feature inventory disagrees with source lock: " + pdb);
        for (const auto task : {0u,1u})
        {
            availability << pdb << ',' << (task == 0 ? "CNOS" : "CNO");
            for (const auto count : counts[task]) availability << ',' << count;
            availability << '\n';
        }
        evidence["geometry_available"] = counts[0][1];
        evidence["Y2_available"] = counts[0][2];
        evidence["Y5_available"] = counts[0][3];
        evidence["features_sha256"] = FileSha256(feature_path);
        const auto end = Clock::now();
        evidence["total_seconds"] = std::chrono::duration<double>(end - start).count();
        timings << pdb << ',' << std::chrono::duration<double>(qualification_start - start).count() << ','
            << std::chrono::duration<double>(statistics_start - qualification_start).count() << ','
            << std::chrono::duration<double>(feature_start - statistics_start).count() << ','
            << std::chrono::duration<double>(end - feature_start).count() << ','
            << std::chrono::duration<double>(end - start).count() << '\n';
        ledger.push_back(std::move(evidence));
        std::cout << pdb << " fixed evidence prepared\n" << std::flush;
    }
    Output(output / "fixed_unsharpened_joint_inventory.json") << json::serialize(json::object{
        {"dataset_manifest_sha256",manifest_sha},{"target_inventory_sha256",catalog.at("target_inventory_sha256")},
        {"feature_contract","F1/Y2/Y5-fixed-v1"},{"joint_plan_sha256",FileSha256(plan_path)},
        {"sources",std::move(ledger)}}) << '\n';
}

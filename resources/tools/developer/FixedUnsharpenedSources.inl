auto ReadFixedSourceModel(const json::object & row)
{
    const auto path = fs::path(json::value_to<std::string>(row.at("model_path")));
    const auto pdb = json::value_to<std::string>(row.at("source_id"));
    if (FileSha256(path) != row.at("model_sha256").as_string())
        throw std::invalid_argument("Changed fixed Model: " + pdb);
    auto model = ReadModel(path);
    const auto chains = json::value_to<std::set<std::string>>(row.at("selected_chains"));
    model->SelectAtoms([&](const AtomObject & atom) {
        return atom.GetElement() != Element::HYDROGEN && chains.contains(atom.GetChainID());
    });
    std::set<std::string> found;
    std::set<int> serials;
    for (const auto * atom : model->GetSelectedAtoms())
    {
        found.insert(atom->GetChainID());
        if (!serials.insert(atom->GetSerialID()).second)
            throw std::invalid_argument("Duplicate fixed atom serial: " + pdb);
    }
    if (found != chains || chains.empty() || model->GetPdbID() != pdb ||
        model->GetEmdID() != row.at("emdb_accession").as_string() ||
        model->GetResolution() != row.at("resolution_angstrom").to_number<double>() ||
        model->GetResolutionMethod() != row.at("resolution_method").as_string() ||
        !(model->GetResolution() > 0. && model->GetResolution() < 2.))
        throw std::invalid_argument("Fixed deposited Model, resolution or chain scope disagrees: " + pdb);
    return model;
}

auto FixedTargetStratum(const ModelObject & model, const AtomObject & atom)
{
    if (atom.GetComponentID() == "HOH") return "water";
    const auto * entry = model.FindChemicalComponentEntry(atom.GetComponentKey());
    const auto type = entry ? entry->GetComponentType() : "";
    return type.find("peptide linking") != std::string::npos ? "polymer" : "ligand-or-other";
}

void WriteFixedTargets(const fs::path & manifest, const fs::path & output)
{
    std::ifstream input(manifest);
    const auto catalog = json::parse(input).as_object();
    auto inventory = Output(output / "fixed_unsharpened_target_inventory.csv");
    inventory << "source,serial,element,chain,sequence,residue,atom,alternate,stratum\n";
    for (const auto & item : catalog.at("sources").as_array())
    {
        const auto & row = item.as_object();
        if (row.at("admission_status").as_string() != "in-scope") continue;
        const auto model = ReadFixedSourceModel(row);
        const auto selected = model->GetSelectedAtoms();
        auto ordered = std::vector(selected.begin(), selected.end());
        std::ranges::sort(ordered, {}, &AtomObject::GetSerialID);
        for (const auto * atom : ordered)
            inventory << model->GetPdbID() << ',' << atom->GetSerialID() << ',' << Label(atom->GetElement())
                << ',' << atom->GetChainID() << ',' << atom->GetSequenceID() << ','
                << atom->GetComponentID() << ',' << atom->GetAtomID() << ',' << atom->GetIndicator()
                << ',' << FixedTargetStratum(*model, *atom) << '\n';
    }
}

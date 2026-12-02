#!/usr/bin/env python3
"""Inventory candidate site diversity without constructing a fitted training dataset."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import shlex

from classification_apoferritin_cohort import digest, write_json
from classification_element_audit import STANDARD, environment, load_metadata, map_sites
from classification_geometry_baseline import read
from classification_geometry_stress_summary import rows, write


CANDIDATES = {
    "6CVM": ("D2", "Bartesaghi et al. EMD-7770 PETG-bound reconstruction",
             "https://www.rcsb.org/experimental/6CVM"),
    "8F7K": ("D7", "Chuah et al. EMD-28906 ZYA-bound reconstruction",
             "https://www.nature.com/articles/s42003-023-05123-3"),
    "5K12": ("D3", "Merk et al. EMD-8194 bovine glutamate dehydrogenase acquisition",
             "https://www.rcsb.org/experimental/5K12"),
}


def model_only(path, ledger):
    selected = {row["serial"]: row for row in ledger}
    columns, result = [], {}
    with path.open() as stream:
        for line in stream:
            if line.startswith("_atom_site."):
                columns.append(line.split()[0].split(".",1)[1])
            elif columns and line.startswith("#"):
                break
            elif columns:
                fields = shlex.split(line)
                atom = dict(zip(columns,fields,strict=True))
                serial = atom["id"]
                if serial not in selected:
                    continue
                scope = selected[serial]
                element, chain, residue, name = (atom[k] for k in
                    ("type_symbol","label_asym_id","label_comp_id","label_atom_id"))
                if element != scope["element"] or chain != scope["chain"]:
                    raise ValueError(f"Deposited identity disagrees with the saved model-only inventory for atom {serial}")
                position = atom["label_seq_id"]
                kind = "peptide linking" if scope["category"] == "protein-polymer" else None
                result[serial] = (element, environment(element,residue,name,kind), chain,
                                  int(position) if position.isdecimal() else 0, residue,name)
    if result.keys() != selected.keys():
        raise ValueError("Model-only chemical inventory does not reconcile with the evaluated model")
    return result


def chemistry(source, metadata, site_for, derived):
    counts, sites, accepted, bound = Counter(), defaultdict(set), Counter(), Counter()
    for serial, (element, kind, chain, pos, residue, atom) in metadata.items():
        key = element, kind
        counts[key] += 1
        site = site_for(serial, chain, pos, residue, atom, kind)
        if site:
            sites[key].add(site)
        fit = derived.get(serial)
        if fit and fit["joint_qualified"] == "1" and fit["tau"]:
            accepted[key] += 1
            bound[key] += fit["width_boundary"] in {"lower","upper"}
    return [dict(source=source, element=e, environment=k, observations=n,
                 unique_polymer_sites=len(sites[e,k]), qualified_points=accepted[e,k], width_bound_points=bound[e,k])
            for (e,k), n in sorted(counts.items())]


def audit(previous, transfer, output):
    apf = transfer / "source-audit"
    apf_sources = read(apf / "apoferritin_training_manifest.json")["sources"]
    historic = (transfer / "external-validation", previous / "external-validation/v3")
    apf_data, chains = load_metadata(apf / "classification_dataset_manifest.json", "D-APF")
    site_map = map_sites(apf_data, chains)
    clean_fit = {(row["source"],row["serial"]): row for row in rows(previous /
        "observed-signal/apoferritin/training-audit/derived_signal_features.csv")}
    apf_chemistry = chemistry("TD0", apf_data, lambda serial,*_: site_map.get(serial), clean_fit)
    candidate_rows, candidate_chemistry = [], []
    for parent in historic:
        catalog = read(parent / "non_apoferritin_validation_manifest.json")
        dataset = parent / "classification_dataset_manifest.json"
        metadata, _ = load_metadata(dataset, "external")
        by_map = {row["map_family"]: row["model_key"] for row in read(dataset)["sources"]}
        audit = (parent / ("results" if parent.name == "v3" else "results-final") / "external-audit")
        for base in catalog["sources"]:
            pdb = base["pdb"]
            if pdb not in CANDIDATES:
                continue
            model = Path(catalog["data_directory"]) / base["model"]
            volume = Path(catalog["data_directory"]) / base["map"]
            if (digest(model), digest(volume)) != (base["model_sha256"], base["map_sha256"]):
                raise ValueError(f"Changed candidate source pair for {pdb}")
            joint = base.get("joint") or {}
            map_family = base["emdb"].lower()
            key = by_map.get(map_family, pdb.lower())
            atoms = {serial: row for (tag,serial), row in metadata.items() if tag == key}
            if not atoms:
                atoms = model_only(model, [row for row in rows(audit / "external_model_only_targets.csv") if row["source"] == key])
            fits = {row["serial"]: row for row in rows(audit / "derived_signal_features.csv") if row["source"] == key and row["run"]}
            if fits and (not joint or any(row["run"] != joint["joint_run"] for row in fits.values())):
                raise ValueError(f"Changed candidate Joint identity for {pdb}")
            # These selected scopes contain one polymer sequence per accession.
            # Label sequence sites identify instances within an accession only.
            stats = chemistry(pdb, atoms, lambda serial, chain, pos, residue, name, kind:
                (pos,residue,name) if pos > 0 and residue in STANDARD and kind != "ligand-or-other" else None, fits)
            candidate_chemistry.extend(stats)
            total = sum(row["observations"] for row in stats)
            symmetry, experimental_parent, provenance = CANDIDATES[pdb]
            candidate_rows.append(dict(pdb=pdb, emdb=base["emdb"], family=base["family"],
                parent=experimental_parent, symmetry=symmetry, provenance=provenance,
                resolution_angstrom=base["resolution_angstrom"], resolution_method=base["resolution_method"],
                voxel_spacing_angstrom=base["voxel_spacing_angstrom"], chains=base["chains"],
                map_processing="local unsharpened representation (prior provenance)" if "unsharpened" in base["map"]
                    else "original deposited primary map",
                model_sha256=base["model_sha256"], map_sha256=base["map_sha256"],
                joint_run=joint.get("joint_run"), qualification=joint.get("joint_runtime_status","Unavailable"),
                previous_failure=base.get("run_unavailable_reason"), target=total,
                water_fraction=sum(r["observations"] for r in stats if r["environment"] == "water")/total,
                ligand_other_fraction=sum(r["observations"] for r in stats if r["environment"] == "ligand-or-other")/total,
                N_sites=sum(r["unique_polymer_sites"] for r in stats if r["element"] == "N"),
                S_sites=sum(r["unique_polymer_sites"] for r in stats if r["element"] == "S"),
                current_role="V-Known", proposed_role="candidate-only / not used for fitting",
                selection_rationale="independent reconstruction and represented chemical environments; source quality audited separately"))
    if {x["pdb"] for x in candidate_rows} != set(CANDIDATES):
        raise ValueError("Candidate registry incomplete")
    out = output
    out.mkdir(parents=True, exist_ok=True)
    authorization = dict(authorized_domain="TD0", expanded_training_authorized=False,
                         TD1="Deferred — Authorization Required", external_sources_used_for_fitting=[])
    write_json(out / "training_domain_authorization.json", authorization)
    write(out / "training_domain_chemical_diversity.csv", apf_chemistry + candidate_chemistry)
    write(out / "training_domain_site_support.csv", [
        {k: r[k] for k in ("source","element","environment","observations","unique_polymer_sites")}
        for r in apf_chemistry+candidate_chemistry])
    write(out / "training_domain_role_transitions.csv", [
        dict(source=x["pdb"], old=x["current_role"], proposed=x["proposed_role"], effective=x["current_role"])
        for x in candidate_rows])
    write_json(out / "candidate_training_domain_manifest.json", dict(authorization=authorization,
        TD0=[{k: r[k] for k in ("pdb","emdb","parent","chains","model_sha256","map_sha256")} for r in apf_sources],
        proposed_TD1=["6CVM","8F7K"], candidates=candidate_rows,
        site_scope="homologous TD0 sites; accession-specific unique polymer sites for each candidate",
        matched_design={"comparisons":["TD0-full","TD1-matched","TD1-full"],
            "matching_priority":["per-class support","total eligible rows","independent family representation"],
            "sampling":"training fold only; no resampling with replacement; prefer two additional families",
            "seeds":[20261201,20261202,20261203],
            "external_design":"same untouched evaluation families for all training domains"}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("identifiability", type=Path)
    parser.add_argument("transfer", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    audit(args.identifiability,args.transfer,args.output)

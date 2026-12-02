#!/usr/bin/env python3
"""Close the P5J baseline from freshly audited inputs and pinned local evidence."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import sqlite3

from classification_apoferritin_cohort import digest, inspect_run, write_json


def read(path):
    return json.loads(path.read_text())


def selected(database, key):
    with sqlite3.connect(f"{database.resolve().as_uri()}?mode=ro", uri=True) as connection:
        return connection.execute(
            """SELECT serial_id, chain_id, element, component_id, atom_id, sequence_id, indicator,
                      occupancy, temperature, structure, is_special_atom
               FROM model_atom WHERE key_tag=? AND is_selected=1 AND element<>1 ORDER BY serial_id""",
            (key,),
        ).fetchall()


def verify_replay(entry, evidence, original, input_cif, map_path, clean_entry):
    database, key = Path(entry["database"]), entry["model_key"]
    for name in ("model_sha256", "map_sha256"):
        if evidence[name] != entry[name]:
            raise ValueError(f"Replay {key} changed {name}")
    if (evidence["key"] != key or original["model_sha256"] != evidence["original_model_sha256"]
            or original["map_sha256"] != evidence["map_sha256"]
            or original["chains"] != evidence["selected_chains"]
            or original["parent"] != entry["validation_group"]
            or original["emdb"].lower() != entry["map_family"]
            or digest(input_cif) != entry["model_sha256"]
            or digest(map_path) != entry["map_sha256"]):
        raise ValueError(f"Replay provenance disagrees for {key}")
    joint = inspect_run(database, key, dict(original, model_sha256=entry["model_sha256"]))
    if "run" in evidence and evidence["run"] != joint["joint_run"]:
        raise ValueError(f"Replay Joint identity changed for {key}")
    if selected(Path(clean_entry["database"]), clean_entry["model_key"]) != selected(database, key):
        raise ValueError(f"Selected atom identities or metadata changed for {key}")
    return dict(entry, joint_run=joint["joint_run"], qualification=joint["joint_runtime_status"],
                targets=joint["selected_elements"], replay=evidence, model=str(input_cif),
                existing_failed_checks=joint["failed_checks"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_directory", type=Path)
    parser.add_argument("output", type=Path, help="Directory containing the fresh apoferritin audit and replay logs")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[3]
    local = root / "local"
    previous = local / "classification-element-identifiability"
    transfer = local / "classification-apoferritin-transfer"
    pilot = local / "classification-cross-domain-validation/geometry-degraded/real-pilot"
    sim = local / "classification-conditional-validation/physical-identifiability"
    catalog = root / "docs/developer/classification-apoferritin-transfer"
    pinned = {
        root / "apoferritin_identifiability_frozen_policy_manifest.json":
            "e778909bf19125dfa70dc40c97dcad0603b7036509d044d80683303224fa7e67",
        catalog / "new_independent_protein_validation_manifest.json":
            "383f9218da31e4ebb6383b0798f7ebbe11ebdd8a634c56d05be627ff37d3e134",
    }
    for file, expected in pinned.items():
        actual = digest(file)
        if actual != expected:
            raise ValueError(f"{file}: expected {expected}, found {actual}")
    policy = read(next(iter(pinned)))
    sources = read(args.output / "apoferritin/apoferritin_training_manifest.json")["sources"]
    clean = {row["map_family"]: row for row in read(
        args.output / "apoferritin/classification_dataset_manifest.json")["sources"]}
    by_map = {row["emdb"].lower(): row for row in sources}
    frozen = {row["map_family"]: row for row in policy["training_sources"]}
    counts, groups = Counter(), Counter()
    if len(sources) != 8 or set(clean) != set(by_map) or set(clean) != set(frozen):
        raise ValueError("Training source inventory changed")
    for family, row in by_map.items():
        joint, pin = row["joint"], frozen[family]
        if (row["admission"] != "in-scope" or joint["joint_runtime_status"] != "passed"
                or row["parent"] != pin["experimental_parent"] or joint["joint_run"] != pin["joint_run"]
                or any(row[key] != pin[key] for key in ("model_sha256", "map_sha256"))):
            raise ValueError(f"Unqualified or changed TD0 source {family}")
        counts.update(joint["selected_elements"])
        groups[row["parent"]] += sum(joint["selected_elements"].values())
    if (counts != dict(C=7094, N=1987, O=3297, S=48)
            or groups != {"APF-G1": 7909, "APF-G2": 1519, "APF-G3": 1482, "APF-G4": 1516}):
        raise ValueError("TD0 target counts changed")

    reference = transfer / "robust-scaling/reference"
    historical = read(reference / "feature_scaling_reference_manifest.json")
    replays = []
    for replay in historical["perturbations"]:
        entry = next(row for row in historical["sources"] if row["model_key"] == replay["key"])
        family = entry["map_family"]
        if replay["sigma"] != 0.025 or replay["seed"] != 20261201:
            raise ValueError(f"Unexpected historical replay condition for {family}")
        base = by_map[family]
        cif = (pilot / f"s20261201-sigma0.025/{base['pdb'].lower()}_unsharpened.cif"
               if base["pdb"] == "6Z6U" else reference / (base["pdb"].lower() + ".cif"))
        replays.append(verify_replay(entry, replay, base, cif, args.data_directory / base["map"], clean[family]))
    if sum(sum(row["targets"].values()) for row in replays) != 6074:
        raise ValueError("Historical four-parent pairing changed")
    for line in (pilot / "geometry_degraded_run_evidence.jsonl").read_text().splitlines():
        replay = json.loads(line)
        sigma = replay["sigma"]
        if sigma not in (0.05, 0.1) or replay["seed"] != 20261201:
            continue
        folder = pilot / f"s20261201-sigma{sigma:g}"
        entry, = read(folder / "classification_dataset_manifest.json")["sources"]
        base = by_map[entry["map_family"]]
        entry["validation_group"] = base["parent"]
        cif = folder / (replay["source"] + ".cif")
        replays.append(verify_replay(entry, replay, base, cif, args.data_directory / base["map"], clean[entry["map_family"]]))
    write_json(args.output / "coordinate_replay_inventory.json", dict(sources=replays))

    truth_path = sim / "signal_simulation_truth.csv"
    with truth_path.open(newline="") as stream:
        truth = Counter(row["condition"] for row in csv.DictReader(stream))
    if len(truth) != 20 or set(truth.values()) != {384}:
        raise ValueError("Unexpected physical simulation truth inventory")
    known = [dict(row, cohort="V-Known")
             for file in (catalog / "non_apoferritin_validation_manifest.json", tuple(pinned)[1])
             for row in read(file)["sources"]]
    if len(known) != 16 or len({row["pdb"] for row in known}) != 16:
        raise ValueError("Unexpected V-Known inventory")
    write_json(args.output / "geometry_reliability_source_registry.json", dict(TD0=sources, V_Known=known))
    write_json(args.output / "research_baseline_manifest.json", {
        "historical_manifests": {str(path.relative_to(root)): sha for path, sha in pinned.items()},
        "prior_v1_manifest_sha256": digest(root / "apoferritin_frozen_policy_manifest.json"),
        "TD0_elements": counts, "TD0_parents": groups, "CNO": sum(counts.values()) - counts["S"],
        "CNOS": sum(counts.values()), "paired_CNOS": 6074,
        "simulation_conditions": truth, "simulation_contract": read(sim / "signal_simulation_manifest.json")["contract"],
        "simulation_truth_sha256": digest(truth_path), "known_sources": len(known),
        "verified_real_replays": len(replays), "initial_git_sha256": digest(args.output / "initial-git.txt"),
        "prior_regression_parity_table_sha256": digest(previous / "baseline-regression/pinned-mixed-parity.csv"),
    })


if __name__ == "__main__":
    main()

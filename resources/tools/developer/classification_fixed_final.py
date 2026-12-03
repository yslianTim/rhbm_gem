#!/usr/bin/env python3
"""Freeze B0 after its fixed-benchmark pass and verify the eligible baseline predictions."""

import argparse
import json
from pathlib import Path
import subprocess

from classification_apoferritin_cohort import digest
from classification_fixed_metrics import summarize


def frozen_state(dataset, evidence, baseline, gate, folds, predictions, revision):
    locked, joint, fitted, verdict, grouped = [json.loads(p.read_text()) for p in
                                                (dataset, evidence, baseline, gate, folds)]
    dataset_sha = digest(dataset)
    baseline_sha = digest(baseline)
    if (dataset_sha != joint["dataset_manifest_sha256"] or dataset_sha != fitted["dataset_manifest_sha256"] or
            digest(evidence) != fitted["joint_inventory_sha256"] or
            baseline_sha != grouped["baseline_manifest_sha256"] or
            dataset_sha != grouped["dataset_manifest_sha256"] or len(grouped["reconstruction"]) != 8 or
            len(grouped["experimental_parent"]) != 4):
        raise ValueError("Dataset, joint evidence, frozen state or fold manifest disagree")
    if not verdict["B0"]["joint_gate"] or fitted["B0"] != {"k": 3, "alpha": 0}:
        raise ValueError("Simplest pre-frozen Geometry policy has no verified pass")
    runs = {s["source"]: s["joint_run"] for s in joint["sources"]}
    sources = [{k: s[k] for k in ("source_id", "source_role", "model_sha256", "map_sha256", "selected_chains",
                 "target_inventory")} | {"joint_run": runs[s["source_id"]]} for s in locked["sources"]]
    return {
        "contract": "TD-U8-to-VD-U3-final-v1", "revision": revision,
        "selection_origin": "Fixed-benchmark-based policy selection",
        "selection_reason": "B0 is the simplest pre-frozen structure-assisted policy that passed both gates on all sources.",
        "policy": "B0", "training_domain": "TD-U8", "validation_domain": "VD-U3",
        "dataset_manifest_sha256": dataset_sha, "target_inventory_sha256": locked["target_inventory_sha256"],
        "baseline_manifest_sha256": baseline_sha, "joint_inventory_sha256": digest(evidence),
        "baseline_gate_sha256": digest(gate), "fold_manifest_sha256": digest(folds),
        "prefrozen_baseline_predictions_sha256": digest(predictions), "sources": sources,
        "representation": "F1", "scaler": fitted["scaler_contract"], "k": 3, "kg": 0,
        "alpha": 0, "signal_weight": 0, "peeling_weight": 0,
        "voting": "Uniform, empirical exact nearest neighbors",
        "candidate_policy": "Full eligible Geometry training population",
        "canonical_order": fitted["ordering"], "fallback": "B0 has a single Geometry branch",
        "validation_exposure": fitted["benchmark_exposure"], "acceptance": fitted["acceptance"],
        "geometry_fitted_states": {s["task"]: s["full_geometry"] for s in fitted["fitted_states"]},
    }


def verify_commit(path):
    repo = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
    relative = str(path.resolve().relative_to(repo))
    commit = subprocess.check_output(["git", "log", "-1", "--format=%H", "--", relative], text=True).strip()
    if not commit or subprocess.check_output(["git", "show", f"{commit}:{relative}"]) != path.read_bytes():
        raise ValueError(f"Missing committed final freeze for {relative}")
    return commit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("freeze", "evaluate"))
    parser.add_argument("dataset", type=Path)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("gate", type=Path)
    parser.add_argument("folds", type=Path)
    parser.add_argument("predictions", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--revision")
    parser.add_argument("--inventory", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    freeze = args.phase == "freeze"
    revision = args.revision if freeze else json.loads(args.manifest.read_text())["revision"]
    state = frozen_state(args.dataset, args.evidence, args.baseline, args.gate, args.folds,
                         args.predictions, revision)
    canonical = json.dumps(state, separators=(",", ":"), allow_nan=False) + "\n"
    if freeze:
        if not revision:
            parser.error("--revision is required before freezing")
        args.manifest.write_text(canonical)
        return
    if not args.output or not args.inventory:
        parser.error("--output and --inventory are required for evaluation")
    if canonical != args.manifest.read_text() or digest(args.inventory) != state["target_inventory_sha256"]:
        raise ValueError("Final policy, fitted values or target inventory changed")
    freeze_commit = verify_commit(args.manifest)
    name = "fixed_three_protein"
    summarize(args.predictions, args.inventory, args.output, name)
    path = args.output / f"{name}_acceptance_gate.json"
    verdict = json.loads(path.read_text())
    if verdict != json.loads(args.gate.read_text()):
        raise ValueError("Frozen baseline and final gate disagree")
    result = {"selected_policy": state["policy"], "freeze_commit": freeze_commit,
              "final_manifest_sha256": digest(args.manifest), "reuse": "Exact pre-frozen baseline predictions",
              "prediction_sha256": state["prefrozen_baseline_predictions_sha256"],
              "selected_policy_gate": verdict[state["policy"]], "comparison_policy_gates": verdict}
    path.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()

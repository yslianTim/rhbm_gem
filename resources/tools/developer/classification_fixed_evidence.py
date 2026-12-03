#!/usr/bin/env python3
"""Reconstruct exact VD-U3 policy evidence from the locked per-atom artifacts."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

from classification_apoferritin_cohort import digest
from classification_fixed_metrics import (BASELINES, CONTROLS, REQUIRED, IncompleteEvidence,
                                         fixed_evidence, read_inventory, write_rows)


TRAINING = ("8RQB", "7A6A", "6Z6U", "7A6B", "6Z9E", "6Z9F", "7KOD", "7VD8")
BRANCHES = ("geometry", "qualified-geometry", "signal-only", "integrated", "geometry-fallback",
            "unavailable", "integrity-failure")


def exact_json(value):
    if isinstance(value, Fraction):
        return str(value)
    raise TypeError(f"Cannot serialize {type(value).__name__}")


def write_exact(path, data):
    path.write_text(json.dumps(data, default=exact_json, indent=2, allow_nan=False) + "\n")


def read_json(path):
    return json.loads(path.read_text())


def add_inputs(parser):
    for name in ("dataset", "inventory", "joint", "baseline", "predictions"):
        parser.add_argument(name, type=Path)


def verified_inputs(dataset, inventory, joint, baseline, predictions):
    ledger, locked, fitted = (read_json(path) for path in (joint, dataset, baseline))
    hashes = {name: digest(path) for name, path in (
        ("dataset_manifest", dataset), ("target_inventory", inventory), ("joint_inventory", joint),
        ("baseline_manifest", baseline), ("prediction", predictions))}
    bindings = {f"{name}_sha256": value for name, value in hashes.items()}
    if (locked["contract"] != "fixed-unsharpened-v1"
            or ledger["feature_contract"] != "F1/Y2/Y5-fixed-v1"
            or fitted["contract"] != "TD-U8-to-VD-U3-fixed-baseline-v1"
            or locked["target_inventory_sha256"] != bindings["target_inventory_sha256"]
            or any(ledger[key] != bindings[key] for key in
                   ("dataset_manifest_sha256", "target_inventory_sha256"))
            or any(fitted[key] != bindings[key] for key in
                   ("dataset_manifest_sha256", "joint_inventory_sha256"))
            or fitted["sources"] != locked["sources"]):
        raise ValueError("Fixed dataset, inventory, Joint evidence and baseline bindings disagree")
    sources = locked["sources"]
    joint_sources = ledger["sources"]
    if ([row["source_id"] for row in sources] != [*TRAINING, *REQUIRED]
            or [row["source"] for row in joint_sources] != [*TRAINING, *REQUIRED]):
        raise IncompleteEvidence("Expected all eleven ordered fixed sources")
    targets = read_inventory(inventory)
    if set(targets) != set((*TRAINING, *REQUIRED)):
        raise IncompleteEvidence("Incomplete fixed target inventory")
    if (len({row["joint_run"] for row in joint_sources}) != len(sources)
            or any(not row["joint_run"] for row in joint_sources)):
        raise ValueError("Joint run identities must be present and unique")
    for source, run in zip(sources, joint_sources):
        source_id = source["source_id"]
        role = "training" if source_id in TRAINING else "validation"
        if (source["source_role"] != role or run["role"] != role
                or source["selected_chains"] != run["selected_chains"]
                or Counter(targets[source_id].values()) != source["target_inventory"]["elements"]
                or len(targets[source_id]) != run["full_targets"]
                or run["qualification"] != "Passed" or run["failed_checks"]
                or digest(joint.parent / f"{source_id}.jsonl") != run["features_sha256"]):
            raise ValueError(f"Invalid fixed target or Joint feature evidence for {source_id}")
    return bindings, locked, ledger, fitted


def frozen_definition(fitted_task, policy):
    for group in ("standalone", "integrated"):
        for state in fitted_task[group]:
            if state["name"] == policy:
                return state
    raise IncompleteEvidence(f"Missing fitted state for {fitted_task['task']}/{policy}")


def signal_profile(fitted_task, policy):
    if policy in ("B0", "B1", "B4-G", "B5-G"):
        return "F1", 0, []
    name = {"B4-I": "B4", "B5-I": "B5"}.get(policy, policy)
    state = frozen_definition(fitted_task, name)
    integrated = "matched_geometry" in state
    scaler = state["state"]["scaler"]
    columns = [column["index"] for column in scaler["columns"]
               if column["active"] and column["weight"] > 0
               and (not integrated or column["index"] >= 4)]
    return state["representation"], state.get("signal_weight", 1), columns


def collect_evidence(predictions, inventory, ledger, fitted):
    fit = {state["task"]: state for state in fitted["fitted_states"]}
    if len(fitted["fitted_states"]) != 2 or set(fit) != {"CNO", "CNOS"}:
        raise IncompleteEvidence("Missing CNO or CNOS fitted state")
    runs = {row["source"]: row for row in ledger["sources"]}
    profiles = {(task, policy): signal_profile(state, policy) for task, state in fit.items()
                for policy in (*BASELINES, *CONTROLS)}
    result = {}
    for task, source, policy, matrix, branches, score in fixed_evidence(predictions, inventory):
        representation, weight, columns = profiles[task, policy]
        run = runs[source]
        signal_count = branches["signal-only"] + branches["integrated"]
        if signal_count > run.get(f"{representation}_available", 0):
            raise ValueError(f"Signal predictions exceed qualified evidence for {task}/{source}/{policy}")
        result[task, source, policy] = {
            **score, "confusion": {t: {p or "Unavailable": matrix[t, p] for p in (*task, "")} for t in task},
            "branches": {name: branches[name] for name in BRANCHES},
            "signal_representation": representation, "signal_weight": weight, "signal_active_columns": columns,
            "joint_run": run["joint_run"], "joint_estimation_qualification": run["qualification"],
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    add_inputs(parser)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    hashes, locked, ledger, fitted = verified_inputs(
        args.dataset, args.inventory, args.joint, args.baseline, args.predictions)
    rows = collect_evidence(args.predictions, args.inventory, ledger, fitted)
    args.output.mkdir(parents=True, exist_ok=True)
    manifest = {"contract": "fixed-jce-baseline-evidence-v1", **hashes, "sources": locked["sources"],
                "joint_sources": [{k: row[k] for k in ("source", "joint_run", "qualification", "features_sha256")}
                                  for row in ledger["sources"]],
                "formal_candidates": BASELINES, "attribution_controls": CONTROLS}
    write_exact(args.output / "jce_priority_baseline_manifest.json", manifest)
    write_rows(args.output / "jce_priority_policy_evidence.csv", (
        dict(task=task, source=source, policy=policy, targets=row["targets"], predicted=row["predicted"],
             ba_exact=str(row["ba"]), accuracy_exact=str(row["accuracy"]), coverage_exact=str(row["coverage"]))
        for (task, source, policy), row in rows.items()))
    write_rows(args.output / "jce_priority_signal_participation.csv", (
        dict(task=task, source=source, policy=policy, **{key: row[key] for key in
             ("signal_representation", "signal_weight", "signal_active_columns", "joint_run",
              "joint_estimation_qualification", "targets", "predicted")},
             coverage_exact=str(row["coverage"]), **row["branches"])
        for (task, source, policy), row in rows.items()))


if __name__ == "__main__":
    main()

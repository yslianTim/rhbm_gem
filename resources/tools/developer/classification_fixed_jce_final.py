#!/usr/bin/env python3
"""Freeze and verify the selected policy against the committed exact research evidence."""

import argparse
import json
from pathlib import Path

from classification_apoferritin_cohort import digest
from classification_fixed_evidence import add_inputs, exact_json, frozen_definition, read_json, write_exact
from classification_fixed_final import verify_commit
from classification_fixed_metrics import FALLBACK_REASONS
from classification_fixed_selection import REGISTRY, reconstruct_selection


CONTRACT = "TD-U8-to-VD-U3-final-v2"


def build_frozen_policy(selection, locked, ledger, fitted, selection_sha, selection_commit,
                        run_local_statistics_sha):
    policy = selection["selected_policy"]
    if selection["status"] != "Selected" or policy not in selection["qualified_policies"] or policy not in REGISTRY:
        raise ValueError("Selection has no verified qualifying policy")
    kind, representation, _, _ = REGISTRY[policy]
    states = {}
    for task in fitted["fitted_states"]:
        if kind == "Geometry-only":
            state = {"definition": fitted[policy], "full_geometry": task["full_geometry"]}
        else:
            definition = frozen_definition(task, policy)
            state = {"definition": {k: v for k, v in definition.items() if k not in ("state", "matched_geometry")}}
            if kind == "Integrated with fallback":
                fallback = fitted["B1"]
                if any(definition[key] != fallback[key] for key in ("k", "alpha")):
                    raise ValueError("Integrated policy and full Geometry fallback must share k and alpha")
                state.update(integrated=definition["state"], qualified_geometry=definition["matched_geometry"],
                             full_geometry_fallback=task["full_geometry"], fallback_policy="B1",
                             fallback_definition=fallback)
            else:
                state["signal_only"] = definition["state"]
        states[task["task"]] = state
    sources = []
    for source, run in zip(locked["sources"], ledger["sources"]):
        sources.append({k: source[k] for k in (
            "source_id", "source_role", "model_sha256", "map_sha256", "selected_chains", "target_inventory")}
                       | {k: run[k] for k in ("joint_run", "features_sha256", "qualification")})
    return {
        "contract": CONTRACT, "revision": selection_commit, "policy": policy, "policy_type": kind,
        "representation": representation, "geometry_representation": "F1" if kind != "Signal-only" else None,
        "training_domain": locked["training_domain"], "validation_domain": locked["validation_domain"],
        "selection_contract": selection["selection_contract"],
        "selection_contract_version": selection["selection_contract_version"],
        "selection_origin": selection["selection_origin"], "selection_evidence_sha256": selection_sha,
        "selection_commit": selection_commit, "ranking_order": selection["ranking_order"],
        "secondary_jce_policy": selection["secondary_jce_policy"],
        "qualification": selection["policy_evidence"][policy]["qualification_status"],
        "ranking_metrics": selection["policy_ranking_metrics"][policy],
        **{key: selection[key] for key in ("dataset_manifest_sha256", "target_inventory_sha256",
           "baseline_manifest_sha256", "joint_inventory_sha256", "prediction_sha256")},
        "joint_plan_sha256": ledger["joint_plan_sha256"], "run_local_statistics_sha256": run_local_statistics_sha,
        "feature_contract": ledger["feature_contract"], "sources": sources,
        "scaler_contract": fitted["scaler_contract"], "canonical_order": fitted["ordering"],
        "class_order": {"CNO": ["C", "N", "O"], "CNOS": ["C", "N", "O", "S"]},
        "feature_order_contract": "Pre-frozen layout indices in fitted state; integrated F1 then peeling then Signal",
        "distance_contract": "Exact squared distances with pre-frozen packed metric coordinates and scales",
        "voting_contract": "Uniform neighbor votes; empirical priors and canonical log-domain adjustment",
        "fallback_contract": fitted["fallback"] if kind == "Integrated with fallback" else None,
        "fallback_availability_reasons": sorted(FALLBACK_REASONS) if kind == "Integrated with fallback" else [],
        "acceptance": fitted["acceptance"], "benchmark_exposure": fitted["benchmark_exposure"],
        "fitted_states": states,
        "replay_dependencies": ["Committed baseline and selection evidence", "Locked target inventory",
                                "Joint inventory, plan, run-local statistics and per-source feature JSONL",
                                "Canonical ClassificationSignalRepresentation fixed-baseline runner",
                                "Historical standalone policy and exact baseline predictions"],
    }


def verify_frozen_state(actual, expected):
    if json.dumps(actual, allow_nan=False) != json.dumps(expected, default=exact_json, allow_nan=False):
        raise ValueError("Frozen policy differs from the reconstructed selection, fitted states or provenance")


def add_freeze_inputs(parser):
    add_inputs(parser)
    for name in ("closure", "selection", "manifest"):
        parser.add_argument(name, type=Path)


def reconstruct_frozen_state(args):
    selection_commit = verify_commit(args.selection)
    recorded = read_json(args.selection)
    selection, locked, ledger, fitted = reconstruct_selection(
        args.dataset, args.inventory, args.joint, args.baseline, args.predictions, args.closure)
    if recorded != json.loads(json.dumps(selection, default=exact_json)):
        raise ValueError("Committed selection differs from the exact reconstructed ranking")
    if digest(args.joint.parent / "joint_plan.json") != ledger["joint_plan_sha256"]:
        raise ValueError("Joint plan differs from the qualified inventory")
    return build_frozen_policy(selection, locked, ledger, fitted, digest(args.selection), selection_commit,
                               digest(args.joint.parent / "fixed_unsharpened_run_local_statistics.csv"))


def verify_selected_manifest(args):
    commit = verify_commit(args.manifest)
    manifest = read_json(args.manifest)
    verify_frozen_state(manifest, reconstruct_frozen_state(args))
    return manifest, commit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("freeze", "verify"))
    add_freeze_inputs(parser)
    args = parser.parse_args()
    if args.phase == "freeze":
        write_exact(args.manifest, reconstruct_frozen_state(args))
    else:
        verify_selected_manifest(args)


if __name__ == "__main__":
    main()

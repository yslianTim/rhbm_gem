#!/usr/bin/env python3
"""Verify the committed v2 freeze and evaluate the full fixed three-protein benchmark."""

import argparse
from collections import Counter
import csv
from fractions import Fraction
from pathlib import Path

from classification_apoferritin_cohort import digest
from classification_fixed_evidence import read_json, write_exact
from classification_fixed_jce_final import add_freeze_inputs, verify_selected_manifest
from classification_fixed_metrics import REQUIRED, average, gate, metrics, ratio, summarize, write_rows


NAME = "fixed_jce_priority"


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def signal_attribution(rows, scores):
    result = []
    for policy in ("B4", "B5"):
        for source in REQUIRED:
            paired = [r for r in rows if r["policy"] == policy and r["source"] == source]
            matched = scores[policy + "-G"][source]["ba"]
            integrated = scores[policy + "-I"][source]["ba"]
            hybrid = scores[policy][source]["ba"]
            full = scores["B1"][source]["ba"]
            actual_gain = average(ratio(int(r["common_matched_signal_change_correct"]), int(r["common_targets"]))
                                  for r in paired)
            result.append(dict(source=source, policy=policy, full_geometry_ba=full, matched_geometry_ba=matched,
                               integrated_ba=integrated, hybrid_ba=hybrid, actual_signal_gain=actual_gain,
                               full_target_integrated_minus_matched_ba=integrated - matched,
                               training_pool_effect=matched - full, fallback_effect=hybrid - integrated,
                               overall_policy_effect=hybrid - full,
                               paired_targets=sum(int(r["common_targets"]) for r in paired),
                               signal_corrections={r["element"]: int(r["signal_corrections"]) for r in paired},
                               signal_introduced_errors={r["element"]: int(r["signal_introduced_errors"])
                                                         for r in paired}))
    return result


def evaluate(args, manifest, commit):
    summarize(args.predictions, args.inventory, args.output, NAME, write_acceptance=False)

    def read(name):
        return read_rows(args.output / f"{NAME}_{name}.csv")

    matrices = {}
    for row in read("confusion_matrices"):
        if row["task"] == "CNOS":
            matrix = matrices.setdefault(row["policy"], {}).setdefault(row["source"], Counter())
            matrix[row["truth"], "" if row["prediction"] == "Unavailable" else row["prediction"]] = int(row["count"])
    scores = {policy: {s: metrics(matrices[policy][s], "CNOS") for s in REQUIRED} for policy in matrices}
    selection = read_json(args.selection)
    policy_evidence = selection["policy_evidence"]
    policy = manifest["policy"]
    comparison = {}
    coverage = []
    for name, by_source in scores.items():
        evidence = policy_evidence[name]["per_source"]
        failures = sum(row["branches"]["integrity-failure"] for row in evidence.values())
        comparison[name] = gate(by_source, bool(failures))
        for source, score in by_source.items():
            row = evidence[source]
            if any(str(score[key]) != row[key] for key in ("ba", "accuracy", "coverage")):
                raise ValueError(f"Acceptance and selection counts disagree for {source}/{name}")
            branches = row["branches"]
            coverage.append(dict(source=source, policy=name, targets=score["targets"], **branches,
                                 integrated_coverage=ratio(branches["integrated"], score["targets"]),
                                 geometry_fallback_coverage=ratio(branches["geometry-fallback"], score["targets"]),
                                 final_coverage=score["coverage"]))
    selected = comparison[policy]
    if not selected["joint_gate"]:
        raise ValueError("Selected policy failed independent fixed benchmark accounting")
    elements = read("element_results")
    for row in elements:
        row["false_positives"] = int(row["assigned"]) - int(row["correct"])
        row["false_negatives"] = int(row["support"]) - int(row["correct"])
    paired = [row for row in read("matched_signal_gain") if row["task"] == "CNOS"]
    attribution = signal_attribution(paired, scores)
    selected_coverage = {row["source"]: row for row in coverage if row["policy"] == policy}
    targets = sum(row["targets"] for row in selected_coverage.values())
    achieved = selection["jce_inclusive_classification_objective"] == "Achieved"
    result = {
        "contract": "fixed-jce-priority-acceptance-v1", "selection_contract_version": manifest["selection_contract_version"],
        "selection_origin": manifest["selection_origin"], "selected_policy": policy,
        "selected_policy_type": manifest["policy_type"], "selected_policy_gate": selected,
        "fixed_domain_classification_objective": "Achieved",
        "jce_inclusive_classification_objective": selection["jce_inclusive_classification_objective"],
        "research_decision": "A-JCE — JCE-inclusive Classification Objective Achieved" if achieved else
        "A — Fixed-domain Classification Objective Achieved",
        "minimum_ba": selected["minimum_ba"], "minimum_accuracy": selected["minimum_accuracy"],
        "mean_source_ba": average(score["ba"] for score in scores[policy].values()),
        "pooled_prediction_coverage": ratio(sum(score["predicted"] for score in scores[policy].values()), targets),
        "integrated_prediction_coverage": ratio(sum(row["integrated"] for row in selected_coverage.values()), targets),
        "geometry_fallback_coverage": ratio(sum(row["geometry-fallback"] for row in selected_coverage.values()), targets),
        "integrity_failure_count": sum(row["integrity-failure"] for row in selected_coverage.values()),
        "per_source_results": {s: scores[policy][s] | selected_coverage[s] for s in REQUIRED},
        "pooled_element_results": metrics(sum(matrices[policy].values(), Counter()), "CNOS")["elements"],
        "comparison_policy_gates": comparison,
        "signal_attribution_summary": [row for row in attribution if row["policy"] == policy],
        "freeze_commit": commit, "frozen_manifest_sha256": digest(args.manifest),
        "prediction_sha256": manifest["prediction_sha256"], "benchmark_exposure": manifest["benchmark_exposure"],
    }
    write_rows(args.output / f"{NAME}_element_results.csv", elements)
    write_rows(args.output / f"{NAME}_coverage.csv", coverage)
    write_rows(args.output / f"{NAME}_signal_attribution.csv", (
        {**row, "signal_corrections": str(row["signal_corrections"]),
         "signal_introduced_errors": str(row["signal_introduced_errors"])} for row in attribution))
    write_exact(args.output / f"{NAME}_acceptance_gate.json", result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    add_freeze_inputs(parser)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    evaluate(args, *verify_selected_manifest(args))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Select a fixed VD-U3 policy using exact performance and observed JCE participation."""

import argparse
from fractions import Fraction
from pathlib import Path

from classification_fixed_evidence import (add_inputs, collect_evidence, read_json, verified_inputs,
                                           write_exact)
from classification_fixed_final import verify_commit
from classification_fixed_metrics import (BASELINES, CONTROLS, REQUIRED, IncompleteEvidence, average,
                                          gate, ratio, write_rows)


CONTRACT = "fixed-unsharpened-jce-priority"
VERSION = 1
ORIGIN = "Fixed-benchmark-based JCE-prioritized policy selection"
REGISTRY = {
    "B0": ("Geometry-only", "F1", 1, None),
    "B1": ("Geometry-only", "F1", 1, None),
    "B2": ("Signal-only", "Y2", 1, "signal-only"),
    "B3": ("Signal-only", "Y5", 1, "signal-only"),
    "B4": ("Integrated with fallback", "Y2", 2, "integrated"),
    "B5": ("Integrated with fallback", "Y5", 2, "integrated"),
    "B4-G": ("Matched Geometry control", "F1", 1, None),
    "B4-I": ("Integrated attribution control", "Y2", 2, "integrated"),
    "B5-G": ("Matched Geometry control", "F1", 1, None),
    "B5-I": ("Integrated attribution control", "Y5", 2, "integrated"),
}
RANK_FIELDS = ("worst_ba", "mean_ba", "worst_accuracy", "pooled_coverage")


def qualify_policies(evidence):
    result = {}
    for policy, (kind, representation, complexity, signal_branch) in REGISTRY.items():
        per_source = {}
        for source in REQUIRED:
            try:
                row = evidence["CNOS", source, policy]
            except KeyError as error:
                raise IncompleteEvidence(f"Missing CNOS evidence for {source}/{policy}") from error
            if row["signal_representation"] != representation:
                raise ValueError(f"Frozen representation disagrees with registry for {policy}")
            if any(type(row[key]) is not Fraction for key in ("ba", "accuracy", "coverage")):
                raise ValueError(f"Missing exact metrics for {source}/{policy}")
            per_source[source] = {key: row[key] for key in (
                "ba", "accuracy", "coverage", "targets", "predicted", "branches",
                "signal_weight", "signal_active_columns", "joint_run", "joint_estimation_qualification")}
        scores = tuple(per_source.values())
        integrity = all(row["joint_estimation_qualification"] == "Passed"
                        and row["branches"]["integrity-failure"] == 0 for row in scores)
        eligible = policy in BASELINES
        performance = gate(per_source)
        participation = {source: bool(signal_branch and row["branches"][signal_branch] > 0
                                      and row["signal_weight"] > 0 and row["signal_active_columns"]
                                      and row["joint_estimation_qualification"] == "Passed")
                         for source, row in per_source.items()}
        uses_signal = any(participation.values())
        if not integrity:
            status = "Integrity Failed"
        elif not eligible:
            status = "Attribution control"
        elif not performance["joint_gate"]:
            status = "Performance Failed"
        elif uses_signal:
            status = "Qualified JCE-inclusive"
        elif signal_branch:
            status = "Qualified without actual JCE signal"
        else:
            status = "Qualified Geometry-only"
        metrics = dict(worst_ba=performance["minimum_ba"], mean_ba=average(s["ba"] for s in scores),
                       worst_accuracy=performance["minimum_accuracy"],
                       pooled_coverage=ratio(sum(s["predicted"] for s in scores), sum(s["targets"] for s in scores)))
        result[policy] = dict(policy_type=kind, representation=representation, selectable=eligible,
                              qualification_status=status, integrity_status="Passed" if integrity else "Failed",
                              performance_gate=performance, jce_inclusive=uses_signal,
                              signal_participation=participation, per_source=per_source, ranking_metrics=metrics,
                              complexity=complexity)
    return result


def select_policy(evidence):
    policies = qualify_policies(evidence)
    failed = [policy for policy, row in policies.items() if row["integrity_status"] == "Failed"]
    qualified = [policy for policy in BASELINES if policies[policy]["performance_gate"]["joint_gate"]
                 and policies[policy]["integrity_status"] == "Passed"]
    jce = [policy for policy in qualified if policies[policy]["jce_inclusive"]]
    geometry = [policy for policy in qualified if policies[policy]["policy_type"] == "Geometry-only"]
    canonical = {policy: i for i, policy in enumerate(BASELINES)}

    def ranking_key(policy):
        row = policies[policy]
        return (*(-row["ranking_metrics"][key] for key in RANK_FIELDS), row["complexity"], canonical[policy])

    ranking = [] if failed else sorted(jce or geometry, key=ranking_key)
    selected = ranking[0] if ranking else None
    reasons = {}
    for policy, row in policies.items():
        if policy == selected:
            continue
        if failed:
            reason = "Required evidence failed integrity: " + ", ".join(failed)
        elif policy in ranking:
            reason = "Lower lexicographic rank"
        elif policy in geometry and jce:
            reason = "Qualified JCE-inclusive policies take priority"
        elif policy in qualified and not row["jce_inclusive"]:
            reason = "No effective JCE branch and no registered Geometry-only contract"
        else:
            reason = row["qualification_status"]
        reasons[policy] = reason
    return {
        "status": "Integrity Failed" if failed else "Selected" if selected else "No qualified policy",
        "formal_candidate_policies": BASELINES, "attribution_control_policies": CONTROLS,
        "qualified_policies": qualified, "qualified_jce_inclusive_policies": jce,
        "policy_integrity_status": {p: row["integrity_status"] for p, row in policies.items()},
        "policy_signal_participation": {p: row["signal_participation"] for p, row in policies.items()},
        "policy_ranking_metrics": {p: row["ranking_metrics"] for p, row in policies.items()},
        "policy_evidence": policies, "ranking_order": ranking, "selected_policy": selected,
        "secondary_jce_policy": ranking[1] if jce and len(ranking) > 1 else None,
        "selection_reason": ("Qualified JCE priority, followed by exact lexicographic ranking"
                             if selected in jce else "Highest-ranked qualified Geometry-only policy"
                             if selected else "No policy selected"),
        "nonselected_policy_reasons": reasons,
        "fixed_domain_classification_objective": "Incomplete" if failed else "Achieved"
        if qualified else "Not Achieved",
        "jce_inclusive_classification_objective": "Incomplete" if failed else "Achieved"
        if jce else "Not Achieved",
    }


def reconstruct_selection(dataset, inventory, joint, baseline, predictions, closure):
    verify_commit(closure)
    closure_data = read_json(closure)
    bindings, locked, ledger, fitted = verified_inputs(dataset, inventory, joint, baseline, predictions)
    if (closure_data["contract"] != "fixed-jce-baseline-evidence-v1"
            or any(closure_data[key] != value for key, value in bindings.items())):
        raise ValueError("Input evidence differs from the committed baseline closure")
    evidence = collect_evidence(predictions, inventory, ledger, fitted)
    selection = {
        "selection_contract": CONTRACT, "selection_contract_version": VERSION,
        "selection_origin": ORIGIN, **bindings, "benchmark_exposure": fitted["benchmark_exposure"],
        "ranking_contract": {"maximize": RANK_FIELDS, "minimize": ["complexity", "canonical_index"],
                             "canonical_order": BASELINES},
        **select_policy(evidence),
    }
    return selection, locked, ledger, fitted


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    add_inputs(parser)
    parser.add_argument("closure", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    path = args.output / "fixed_jce_priority_selection.json"
    try:
        selection, _, _, _ = reconstruct_selection(args.dataset, args.inventory, args.joint,
                                                    args.baseline, args.predictions, args.closure)
    except (FileNotFoundError, KeyError, ValueError) as error:
        incomplete = isinstance(error, (IncompleteEvidence, FileNotFoundError, KeyError))
        write_exact(path, {"selection_contract": CONTRACT, "selection_contract_version": VERSION,
                           "status": "Incomplete" if incomplete else "Integrity Failed",
                           "reason": str(error), "selected_policy": None})
        raise SystemExit(str(error)) from error
    write_exact(path, selection)
    ranking = selection["ranking_order"]
    write_rows(args.output / "fixed_jce_priority_ranking.csv", (
        dict(policy=policy, status=row["qualification_status"], jce_inclusive=row["jce_inclusive"],
             **{key: str(value) for key, value in row["ranking_metrics"].items()},
             complexity=row["complexity"], rank=ranking.index(policy) + 1 if policy in ranking else "",
             reason=selection["nonselected_policy_reasons"].get(policy, selection["selection_reason"]))
        for policy, row in selection["policy_evidence"].items()))
    if selection["status"] == "Integrity Failed":
        raise SystemExit("Required fixed benchmark evidence failed integrity")


if __name__ == "__main__":
    main()

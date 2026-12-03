#!/usr/bin/env python3
"""Summarize fixed-target prediction evidence and evaluate the exact per-source gate."""

import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import json
from pathlib import Path


REQUIRED = ("8DQV", "9EVX", "6CVM")
BASELINES = ("B0", "B1", "B2", "B3", "B4", "B5")
CONTROLS = ("B4-G", "B4-I", "B5-G", "B5-I")
THRESHOLD = Fraction(85, 100)
SUCCESS_BRANCH = {
    "B0": ("geometry",), "B1": ("geometry",), "B2": ("signal-only",), "B3": ("signal-only",),
    "B4": ("integrated", "geometry-fallback"), "B5": ("integrated", "geometry-fallback"),
    "B4-G": ("qualified-geometry",), "B4-I": ("integrated",),
    "B5-G": ("qualified-geometry",), "B5-I": ("integrated",),
}
FALLBACK_REASONS = {"query-signal-unavailable", "missing-geometry-candidate",
                    "insufficient-eligible-geometry-candidates", "missing-training-class"}


class IncompleteEvidence(ValueError):
    pass


def ratio(numerator, denominator):
    return Fraction(numerator, denominator) if denominator else None


def average(values):
    present = [value for value in values if value is not None]
    return sum(present) / len(present) if present else None


def metrics(matrix, classes):
    support = {e: sum(matrix[e, p] for p in (*classes, "")) for e in classes}
    assigned = {e: sum(matrix[t, e] for t in classes) for e in classes}
    per_class = {
        e: dict(support=support[e], assigned=assigned[e], correct=matrix[e, e],
                recall=ratio(matrix[e, e], support[e]), precision=ratio(matrix[e, e], assigned[e]),
                f1=ratio(2 * matrix[e, e], assigned[e] + support[e]) if support[e] else None)
        for e in classes
    }
    n = sum(support.values())
    predicted = sum(assigned.values())
    return dict(targets=n, predicted=predicted, accuracy=ratio(sum(matrix[e, e] for e in classes), n),
                ba=average(row["recall"] for row in per_class.values()),
                macro_f1=average(row["f1"] for row in per_class.values()), coverage=ratio(predicted, n),
                elements=per_class)


def gate(scores, integrity=False):
    if set(scores) != set(REQUIRED) or any(row["ba"] is None or row["accuracy"] is None
                                          for row in scores.values()) or integrity:
        return dict(status="Incomplete", accuracy_gate=None, ba_gate=None, joint_gate=None)
    worst_ba = min(row["ba"] for row in scores.values())
    worst_accuracy = min(row["accuracy"] for row in scores.values())
    ba, acc = worst_ba >= THRESHOLD, worst_accuracy >= THRESHOLD
    return dict(status="Passed" if ba and acc else "Failed", accuracy_gate=acc, ba_gate=ba,
                joint_gate=ba and acc, minimum_ba=worst_ba, minimum_accuracy=worst_accuracy)


def number(value):
    return float(value) if isinstance(value, Fraction) else value


def write_rows(path, rows):
    rows = list(rows)
    if not rows:
        return
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: number(v) for k, v in row.items()} for row in rows)


def write_json(path, data):
    path.write_text(json.dumps(data, default=number, allow_nan=False, indent=2) + "\n")


def read_predictions(path, expected):
    cases = defaultdict(dict)
    with path.open() as stream:
        for line in stream:
            row = json.loads(line)
            task, fold, source = row["task"], row["fold"], row["source"]
            context = task, fold, source
            key = row["serial"], row["policy"]
            if key in cases[context]:
                raise ValueError(f"Duplicate prediction {context}, {key}")
            if (task not in ("CNO", "CNOS") or expected[source].get(row["serial"]) != row["truth"] or
                    row["truth"] not in tuple(task) or row["prediction"] not in (*task, "")):
                raise ValueError(f"Prediction disagrees with the locked identity: {context}, {key}")
            cases[context][key] = (row["truth"], row["prediction"], row["branch"],
                                   row["truth_candidate_available"])
    return cases


def read_inventory(inventory):
    expected = defaultdict(dict)
    with inventory.open(newline="") as stream:
        for row in csv.DictReader(stream):
            atoms = expected[row["source"]]
            serial = int(row["serial"])
            if serial in atoms:
                raise ValueError(f"Duplicate canonical target {row['source']}/{serial}")
            if row["element"] not in ("C", "N", "O", "S"):
                raise ValueError(f"Invalid canonical target element: {row}")
            atoms[serial] = row["element"]
    return expected


def fixed_evidence(predictions, inventory):
    """Account for both VD-U3 tasks without changing the historical summary format."""
    expected = read_inventory(inventory)
    policies = (*BASELINES, *CONTROLS)
    records = {}
    for task in ("CNO", "CNOS"):
        for source in REQUIRED:
            labels = {serial for serial, truth in expected.get(source, {}).items() if truth in task}
            if not labels:
                raise IncompleteEvidence(f"Missing target inventory for {task}/{source}")
            for policy in policies:
                records[task, source, policy] = (set(), Counter(), Counter())
    with predictions.open() as stream:
        for line in stream:
            row = json.loads(line)
            task, source, policy = row["task"], row["source"], row["policy"]
            key = task, source, policy
            if row["fold"] != "VD-U3" or key not in records:
                raise ValueError(f"Unknown fixed prediction context: {key}, {row['fold']}")
            ids, matrix, branches = records[key]
            serial, truth, prediction, branch = (row[k] for k in ("serial", "truth", "prediction", "branch"))
            if serial in ids:
                raise ValueError(f"Duplicate prediction: {key}/{serial}")
            if (expected[source].get(serial) != truth or truth not in tuple(task)
                    or prediction not in (*task, "")):
                raise ValueError(f"Prediction disagrees with locked identity: {key}/{serial}")
            allowed = SUCCESS_BRANCH[policy] if prediction else ("unavailable", "integrity-failure")
            if branch not in allowed or bool(prediction) == bool(row["failure"]):
                raise ValueError(f"Invalid branch or prediction status: {key}/{serial}/{branch}")
            if branch == "geometry-fallback" and row["integrated_failure"] not in FALLBACK_REASONS:
                raise ValueError(f"Invalid Geometry fallback reason: {key}/{serial}")
            if branch == "integrated" and row["integrated_failure"]:
                raise ValueError(f"Integrated prediction has a failure reason: {key}/{serial}")
            ids.add(serial)
            matrix[truth, prediction] += 1
            branches[branch] += 1
    for (task, source, policy), (ids, matrix, branches) in records.items():
        support = {serial for serial, truth in expected[source].items() if truth in task}
        if ids != support:
            raise IncompleteEvidence(f"Missing canonical predictions for {task}/{source}/{policy}: "
                                     f"{len(support - ids)}")
        score = metrics(matrix, task)
        if any(not element["support"] for element in score["elements"].values()):
            raise ValueError(f"Missing class support in {task}/{source}/{policy}")
        yield task, source, policy, matrix, branches, score


def summarize(predictions, inventory, output, name, *, write_acceptance=True):
    expected = read_inventory(inventory)
    output.mkdir(parents=True, exist_ok=True)
    results, elements, confusion, attribution = [], [], [], []
    scores = defaultdict(dict)
    by_fold = defaultdict(Counter)
    branch_failures = Counter()
    for (task, fold, source), rows in sorted(read_predictions(predictions, expected).items()):
        labels = {serial: truth for serial, truth in expected[source].items() if truth in tuple(task)}
        policies = sorted({policy for _, policy in rows})
        for policy in policies:
            ids = {serial for serial, name in rows if name == policy}
            if ids != labels.keys():
                raise ValueError(f"Missing canonical predictions for {task}/{fold}/{source}/{policy}")
            matrix, branches = Counter(), Counter()
            for serial in labels:
                truth, prediction, branch, _ = rows[serial, policy]
                matrix[truth, prediction] += 1
                branches[branch] += 1
            score = metrics(matrix, task)
            keys = dict(task=task, fold=fold, source=source, policy=policy)
            results.append(dict(keys, **{k: v for k, v in score.items() if k != "elements"},
                                integrated=branches["integrated"], fallback=branches["geometry-fallback"],
                                integrity_failures=branches["integrity-failure"]))
            by_fold[task, fold, policy].update(matrix)
            if task == "CNOS" and fold == "VD-U3":
                scores[policy][source] = score
                branch_failures[policy] += branches["integrity-failure"]
            elements.extend(dict(keys, element=e, **v) for e, v in score["elements"].items())
            confusion.extend(dict(keys, truth=t, prediction=p or "Unavailable", count=matrix[t, p])
                             for t in task for p in (*task, ""))
        for policy in ("B4", "B5"):
            if not {"B1", policy, policy + "-G", policy + "-I"}.issubset(policies):
                continue
            for truth in task:
                ids = [serial for serial, element in labels.items() if element == truth]
                common = [i for i in ids if all(rows[i, p][1] for p in ("B1", policy + "-G", policy + "-I"))]

                def correct(serial, p):
                    return rows[serial, p][1] == truth

                def delta(subset, a, b):
                    return sum(correct(i, a) - correct(i, b) for i in subset)

                recalls = [ratio(sum(correct(i, p) for i in common), len(common))
                           for p in ("B1", policy + "-G", policy + "-I")]
                attribution.append(dict(task=task, fold=fold, source=source, policy=policy, element=truth,
                    support=len(ids), common_targets=len(common),
                    truth_in_candidate_pool=sum(rows[i, policy + "-I"][3] for i in ids),
                    common_full_geometry_recall=recalls[0], common_qualified_geometry_recall=recalls[1],
                    common_integrated_recall=recalls[2],
                    training_pool_change_correct=delta(common, policy + "-G", "B1"),
                    common_matched_signal_change_correct=delta(common, policy + "-I", policy + "-G"),
                    signal_corrections=sum(correct(i, policy + "-I") and not correct(i, policy + "-G") for i in common),
                    signal_introduced_errors=sum(correct(i, policy + "-G") and not correct(i, policy + "-I") for i in common),
                    fallback_recovery_correct=delta(ids, policy, policy + "-I"),
                    integrated_vs_full_correct=delta(ids, policy + "-I", "B1"),
                    final_vs_full_correct=delta(ids, policy, "B1")))
    write_rows(output / f"{name}_source_results.csv", results)
    write_rows(output / f"{name}_element_results.csv", elements)
    write_rows(output / f"{name}_confusion_matrices.csv", confusion)
    write_rows(output / f"{name}_matched_signal_gain.csv", attribution)
    write_rows(output / f"{name}_fold_results.csv",
               [dict(task=task, fold=fold, policy=policy,
                     **{k: v for k, v in metrics(matrix, task).items() if k != "elements"})
                for (task, fold, policy), matrix in sorted(by_fold.items())])
    group_summary = []
    for task in ("CNO", "CNOS"):
        for policy in BASELINES:
            for prefix, count in (("APF-R", 8), ("APF-G", 4)):
                matrices = [matrix for (t, fold, p), matrix in by_fold.items()
                            if t == task and p == policy and fold.startswith(prefix)]
                if not matrices:
                    continue
                if len(matrices) != count:
                    raise ValueError(f"Incomplete {prefix} evaluation for {task}/{policy}")
                fold_scores = [metrics(matrix, task) for matrix in matrices]
                pooled = metrics(sum(matrices, Counter()), task)
                group_summary.append(dict(task=task, policy=policy, grouping=prefix, folds=count,
                    mean_ba=average(s["ba"] for s in fold_scores), worst_ba=min(s["ba"] for s in fold_scores),
                    mean_accuracy=average(s["accuracy"] for s in fold_scores), pooled_ba=pooled["ba"],
                    pooled_coverage=pooled["coverage"]))
    write_rows(output / f"{name}_grouping_comparison.csv", group_summary)
    if scores and write_acceptance:
        write_json(output / f"{name}_acceptance_gate.json",
                   {policy: gate(sources, bool(branch_failures[policy])) for policy, sources in sorted(scores.items())})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("predictions", type=Path)
    parser.add_argument("inventory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("name")
    args = parser.parse_args()
    summarize(args.predictions, args.inventory, args.output, args.name)

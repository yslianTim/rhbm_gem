#!/usr/bin/env python3
"""Summarize grouped apoferritin predictions and planned paired comparisons."""

import argparse
from collections import defaultdict
import csv
from pathlib import Path
from statistics import mean


def read(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream)


def write(path, header, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def metrics(rows):
    if not rows:
        return None, None, None
    true, assigned, correct = defaultdict(int), defaultdict(int), defaultdict(int)
    predicted = 0
    for row in rows:
        label, prediction = row["element"], row["prediction"]
        true[label] += 1
        if prediction:
            predicted += 1
            assigned[prediction] += 1
        if label == prediction:
            correct[label] += 1
    return (mean(correct[label] / support for label, support in true.items()),
            mean(2 * correct[label] / (support + assigned[label]) for label, support in true.items()),
            predicted / len(rows))


def summarize(inputs, output):
    policies = defaultdict(dict)
    quality = {}
    for folder in inputs:
        for row in read(folder / "derived_signal_features.csv"):
            key = row["source"], row["serial"]
            if key in quality and quality[key] != row["joint_qualified"]:
                raise ValueError(f"Paired qualification differs for {key}")
            quality[key] = row["joint_qualified"]
        for row in read(folder / "signal_representation_predictions.csv"):
            if row["method"] != "knn":
                continue
            policy = tuple(row[name] for name in ("cohort", "representation", "transformation", "method", "prior"))
            key = row["group"], row["source"], row["serial"]
            if key in policies[policy]:
                raise ValueError(f"Duplicate policy and target {policy}, {key}")
            policies[policy][key] = row

    summary = []
    groups = []
    for policy, by_target in sorted(policies.items()):
        by_group = defaultdict(list)
        by_source = defaultdict(list)
        for (group, source, _), row in by_target.items():
            by_group[group].append(row)
            by_source[source].append(row)
        ba, f1, coverage = metrics(by_target.values())
        group_ba = []
        for group, rows in sorted(by_group.items()):
            g_ba, g_f1, g_coverage = metrics(rows)
            group_ba.append(g_ba)
            groups.append((*policy, group, len(rows), g_ba, g_f1, g_coverage))
        summary.append((*policy, len(by_group), len(by_target), mean(group_ba), min(group_ba),
                        mean(metrics(rows)[0] for rows in by_source.values()), ba, f1, coverage))
    head = ["class_set", "representation", "transformation", "classifier", "prior"]
    write(output / "apoferritin_representation_results.csv", head + [
        "groups", "targets", "group_avg_e2e_ba", "worst_group_e2e_ba", "source_avg_e2e_ba",
        "pooled_e2e_ba", "pooled_e2e_macro_f1", "coverage"], summary)
    write(output / "apoferritin_representation_group_results.csv", head + [
        "held_out_group", "targets", "e2e_ba", "e2e_macro_f1", "coverage"], groups)

    contrasts = {"Y2": ("Y1", "X3", "F4", "F5"), "Y3": ("Y2",), "Y4": ("Y3",),
                 "Y5": ("Y4", "X3", "F4", "F5"), "N4": ("N3",), "N5": ("N1",)}
    paired = []
    for (task, rep, transform, method, prior), left in policies.items():
        for ref in contrasts.get(rep, ()):
            ref_transform = transform
            if ref.startswith("X") and transform == "R1-compatible":
                ref_transform = "R1"
            if ref.startswith("F"):
                ref_transform = "T0" if transform == "R0" else "T2"
            right = policies.get((task, ref, ref_transform, method, prior))
            if right is None:
                continue
            if left.keys() != right.keys() or any(left[key]["element"] != right[key]["element"] for key in left):
                raise ValueError(f"Paired populations disagree for {rep} and {ref}")
            for group in sorted({key[0] for key in left}):
                keys = [k for k in left if k[0] == group]
                common = [k for k in keys if quality[k[1:]] == "1"
                          and left[k]["complete"] == right[k]["complete"] == "1"]
                for population, selected in (("end-to-end", keys), ("common-qualified", common)):
                    l_ba = metrics([left[k] for k in selected])[0]
                    r_ba = metrics([right[k] for k in selected])[0]
                    paired.append((task, rep, ref, transform, ref_transform, method, prior, group, population,
                                   len(selected), l_ba, r_ba, l_ba - r_ba if l_ba is not None else None))
    write(output / "apoferritin_representation_paired_differences.csv",
          ["class_set", "candidate", "reference", "candidate_transformation", "reference_transformation",
           "classifier", "prior", "group", "population", "targets", "candidate_ba", "reference_ba", "difference"], paired)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("inputs", type=Path, nargs="+")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    summarize(args.inputs, args.output)


if __name__ == "__main__":
    main()

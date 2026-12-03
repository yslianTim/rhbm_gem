#!/usr/bin/env python3
"""Summarize qualified neutral-element fixtures on their exact paired support."""

import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
from statistics import mean, median, pstdev

from classification_geometry_stress_summary import rows, write


def summarize(fit, results, output):
    qualification = defaultdict(Counter)
    negative = defaultdict(set)
    for line in (fit/"signal_run_fingerprints.jsonl").read_text().splitlines():
        row = json.loads(line)
        qualification[row["condition"]][bool(row["qualified"])] += 1
        if row["condition"] == "PR0":
            negative[row["group"]].add(row["map_sha256"])
    if len(negative) != 4 or any(len(hashes) != 1 for hashes in negative.values()):
        raise ValueError("PR0 label permutation changed a parent Map")
    accepted = defaultdict(list)
    for r in rows(fit/"signal_parameter_recovery.csv"):
        if r["joint_qualified"] == "1" and all(r[f"estimated_{p}"] for p in ("A","tau","C")):
            scale = float(r["normalization_divisor"])
            accepted[r["condition"]].append((r["signal_class"],r["width_state"],
                float(r["estimated_A"])*scale,float(r["estimated_tau"]),float(r["estimated_C"])*scale))
    pairs = defaultdict(list)
    for r in rows(fit/"physical_response_distances.csv"):
        pairs[r["condition"]].append(r)
    table, dispersion = [], []
    for condition,data in pairs.items():
        q = [r for r in data if r["both_accepted"] == "1"]
        contrasted = [r for r in q if float(r["true_distance"]) > 0]
        norm = [float(r["true_distance"])/float(r["baseline_norm"]) for r in data if float(r["baseline_norm"]) > 0]
        estimates = accepted[condition]
        axes = ("A","tau","C")
        scales = {name:median(abs(r[i]) for r in estimates) if estimates else 0.
                  for i,name in enumerate(axes,2)}
        table.append(dict(condition=condition, maps_total=sum(qualification[condition].values()),
            maps_qualified=qualification[condition][True], pairs=len(data), qualified_pairs=len(q),
            interior_pairs=sum(r["interior"] == "1" for r in q),
            median_true_distance=median(float(r["true_distance"]) for r in data),
            median_true_over_baseline=median(norm) if norm else None,
            median_fit_distance=median(float(r["fitted_distance"]) for r in q) if q else None,
            median_residual_distance=median(float(r["residual_distance"]) for r in q) if q else None,
            median_fitted_over_true=median(float(r["fitted_distance"])/float(r["true_distance"]) for r in contrasted) if contrasted else None,
            median_residual_over_true=median(float(r["residual_distance"])/float(r["true_distance"]) for r in contrasted) if contrasted else None,
            **{f"median_dimensionless_d_{k}": median(float(r[f"d_{k}"])/ref for r in q) if ref > 0 and q else None
               for k,ref in scales.items()}, **{f"median_absolute_{k}_reference": ref for k,ref in scales.items()}))
        for e in "CNOS":
            sample = [r for r in estimates if r[0] == e]
            dispersion.append(dict(condition=condition,element=e,accepted=len(sample),
                zero_amplitude=sum(r[2] == 0 for r in sample),
                width_states="|".join(f"{k}={v}" for k,v in sorted(Counter(r[1] for r in sample).items())),
                **{f"{k}_mean":mean(r[i] for r in sample) if sample else None for i,k in enumerate(axes,2)},
                **{f"{k}_sd":pstdev(r[i] for r in sample) if sample else None for i,k in enumerate(axes,2)}))
    groups = defaultdict(list)
    fields = ("training_condition","test_condition","representation","scaler")
    for row in rows(results/"physical_classification_results.csv"):
        groups[tuple(row[f] for f in fields)].append(row)
    classification = []
    for key, group in sorted(groups.items()):
        if len({row["parent"] for row in group}) != 4:
            raise ValueError(f"Expected four different parent results for {key}")
        target = sum(int(r["targets"]) for r in group)
        ba = mean(float(r["ba"]) for r in group)
        if key[0] == key[1] == "PR0" and not math.isclose(ba,.25,abs_tol=1e-12):
            raise ValueError(f"Negative-control BA disagrees with chance for {key}")
        classification.append(dict(zip(fields,key), targets=target, group_average_ba=ba,
            worst_parent_ba=min(float(r["ba"]) for r in group),
            pooled_prediction_coverage=sum(int(r["predicted"]) for r in group)/target))
    output.mkdir(parents=True,exist_ok=True)
    write(output/"physical_residual_information.csv",table)
    write(output/"physical_parameter_dispersion.csv",dispersion)
    write(output/"physical_cross_condition_results.csv",classification)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for field in ("fit","results","output"):
        cli.add_argument(field,type=Path)
    args = cli.parse_args()
    summarize(args.fit,args.results,args.output)

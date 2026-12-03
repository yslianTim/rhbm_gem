#!/usr/bin/env python3
"""Summarize fixed-policy missingness runs with full and policy-matched denominators."""

import argparse
from collections import defaultdict
import csv
from itertools import groupby
from pathlib import Path
from statistics import mean, median

from classification_geometry_stress_summary import scores, write

CONTEXT = ("condition", "task", "representation", "design", "seed", "sigma", "group")
COMPARISONS = {"G0": "G1", "G1": "G1", "G-M1": "G1", "G-M2": "G1",
               "MT-M0": "G1", "MT-M1": "G-M1", "MT-M2": "G-M2"}


def prediction_groups(path):
    seen = set()
    with path.open(newline="") as stream:
        for key, records in groupby(csv.DictReader(stream), lambda r: tuple(r[k] for k in CONTEXT)):
            group = list(records)
            identities = {(r["map_sha256"], r["serial"]) for r in group}
            if key in seen or len(group) != len(identities):
                raise ValueError(f"Duplicate group or target in {path}: {key}")
            seen.add(key)
            yield key, group


def summarize(paths, output):
    metrics, locality, availability = [], [], []
    for path in paths:
        for key, data in prediction_groups(path):
            context = dict(zip(CONTEXT, key))
            if context["condition"] == "CM0":
                for r in data:
                    if len({r[p] for p in ("MT-M0", "MT-M1", "MT-M2")}) != 1 or len({
                        r[p+"_raw_votes"] for p in ("MT-M0", "MT-M1", "MT-M2")}) != 1:
                        raise ValueError(f"No-missingness endpoints differ in {context}")
            for policy, control in COMPARISONS.items():
                common = [r for r in data if r[policy] and r[control]]
                full_score = scores(data, policy)
                common_ba = scores(common, policy)["ba"] if common else None
                matched_ba = scores(common, control)["ba"] if common else None
                metrics.append(dict(context, policy=policy, matched_control=control,
                    full_ba=full_score["ba"], group_prediction_coverage=full_score["predicted"]/len(data),
                    full_targets=len(data), predicted=full_score["predicted"],
                    common_targets=len(common), common_ba=common_ba, matched_geometry_ba=matched_ba,
                    matched_gain=(common_ba-matched_ba) if common else None,
                    **{field: value for field, value in full_score.items() if "recall" in field or "precision" in field}))
            availability.append(dict(context, full_targets=len(data),
                geometry_feature_coverage=mean(r["geometry_feature_available"] == "1" for r in data),
                query_signal_coverage=mean(r["query_signal_available"] == "1" for r in data),
                candidate_signal_coverage=mean(int(r["original_eligible"])/51 for r in data),
                full_original_candidate_coverage=mean(r["original_eligible"] == "51" for r in data)))
            for e in context["task"]:
                subset = [r for r in data if r["element"] == e]
                support = [r for r in subset if r["m2_candidates"] != "0"]
                ranks = [int(r["m2_last_rank"]) for r in support if r["m2_last_rank"]]
                ratios = [float(r["m2_distance_ratio"]) for r in support if r["m2_distance_ratio"]]
                locality.append(dict(context, element=e, full_targets=len(subset), candidate_queries=len(support),
                    true_class_candidate_queries=sum(
                        int(r["m2_candidate_classes"].split("|")["CNOS".index(e)]) > 0 for r in support),
                    median_last_rank=median(ranks) if ranks else None,
                    max_last_rank=max(ranks, default=None),
                    median_distance_ratio=median(ratios) if ratios else None,
                    max_distance_ratio=max(ratios, default=None)))
    by_condition = defaultdict(list)
    fields = CONTEXT[:-1] + ("policy","matched_control")
    for row in metrics:
        by_condition[tuple(row[f] for f in fields)].append(row)
    conditions = []
    for key, group in sorted(by_condition.items()):
        n = sum(r["full_targets"] for r in group)
        m = sum(r["predicted"] for r in group)
        gains = [r["matched_gain"] for r in group if r["matched_gain"] is not None]
        conditions.append(dict(zip(fields,key), groups=len(group), common_groups=len(gains),
            full_targets=n, predicted=m, pooled_prediction_coverage=m/n,
            group_average_prediction_coverage=mean(r["group_prediction_coverage"] for r in group),
            group_average_ba=mean(r["full_ba"] for r in group),
            worst_group_ba=min(r["full_ba"] for r in group),
            common_group_average_matched_gain=mean(gains) if gains else None))
    output.mkdir(parents=True, exist_ok=True)
    write(output/"missingness_group_results.csv",metrics)
    write(output/"missingness_condition_results.csv",conditions)
    write(output/"missingness_candidate_availability.csv",availability)
    write(output/"missingness_candidate_locality.csv",locality)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("predictions", type=Path, nargs="+")
    args = parser.parse_args()
    summarize(args.predictions, args.output)

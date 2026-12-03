#!/usr/bin/env python3
"""Compare development stress with clean predictions on fixed atom identities."""

import argparse
from collections import defaultdict
from pathlib import Path
from statistics import mean

from classification_geometry_reliability import contribution
from classification_geometry_stress_summary import rows, scores, shared_qualified_keys, write

FIELDS = ("task", "representation", "group", "design", "seed", "sigma")


def index(data):
    groups = defaultdict(dict)
    for row in data:
        context = tuple(row[field] for field in FIELDS)
        identity = (row["map_family"], row["map_sha256"], row["serial"])
        if identity in groups[context]:
            raise ValueError(f"Duplicate target {identity} in {context}")
        groups[context][identity] = row
    return groups


def compare(clean, stress, control, policy):
    if clean.keys() != stress.keys() or any(
            clean[key]["element"] != stress[key]["element"] for key in clean):
        raise ValueError("Clean and stress target identities or truth changed")

    def gain(data):
        return scores(data, policy)["ba"] - scores(data, control)["ba"] if data else None

    def legacy_common(row):
        return row["geometry_eligible"] == row["signal_eligible"] == "1"

    keys = shared_qualified_keys(clean, stress, lambda row: bool(row[control] and row[policy]))
    clean_gain, stress_gain = (gain([side[key] for key in keys]) for side in (clean, stress))
    old_clean, old_stress = (gain([row for row in side.values() if legacy_common(row)])
                             for side in (clean, stress))
    old = old_stress - old_clean if old_clean is not None and old_stress is not None else None
    paired = stress_gain - clean_gain if keys else None
    return dict(full_targets=len(stress), clean_common_targets=sum(bool(r[control] and r[policy])
                for r in clean.values()), stress_common_targets=sum(bool(r[control] and r[policy])
                for r in stress.values()), cross_condition_common_targets=len(keys),
                same_condition_clean_gain=gain([r for r in clean.values() if r[control] and r[policy]]),
                same_condition_stress_gain=gain([r for r in stress.values() if r[control] and r[policy]]),
                paired_clean_gain=clean_gain, paired_stress_gain=stress_gain,
                paired_compensation=paired, historical_common_compensation=old,
                paired_minus_historical=paired-old if paired is not None and old is not None else None)


def evaluate(inputs, output):
    compensation, coverage, reliability = [], [], []
    for path in inputs:
        groups = index(rows(path))
        clean = {key[:3]: data for key, data in groups.items() if key[3] == "clean"}
        for key, stress in groups.items():
            context = dict(zip(FIELDS, key))
            if key[3] == "clean":
                continue
            for control, policy in (("G1", "GS"), ("G2", "GS_common_training")):
                compensation.append(dict(context, control=control, policy=policy,
                    **compare(clean[key[:3]], stress, control, policy)))
        if path == inputs[0]:
            for key, data in groups.items():
                if key[3] != "clean":
                    continue
                for axis in ("raw", "prior-adjusted"):
                    strata, _, _ = contribution(list(data.values()), dict(zip(FIELDS, key)), axis)
                    reliability.extend(strata)
        counts = defaultdict(list)
        for key, group in groups.items():
            for policy in ("G1", "G2", "GS", "GS_common_training"):
                counts[key[:2] + key[3:] + (policy,)].append((len(group),
                    sum(bool(row[policy]) for row in group.values())))
        for key, values in sorted(counts.items()):
            if key[2] == "clean" and path != inputs[0]:
                continue
            coverage.append(dict(zip(("task", "representation", "design", "seed", "sigma", "policy"), key),
                target=sum(n for n, _ in values), predicted=sum(m for _, m in values),
                pooled_prediction_coverage=sum(m for _, m in values) / sum(n for n, _ in values),
                group_average_prediction_coverage=mean(m/n for n, m in values)))
    output.mkdir(parents=True, exist_ok=True)
    write(output / "paired_geometry_stress_compensation.csv", compensation)
    write(output / "geometry_stress_coverage_accounting.csv", coverage)
    write(output / "representative_clean_reliability.csv", reliability)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("predictions", type=Path, nargs="+")
    args = parser.parse_args()
    evaluate(args.predictions, args.output)

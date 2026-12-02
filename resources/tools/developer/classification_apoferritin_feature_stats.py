#!/usr/bin/env python3
"""Describe per-run feature availability and within-element source variation."""

import argparse
from collections import defaultdict
import csv
from pathlib import Path
from statistics import fmean, median, pvariance


def rows(path):
    with path.open(newline="") as source:
        yield from csv.DictReader(source)


def summarize(root):
    inputs = {
        root / "apoferritin-grouped-validation/derived_signal_features.csv":
            ("A", "tau", "C", "charge_to_amplitude"),
        root / "relative-parameters/relative_signal_feature_availability.csv":
            ("R_A", "R_tau", "R_Cg"),
        root / "bounded-response/bounded_joint_response_features.csv":
            ("B_center", "B_integral", "R_M", "M"),
    }
    covered = defaultdict(list)
    totals = defaultdict(int)
    for path, features in inputs.items():
        for row in rows(path):
            for name in features:
                key = name, row["element"], row["source"]
                totals[key] += 1
                if row[name]:
                    covered[key].append(float(row[name]))
    output = root / "summaries"
    output.mkdir(exist_ok=True)
    across = defaultdict(list)
    with (output / "relative_signal_feature_statistics.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("feature", "element", "source", "targets", "available", "zero", "min", "median", "max"))
        for key, count in sorted(totals.items()):
            values = covered[key]
            writer.writerow((*key, count, len(values), values.count(0.0), min(values, default=None),
                             median(values) if values else None, max(values, default=None)))
            if values:
                across[key[:2]].append(values)
    with (output / "relative_signal_source_variance.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("feature", "element", "sources", "targets", "total_variance", "between_source_fraction"))
        for key, groups in sorted(across.items()):
            pooled = [value for group in groups for value in group]
            center = fmean(pooled)
            total = pvariance(pooled, mu=center)
            between = sum(len(group) * (fmean(group) - center) ** 2 for group in groups) / len(pooled)
            writer.writerow((*key, len(groups), len(pooled), total, between / total if total else None))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study_root", type=Path)
    summarize(parser.parse_args().study_root)

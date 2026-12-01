#!/usr/bin/env python3
"""Summarize fixed-Map JCE geometry replay and group-paired compensation."""

import argparse
import csv
import json
import statistics
from collections import defaultdict
from pathlib import Path


def csv_rows(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream)


def write(path, rows):
    if not rows:
        return
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=tuple(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def stats(values, f=statistics.median):
    return f(values) if values else None


def simulation(folder):
    by_key = defaultdict(list)
    recovery = []
    for fit in sorted(folder.glob("simulation-fit-*")):
        manifest = fit / "signal_simulation_manifest.json"
        if not manifest.exists():
            continue
        metadata = json.loads(manifest.read_text())
        prefix = "simulation-" + fit.name.removeprefix("simulation-fit-")
        matches = [path for path in (folder / prefix, folder / (prefix + "-resumed"))
                   if path.is_dir() and (path / "signal_ratio_simulation_results.csv").exists()]
        if not matches:
            continue
        evaluation = matches[-1]
        sigma, seed = metadata["coordinate_sigma"], metadata["coordinate_seed"]
        for row in csv_rows(evaluation / "geometry_degraded_classification_results.csv"):
            key = tuple(row[k] for k in ("condition", "training_policy", "representation", "method", "group"))
            by_key[(sigma, seed) + key].append(row)
        truth = list(csv_rows(evaluation / "signal_ratio_truth_estimated_comparison.csv"))
        for condition in ("P-M0", "P-M1", "P-M2", "P-U-neutral"):
            selected = [r for r in truth if r["condition"] == condition]
            values = [r for r in csv_rows(fit / "geometry_degraded_feature_shift.csv") if r["condition"] == condition]
            fractions = []
            for feature in ("charge_to_amplitude", "relative_width"):
                field1, field2 = "truth_" + feature, "estimated_" + feature
                errors = [abs(float(r[field1]) - float(r[field2])) for r in selected if r[field1] and r[field2]]
                fractions.append((len(errors), stats(errors)))
            record = dict(seed=seed, sigma=sigma, condition=condition, targets=len(selected),
                          ratio_truth_pairs=fractions[0][0], median_abs_ca_error=fractions[0][1],
                          relative_width_truth_pairs=fractions[1][0], median_abs_relative_width_error=fractions[1][1])
            for key in ("radial_rmse", "common_clean_grid_spatial_rmse"):
                record["median_" + key] = stats([float(row[key]) for row in values if row[key]])
            recovery.append(record)
    result = []
    for (sigma, seed, condition, policy, representation, method, group), records in by_key.items():
        if len(records) != 1:
            raise ValueError(f"Duplicate compensation row for {condition} at {sigma}")
        row = records[0]
        ref = by_key.get((0, seed, condition, policy, representation, method, group)) or \
            by_key.get((0, 20261201, condition, policy, representation, method, group))
        gain = float(row["signal_gain"]) if row["signal_gain"] else None
        g = gain - float(ref[0]["signal_gain"]) if gain is not None and ref and ref[0]["signal_gain"] else None
        result.append(dict(seed=seed, sigma=sigma, **row, compensation_gain=g))
    write(folder / "geometry_degraded_signal_compensation.csv", result)
    write(folder / "geometry_degraded_simulation_recovery.csv", recovery)


def pilot(folder):
    evidence = folder / "geometry_degraded_run_evidence.jsonl"
    if not evidence.exists():
        return
    inputs = [row for line in evidence.read_text().splitlines() if not (row := json.loads(line)).get("failed")]
    result, shift = [], []
    clean = {}
    features = ("A", "tau", "C", "charge_to_amplitude", "relative_width", "signal_peeling", "tail_peeling")
    for r in inputs:
        source = r["source"]
        tag = f"s{r['seed']}-sigma{r['sigma']:g}"
        audit = folder / tag / "audit"
        widths = audit / "joint_width_median_population.csv"
        if not widths.exists():
            continue
        median = next(row for row in csv_rows(widths) if row["source"] == r["key"])
        result.append(dict(source=source, outcome=r["outcome"], seed=r["seed"], sigma=r["sigma"],
                           fit_seconds=r["fit_seconds"], peak_rss_bytes=r["peak_rss_bytes"],
                           original_rows=r["original_rows"], fitting_rows=r["fitting_rows"],
                           output_targets=median["outputs"], optimized_buffer=median["optimized_buffer"],
                           fixed_halo=median["fixed_halo"], valid_widths=median["valid_widths"],
                           width_median=median["median"], calibration_q50=median["calibration_q50"]))
        by_atom = {row["serial"]: row for row in csv_rows(audit / "derived_signal_features.csv") if row["source"] == r["key"]}
        if r["sigma"] == 0:
            clean[source] = by_atom
        if source not in clean:
            continue
        if by_atom.keys() != clean[source].keys():
            raise ValueError(f"Output population changed for {source}")
        for feature in features:
            deltas = [float(row[feature]) - float(clean[source][serial][feature]) for serial, row in by_atom.items()
                      if row[feature] and clean[source][serial][feature]]
            shift.append(dict(source=source, seed=r["seed"], sigma=r["sigma"], feature=feature, targets=len(by_atom),
                              pairs=len(deltas), median_shift=stats(deltas),
                              median_absolute_shift=stats([abs(x) for x in deltas])))
    write(folder / "geometry_degraded_jce_quality.csv", result)
    write(folder / "geometry_degraded_feature_shift.csv", shift)


def grouped(folder):
    clean = folder / "clean-evaluation" / "geometry_degraded_classification_results.csv"
    shifted = folder / "perturbed-evaluation" / "geometry_degraded_classification_results.csv"
    if not clean.exists() or not shifted.exists():
        return

    def key(row):
        return tuple(row[k] for k in ("condition", "training_policy", "representation", "group", "method"))

    before = {key(row): row for row in csv_rows(clean)}
    after = {key(row): row for row in csv_rows(shifted)}
    if before.keys() != after.keys():
        raise ValueError("Real grouped classification policies or group membership changed")
    comparison = []
    for identity in before:
        base, perturbation = before[identity], after[identity]
        for sigma, row in ((0., base), (.05, perturbation)):
            before_gain, observed_gain = base["signal_gain"], row["signal_gain"]
            difference = float(observed_gain) - float(before_gain) if before_gain and observed_gain else None
            comparison.append(dict(seed=20261201, sigma=sigma, **row, compensation_gain=difference))
    write(folder / "geometry_degraded_signal_compensation.csv", comparison)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    simulation(args.directory)
    pilot(args.directory / "real-pilot")
    grouped(args.directory / "real-grouped")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Summarize the preregistered nonlinear qualification and representation comparisons."""

import argparse
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

from classification_apoferritin_cohort import write_json
from classification_geometry_baseline import read
from classification_geometry_stress_summary import rows, write


def run(fixture, classification):
    config = read(fixture / "matched_fit_simulation_manifest.json")
    pairs = rows(fixture / "matched_fit_physical_pairs.csv")
    results = defaultdict(list)
    for row in pairs:
        results[row["condition"],row["parent"]].append(row)
        results[row["condition"],"all"].append(row)
    qualification = []
    for (condition,parent), values in sorted(results.items()):
        n = len(values)
        expected = config["targets_per_map"]*6*(config["parents"] if parent == "all" else 1)
        if n != expected:
            raise ValueError(f"Incorrect matched-fit pair denominator for {condition}/{parent}")
        responses = [(float(r["fitted_distance"])/float(r["true_distance"]),
                      float(r["residual_distance"])/float(r["true_distance"]))
                     for r in values if r["true_distance"] not in ("","0") and r["fitted_distance"]]
        equivalence = [max(float(r[k]) for k in ("A_scaled_difference","tau_scaled_difference","C_scaled_difference"))
                       for r in values if r["both_accepted"] == "1"]
        qualification.append(dict(condition=condition,parent=parent,pairs=n,
            accepted=sum(r["both_accepted"] == "1" for r in values),
            interior=sum(r["interior"] == "1" for r in values),
            true_contrast=sum(r["true_contrast"] == "1" for r in values),
            parameter_equivalent=sum(r["parameter_equivalent"] == "1" for r in values),
            physical_qualified=sum(r["physical_qualified"] == "1" for r in values),
            median_true_distance_over_baseline=median(float(r["true_distance"])/float(r["baseline_norm"])
                for r in values if r["baseline_norm"] and float(r["baseline_norm"])>0),
            median_max_scaled_parameter_difference=median(equivalence) if equivalence else None,
            median_fitted_distance_over_true=median(r[0] for r in responses) if responses else None,
            median_residual_distance_over_true=median(r[1] for r in responses) if responses else None))
    write(classification / "matched_fit_qualification.csv",qualification)
    write(classification / "matched_fit_orthogonality.csv",[
        dict(shape=i, rank=config["rank"], tangent_fraction=v)
        for i,v in enumerate(config["design_tangent_fraction"])])
    grouped = defaultdict(list)
    for row in rows(classification / "matched_fit_classification_results.csv"):
        grouped[row["condition"],row["representation"],row["scaler"]].append(row)
    grouped_summary = []
    for (condition, representation, scaler), values in sorted(grouped.items()):
        if len(values) != config["parents"]:
            raise ValueError(f"Matched-fit classification missed an independent parent: {condition}/{representation}/{scaler}")
        grouped_summary.append(dict(condition=condition,representation=representation,scaler=scaler,
            ba=mean(float(r["end_to_end_ba"]) for r in values),
            coverage=sum(int(r["predicted"]) for r in values)/sum(int(r["targets"]) for r in values)))
    write(classification / "matched_fit_summary.csv",grouped_summary)
    result = [row for row in qualification if row["condition"] == "MF1"]
    eligible = all(row["physical_qualified"]/row["pairs"] >= .9 for row in result)
    write_json(classification / "matched_fit_signed_profile_gate.json",dict(
        physical_gate_passed=eligible, physical_rule=config["signed_profile_activation"],
        classification_rule="Signed profile follow-up requires unresolved compression relative to the matched fitted control."))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture",type=Path)
    parser.add_argument("classification",type=Path)
    args = parser.parse_args()
    run(args.fixture,args.classification)

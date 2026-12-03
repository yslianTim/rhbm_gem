#!/usr/bin/env python3
"""Summarize fixed GS comparisons from the full paired target inventory."""

import argparse
from collections import Counter, defaultdict
import csv
import math
from pathlib import Path
import sqlite3
import statistics

from classification_geometry_baseline import read


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, records):
    if records:
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=records[0])
            writer.writeheader()
            writer.writerows(records)


def scores(data, policy):
    support = Counter(row["element"] for row in data)
    assigned = Counter(row[policy] for row in data if row[policy])
    correct = Counter(row["element"] for row in data if row[policy] == row["element"])
    output = dict(target=len(data), predicted=sum(assigned.values()),
                  accuracy=sum(correct.values()) / len(data),
                  ba=statistics.mean(correct[e] / n for e, n in support.items()))
    for element in "CNOS":
        output[element + "_recall"] = correct[element] / support[element] if support[element] else None
        output[element + "_precision"] = correct[element] / assigned[element] if assigned[element] else None
    return output


def paired(data, before="G1", after="GS"):
    states = lambda row, policy: "missing" if not row[policy] else "correct" if row[policy] == row["element"] else "wrong"
    transitions = Counter((states(row,before), states(row,after)) for row in data)
    return dict(corrected=transitions["wrong","correct"], introduced=transitions["correct","wrong"],
                missing_to_correct=transitions["missing","correct"], correct_to_missing=transitions["correct","missing"],
                missing_to_wrong=transitions["missing","wrong"], wrong_to_missing=transitions["wrong","missing"],
                both_missing=transitions["missing","missing"])


def shared_qualified_keys(clean, stress, qualified):
    return [key for key in sorted(clean.keys() & stress.keys())
            if qualified(clean[key]) and qualified(stress[key])]


def positions(source):
    database = Path(source["database"]).resolve()
    with sqlite3.connect(f"{database.as_uri()}?mode=ro", uri=True) as connection:
        return {(serial, chain, element): (x,y,z) for serial, chain, element, x,y,z in connection.execute(
            """SELECT serial_id, chain_id, element, position_x, position_y, position_z FROM model_atom
               WHERE key_tag=? AND is_selected=1 AND element IN (6,7,8,16) ORDER BY serial_id""",
            (source["model_key"],))}


def run(output, baseline):
    clean = {row["map_family"]: row for row in read(
        baseline / "apoferritin/classification_dataset_manifest.json")["sources"]}
    joint = {row["emdb"].lower(): row["joint"]["joint_run"] for row in
             read(baseline / "geometry_reliability_source_registry.json")["TD0"]}
    shifts, qualification, metrics, attribution, summaries, candidates = [], [], [], [], [], []
    seen_clean = {}
    for folder in sorted(output.glob("s*-sigma*")):
        inventory_path = folder / "coordinate_replay_inventory.json"
        if not inventory_path.is_file():
            continue
        for row in read(inventory_path)["sources"]:
            replay = row.get("replay", row)
            family = row["map_family"]
            qualification.append(dict(source=family, group=row["validation_group"], sigma=replay["sigma"],
                seed=replay["seed"], status=row["qualification"], target=sum(row["targets"].values()),
                run=row.get("joint_run"), fit_seconds=replay.get("fit_seconds"),
                total_seconds=replay.get("total_seconds"), peak_rss_bytes=replay.get("peak_rss_bytes"),
                outcome=replay.get("outcome"), reason=row.get("status") or "|".join(row.get("existing_failed_checks",[]))))
            if "database" not in row:
                continue
            before, after = positions(clean[family]), positions(row)
            if before.keys() != after.keys():
                raise ValueError(f"Coordinate inventory changed for {row['model_key']}")
            for serial, chain, element in before:
                identity = serial, chain, element
                shifts.append(dict(source=family, map_sha256=row["map_sha256"], group=row["validation_group"],
                    sigma=replay["sigma"], seed=replay["seed"], serial=serial, chain=chain,
                    element={6:"C",7:"N",8:"O",16:"S"}[element], clean_run=joint[family], perturbed_run=row.get("joint_run"),
                    atom_displacement=math.dist(before[identity], after[identity])))
        file = folder / "geometry_stress_predictions.csv"
        if not file.is_file():
            continue
        groups = defaultdict(list)
        for row in rows(file):
            groups[tuple(row[k] for k in ("task","group","representation","design","seed","sigma"))].append(row)
        clean_gain = {}
        for key, data in sorted(groups.items(), key=lambda item: item[0][3] != "clean"):
            tags = dict(zip(("task","group","representation","design","seed","sigma"), key))
            previously_reported = key[3] == "clean" and key in seen_clean
            if key[3] == "clean":
                if seen_clean.setdefault(key,data) != data:
                    raise ValueError(f"Clean replay changed across conditions for {key}")
            candidate_data = [row for row in data if row["true_class_candidate"]]
            if not previously_reported:
                candidates.append(dict(tags, target=len(data), queried=len(candidate_data),
                    true_class_available=sum(row["true_class_candidate"] == "1" for row in candidate_data)))
            populations = {"end-to-end": data,
                "common-qualified": [r for r in data if r["geometry_eligible"] == r["signal_eligible"] == "1"],
                "geometry-natural": [r for r in data if r["geometry_eligible"] == "1"],
                "signal-natural": [r for r in data if r["signal_eligible"] == "1"]}
            for population, selected in populations.items():
                if not selected:
                    continue
                results = {policy: scores(selected, policy) for policy in ("G0","G1","G2","GS","GS_common_training","standalone")}
                if not previously_reported:
                    metrics.extend(dict(tags, population=population, policy=p, **score) for p, score in results.items())
                for control, policy in (("G1","GS"),("G2","GS_common_training")):
                    g, s = results[control], results[policy]
                    gain = s["ba"] - g["ba"]
                    comparison = (*key[:3],population,control)
                    if key[3] == "clean":
                        clean_gain[comparison] = gain
                    if previously_reported:
                        continue
                    original = clean_gain.get(comparison)
                    attribution.append(dict(tags, population=population, control=control, targets=g["target"],
                        geometry_ba=g["ba"], geometry_accuracy=g["accuracy"], signal_ba=s["ba"],
                        signal_accuracy=s["accuracy"], actual_gain=gain,
                        compensation_gain=None if original is None else gain-original,
                        prediction_coverage=s["predicted"]/g["target"], **paired(selected,control,policy)))
    aggregate = defaultdict(list)
    keys = ("task","representation","design","seed","sigma","population","control")
    for row in attribution:
        aggregate[tuple(row[k] for k in keys)].append(row)
    for key, data in sorted(aggregate.items()):
        if key[5] == "end-to-end" and len(data) != 4:
            raise ValueError(f"Group aggregate has {len(data)} groups for {key}")
        summaries.append(dict(zip(keys,key), groups=len(data), **{
            k: statistics.mean(valid) if (valid := [r[k] for r in data if r[k] is not None]) else None
            for k in ("geometry_ba","geometry_accuracy","signal_ba","signal_accuracy","actual_gain",
                      "compensation_gain","prediction_coverage")}))
    write(output / "geometry_stress_qualification.csv", qualification)
    write(output / "geometry_stress_paired_targets.csv", shifts)
    write(output / "geometry_stress_group_results.csv", metrics)
    write(output / "geometry_stress_paired_results.csv", attribution)
    write(output / "geometry_stress_compensation.csv", summaries)
    write(output / "geometry_stress_candidate_availability.csv", candidates)
    by_condition = defaultdict(list)
    for row in summaries:
        if row["design"] != "clean":
            by_condition[tuple(row[k] for k in keys if k != "seed")].append(row["actual_gain"])
    write(output / "geometry_stress_seed_variability.csv", [
        dict(zip((k for k in keys if k != "seed"),key), seeds=len(values), minimum=min(values),
             maximum=max(values), mean=statistics.mean(values),
             sd=statistics.stdev(values) if len(values)>1 else None) for key, values in sorted(by_condition.items())])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("baseline", type=Path)
    args = parser.parse_args()
    run(args.output, args.baseline)

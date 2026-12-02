#!/usr/bin/env python3
"""Aggregate frozen transfer metrics with equal weight per protein family."""

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import sqlite3
from statistics import mean


def tallies():
    return defaultdict(lambda: [0, 0, 0, 0, 0])


def add(target, element, values):
    current = target[element]
    for i, val in enumerate(values):
        current[i] += val


def measure(counts):
    recalls, f1 = [], []
    for target, _, _, correct, assigned in counts.values():
        if target:
            recalls.append(correct / target)
            f1.append(2 * correct / (target + assigned))
    target = sum(row[0] for row in counts.values())
    eligible = sum(row[1] for row in counts.values())
    predicted = sum(row[2] for row in counts.values())
    return (target, eligible, predicted, mean(recalls) if recalls else None,
            mean(f1) if f1 else None, predicted / target if target else None)


def recall(counts, elem):
    row = counts.get(elem)
    return row[3] / row[0] if row and row[0] else None


def summarize(folder):
    families, pools = defaultdict(tallies), defaultdict(tallies)
    sources = defaultdict(tallies)
    with (folder / "external_element_results.csv").open(newline="") as source:
        for row in csv.DictReader(source):
            policy = tuple(row[k] for k in ("task", "policy", "tier", "population"))
            element = row["element"]
            values = [int(row[k]) for k in ("support", "eligible", "predicted", "correct", "assigned")]
            add(sources[(*policy, row["family"], row["source"])], element, values)
            add(families[(*policy, row["family"])], element, values)
            add(pools[policy], element, values)
    tags = ("task", "policy", "tier", "population")
    scores, source_scores = defaultdict(list), defaultdict(list)
    for key, counts in sources.items():
        if (ba := measure(counts)[3]) is not None:
            source_scores[key[:4]].append(ba)
    with (folder / "external_family_results.csv").open("w", newline="") as target:
        writer = csv.writer(target)
        writer.writerow((*tags, "family", "targets", "eligible", "predicted", "e2e_ba",
                         "e2e_macro_f1", "coverage", "N_recall", "S_recall"))
        for key, counts in sorted(families.items()):
            values = measure(counts)
            if values[3] is not None:
                scores[key[:4]].append(values[3])
            writer.writerow((*key, *values, recall(counts, "N"), recall(counts, "S")))
    with (folder / "external_cross_protein_transfer_results.csv").open("w", newline="") as target:
        writer = csv.writer(target)
        writer.writerow((*tags, "families", "family_avg_e2e_ba", "worst_family_e2e_ba", "source_avg_e2e_ba",
                         "targets", "eligible", "predicted", "pooled_e2e_ba", "pooled_e2e_macro_f1",
                         "coverage", "N_recall", "S_recall"))
        for key, counts in sorted(pools.items()):
            scores_for_policy = scores[key]
            writer.writerow((*key, len(scores_for_policy), mean(scores_for_policy) if scores_for_policy else None,
                             min(scores_for_policy, default=None),
                             mean(source_scores[key]) if source_scores[key] else None,
                             *measure(counts), recall(counts, "N"), recall(counts, "S")))
    with (folder / "external_prediction_coverage.csv").open("w", newline="") as target:
        writer = csv.writer(target)
        writer.writerow((*tags, "family", "source", "targets", "eligible", "predicted", "coverage"))
        for key, counts in sorted(sources.items()):
            values = measure(counts)
            writer.writerow((*key, *values[:3], values[-1]))


def summarize_strata(folder):
    manifest = folder.parent / "classification_dataset_manifest.json"
    sources = json.loads(manifest.read_text())["sources"]
    sites = {}
    for source in sources:
        key = source["model_key"]
        database = (manifest.parent / source["database"]).resolve()
        with sqlite3.connect(f"{database.as_uri()}?mode=ro", uri=True) as connection:
            rows = connection.execute(
                """SELECT a.serial_id,a.chain_id,a.component_id,c.type
                   FROM model_atom a LEFT JOIN model_component c USING(key_tag,component_key)
                   WHERE a.key_tag=? AND a.is_selected=1 AND a.element<>1""", (key,)
            )
            for serial, chain, component, kind in rows:
                if component == "HOH":
                    category = "water"
                elif kind and "peptide linking" in kind.lower():
                    category = "protein-polymer"
                else:
                    category = "ligand-or-other"
                sites[key, serial] = category, chain
    model_only = folder / "external-audit/external_model_only_targets.csv"
    if model_only.exists():
        with model_only.open(newline="") as stream:
            for row in csv.DictReader(stream):
                sites[row["source"], int(row["serial"])] = row["category"], row["chain"]
    strata = defaultdict(tallies)
    with (folder / "external_predictions.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            category, chain = sites[row["source"], int(row["serial"])]
            tags = tuple(row[f] for f in ("task", "policy", "tier", "family", "source"))
            base = strata[(*tags, category, "")]
            by_chain = strata[(*tags, category, chain)]
            truth, prediction = row["element"], row["prediction"]
            values = [1, int(row["eligible"]), bool(prediction), prediction == truth, 0]
            for counts in (base, by_chain):
                add(counts, truth, values)
                if prediction:
                    counts[prediction][4] += 1
    with (folder / "external_feature_strata_results.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("task", "policy", "tier", "family", "source", "stratum", "chain", "targets", "eligible",
                         "predicted", "e2e_ba", "e2e_macro_f1", "coverage", "N_recall", "S_recall"))
        for key, counts in sorted(strata.items()):
            writer.writerow((*key, *measure(counts), recall(counts, "N"), recall(counts, "S")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_folder", type=Path)
    folder = parser.parse_args().output_folder
    summarize(folder)
    summarize_strata(folder)

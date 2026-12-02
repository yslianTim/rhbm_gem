#!/usr/bin/env python3
"""Summarize fixed-k controls and reconcile the historical source inventory."""

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import file_digest
import json
import math
from pathlib import Path
import statistics


def read_csv(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream)


def write_csv(path, fields, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(fields)
        writer.writerows(rows)


def sha256(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def reconcile(plan_path, audited_path, replay, output):
    plan = json.loads(plan_path.read_text())
    ledger = json.loads(audited_path.read_text())
    audit_rows = {entry["pdb"]: entry for entry in ledger["sources"]}
    observed = {}
    audit_hash = sha256(audited_path)
    for line in (replay / "external-audit/external_inventory_reconciliation.jsonl").read_text().splitlines():
        row = json.loads(line)
        if row["pdb"] in observed or row["audit_sha256"] != audit_hash:
            raise ValueError("Invalid replay inventory or audit fingerprint")
        observed[row["pdb"]] = row
    locked = {row["pdb"] for row in plan["sources"]}
    if (len(locked) != len(plan["sources"]) or len(audit_rows) != len(ledger["sources"])
            or set(audit_rows) - locked or set(observed) != set(audit_rows)):
        raise ValueError("Historical source inventory contains duplicate or unlocked entries")

    fields = ("pdb", "family", "tier", "status", "targets", "model_only", "signal_qualified",
              "joint_run", "failure_checks", "reason", "model_sha256", "map_sha256")
    reconciled = []
    for source in plan["sources"]:
        pdb = source["pdb"]
        audited = audit_rows.get(pdb, {})
        if audited and any(source[field] != audited.get(field) for field in
                           ("emdb", "map", "chains", "family", "tier", "resolution_angstrom")):
            raise ValueError(f"Locked metadata changed for {pdb}")
        row = observed.get(pdb, {})
        joint = row.get("joint", {})
        reason = (row.get("run_unavailable_reason") or row.get("target_inventory_reason")
                  or source.get("previous_qualification") or " ".join(row.get("fitting_diagnostics", [])))
        reconciled.append((pdb, source["family"], source["tier"], row.get("status", "Unavailable"),
                           row.get("targets"), row.get("model_only"), row.get("signal_qualified"),
                           joint.get("joint_run"), json.dumps(joint.get("failed_checks", [])),
                           reason or ("Missing audit" if not audited else ""),
                           audited.get("model_sha256"), audited.get("map_sha256")))
    for source in plan.get("out_of_scope", []):
        if source["pdb"] in locked:
            raise ValueError("Scope classifications overlap")
        locked.add(source["pdb"])
        reconciled.append((source["pdb"], source.get("family"), None, "Out-of-scope", None, None, None,
                           None, None, f"Resolution {source['resolution_angstrom']} Å", None, None))
    write_csv(output / "external_inventory_reconciliation.csv", fields, reconciled)
    return {"locked_inventory_sha256": sha256(plan_path), "external_audit_sha256": audit_hash,
            "states": dict(Counter(row[3] for row in reconciled)),
            "in_scope_targets_with_verified_inventory": sum(row[4] or 0 for row in reconciled),
            "signal_qualified_sources": sum(row[6] is True for row in reconciled)}


def compare_same_k(directory):
    confusion = defaultdict(Counter)
    losses = defaultdict(Counter)
    paired = defaultdict(dict)
    for row in read_csv(directory / "same_k_predictions.csv"):
        key = tuple(row[field] for field in ("task", "representation", "group", "k"))
        truth, prediction = row["element"], row["prediction"]
        confusion[key][truth, prediction or "unavailable"] += 1
        if prediction:
            cell = losses[key]
            cell["predicted"] += 1
            raw = float(row["raw_truth_probability"])
            if raw:
                cell["raw_loss"] -= math.log(raw)
            else:
                cell["zero_raw_probability"] += 1
            cell["smoothed_loss"] -= math.log(float(row["smoothed_truth_probability"]))
        pair = key[0], key[2], key[3], row["source"], row["serial"], truth
        if key[1] in paired[pair]:
            raise ValueError(f"Duplicate paired prediction {pair}")
        paired[pair][key[1]] = prediction

    fields = ("task", "representation", "group", "k")
    element_rows, metric_rows, confusion_rows = [], [], []
    for key, counts in sorted(confusion.items()):
        recalls = []
        for element in key[0]:
            support = sum(n for (truth, _), n in counts.items() if truth == element)
            assigned = sum(n for (_, prediction), n in counts.items() if prediction == element)
            correct = counts[element, element]
            recall = ratio(correct, support)
            if recall is not None:
                recalls.append(recall)
            element_rows.append((*key, element, support, assigned, correct, recall, ratio(correct, assigned)))
            for prediction in (*key[0], "unavailable"):
                confusion_rows.append((*key, element, prediction, counts[element, prediction]))
        cell = losses[key]
        metric_rows.append((*key, sum(counts.values()), cell["predicted"], statistics.mean(recalls),
                            "inf" if cell["zero_raw_probability"] else ratio(cell["raw_loss"], cell["predicted"]),
                            ratio(cell["smoothed_loss"], cell["predicted"])))
    write_csv(directory / "same_k_representation_results.csv",
              (*fields, "targets", "predicted", "supported_class_e2e_ba", "raw_log_loss_predicted",
               "half_count_smoothed_log_loss_predicted"), metric_rows)
    write_csv(directory / "same_k_element_results.csv",
              (*fields, "element", "support", "assigned", "correct", "e2e_recall", "precision"), element_rows)
    write_csv(directory / "same_k_confusion.csv", (*fields, "truth", "prediction", "count"), confusion_rows)
    effects = defaultdict(Counter)
    for (task, group, k, _, _, truth), values in paired.items():
        if set(values) != {"Y0", "Y1", "Y2", "Y5"}:
            raise ValueError("Same-k representations have different target inventories")
        for baseline in ("Y0", "Y1"):
            for representation, prediction in values.items():
                if representation == baseline:
                    continue
                before, after = values[baseline] == truth, prediction == truth
                effects[task, group, k, baseline, representation, truth][before, after] += 1
    write_csv(directory / "same_k_corrections.csv",
              ("task", "group", "k", "baseline", "representation", "element", "corrected",
               "introduced", "both_correct", "both_incorrect"),
              ((*key, cell[False, True], cell[True, False], cell[True, True], cell[False, False])
               for key, cell in sorted(effects.items())))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("training_audit", type=Path)
    parser.add_argument("locked_inventory", type=Path)
    parser.add_argument("external_audit", type=Path)
    args = parser.parse_args()
    output = args.output
    previous = output / "previous-policy.json"
    frozen = json.loads(previous.read_text())
    counts = Counter()
    groups = Counter()
    training = json.loads(args.training_audit.read_text())["sources"]
    frozen_sources = {row["joint_run"]: row for row in frozen["training_sources"]}
    for row in training:
        joint = row["joint"]
        locked = frozen_sources.pop(joint["joint_run"])
        if (row["parent"] != locked["experimental_parent"] or row["emdb"].lower() != locked["map_family"]
                or any(row[key] != locked[key] for key in ("map_sha256", "model_sha256"))
                or joint["joint_runtime_status"] != "passed"):
            raise ValueError(f"Frozen source mismatch for {row['pdb']}")
        counts.update(joint["selected_elements"])
        groups[row["parent"]] += joint["selected_non_H"]
    if frozen_sources or sum(groups.values()) != sum(counts.values()):
        raise ValueError("Frozen training inventory is incomplete")
    upgraded = output / "apoferritin_block_preprocessing_policy.json"
    evidence = {"pinned_policy_sha256": sha256(previous), "upgraded_policy_sha256": sha256(upgraded),
                "training_audit_sha256": sha256(args.training_audit), "training_elements": dict(counts),
                "training_targets_by_group": dict(groups),
                "training_dataset_manifest_sha256": frozen["training_manifest_sha256"]}
    evidence.update(reconcile(args.locked_inventory, args.external_audit, output / "replay-previous-policy", output))
    compare_same_k(output / "same-k")
    (output / "baseline_evidence_manifest.json").write_text(json.dumps(evidence, indent=2) + "\n")


if __name__ == "__main__":
    main()

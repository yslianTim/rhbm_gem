#!/usr/bin/env python3
"""Aggregate locked signal-policy outcomes by independent protein family."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
from statistics import mean

from classification_apoferritin_external_summary import add, measure, recall, tallies
from classification_element_evidence import ratio, read_csv, sha256, write_csv


CONTRASTS = {
    "V-F1-B": ("V-F1",),
    "V-Y2-B": ("V-Y2",),
    "V-Y5-B": ("V-Y5",),
    "V-F1-B-Matched": ("V-F1",),
    "V-Y2-B-Matched": ("V-Y2",),
    "V-Y5-B-Matched": ("V-Y5",),
    "V-Y6": ("V-Y5-Matched", "V-YC"),
    "V-Y7": ("V-Y5-Matched", "V-YC"),
    "V-SBEST": ("V-Y5",),
    "V-WKNN": ("V-WKNN-v1",),
    "V-CKNN": ("V-CKNN-v1",),
}


def aggregate(folder, cohort):
    groups, pooled, sources = defaultdict(tallies), defaultdict(tallies), defaultdict(tallies)
    for row in read_csv(folder / "external_element_results.csv"):
        key = tuple(row[x] for x in ("task", "policy", "population"))
        values = [int(row[x]) for x in ("support", "eligible", "predicted", "correct", "assigned")]
        add(groups[key, row["family"]], row["element"], values)
        add(pooled[key], row["element"], values)
        add(sources[key, row["source"]], row["element"], values)

    def precision(counts, label):
        row = counts.get(label)
        return ratio(row[3], row[4]) if row else None

    tag = ("task", "policy", "population")
    fields = ("targets", "eligible", "predicted", "e2e_ba", "macro_f1", "prediction_coverage")
    details = ("N_recall", "N_precision", "S_recall", "S_precision")
    group_ba, source_ba = defaultdict(list), defaultdict(list)
    rows = []
    for (key, family), counts in sorted(groups.items()):
        metrics = measure(counts)
        if metrics[3] is not None:
            group_ba[key].append(metrics[3])
        rows.append((*key, family, *metrics, recall(counts, "N"), precision(counts, "N"),
                     recall(counts, "S"), precision(counts, "S")))
    write_csv(folder / f"{cohort}_family_results.csv", (*tag, "family", *fields, *details), rows)
    for (key, _), counts in sources.items():
        val = measure(counts)[3]
        if val is not None:
            source_ba[key].append(val)
    rows = []
    for key, counts in sorted(pooled.items()):
        metrics = measure(counts)
        scores = group_ba[key]
        source_scores = source_ba[key]
        rows.append((*key, len(scores), mean(scores) if scores else None, min(scores, default=None),
                     mean(source_scores) if source_scores else None, *metrics,
                     ratio(sum(c[3] for c in counts.values()), metrics[0]),
                     recall(counts, "N"), precision(counts, "N"), recall(counts, "S"), precision(counts, "S")))
    write_csv(folder / f"{cohort}_external_results.csv",
              (*tag, "families", "family_average_ba", "worst_family_ba", "source_average_ba", *fields,
               "end_to_end_accuracy", *details), rows)


def paired(folder, cohort):
    predictions = folder / "external_predictions.csv"
    baseline_names = {baseline for names in CONTRASTS.values() for baseline in names}
    def identity(row):
        return tuple(row[key] for key in ("task", "source", "serial"))
    baseline = {}
    for row in read_csv(predictions):
        if row["policy"] in baseline_names:
            baseline[row["policy"], identity(row)] = (row["element"], row["prediction"])
    changes, confusion = defaultdict(Counter), Counter()
    truth_count = Counter()
    for row in read_csv(predictions):
        policy, truth = row["policy"], row["element"]
        prefix = tuple(row[key] for key in ("task", "family", "source", "policy"))
        guess = row["prediction"]
        confusion[(*prefix, truth, guess or "unavailable")] += 1
        truth_count[prefix, truth] += 1
        for name in CONTRASTS.get(policy, ()):
            reference_truth, reference = baseline[name, identity(row)]
            if reference_truth != truth:
                raise ValueError("Paired frozen policies disagree on the true target identity")
            before = "correct" if reference == truth else "wrong" if reference else "unavailable"
            after = "correct" if guess == truth else "wrong" if guess else "unavailable"
            changes[(*prefix, name, truth)][before, after] += 1
    tags = ("task", "family", "source", "policy")
    write_csv(folder / f"{cohort}_confusions.csv", (*tags, "truth", "prediction", "count", "truth_fraction"),
              ((*key, n, ratio(n, truth_count[key[:-2], key[-2]])) for key, n in sorted(confusion.items())))
    write_csv(folder / f"{cohort}_paired_effects.csv", (*tags, "baseline", "element", "before", "after", "count"),
              ((*key, before, after, n) for key, values in sorted(changes.items())
               for (before, after), n in sorted(values.items())))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("cohort", choices=("historical", "v3"))
    parser.add_argument("policy", type=Path)
    parser.add_argument("audit", type=Path)
    args = parser.parse_args()
    aggregate(args.folder, args.cohort)
    paired(args.folder, args.cohort)
    rows = [json.loads(line) for line in
            (args.folder / "external-audit/external_inventory_reconciliation.jsonl").read_text().splitlines()]
    digest = sha256(args.audit)
    if not all(row["audit_sha256"] == digest for row in rows):
        raise ValueError("External audit fingerprint changed")
    fields = ("pdb", "family", "tier", "status", "targets", "signal_qualified", "model_only",
              "run_unavailable_reason", "target_inventory_reason")
    write_csv(args.folder / f"{args.cohort}_inventory.csv", fields,
              (tuple(row.get(key) for key in fields) for row in rows))
    (args.folder / "confirmation_evidence.json").write_text(json.dumps({
        "cohort": args.cohort, "policy_sha256": sha256(args.policy), "external_audit_sha256": digest,
        "locked_source_states": dict(Counter(row["status"] for row in rows)),
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()

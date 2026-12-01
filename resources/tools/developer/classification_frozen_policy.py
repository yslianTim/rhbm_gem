#!/usr/bin/env python3
"""Freeze policies from saved development folds before holdout fitting or classification."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path


def choose(path, conditions, columns):
    with path.open(newline="") as stream:
        eligible = [r for r in csv.DictReader(stream) if all(r.get(k) == v for k, v in conditions.items())]
    if len(eligible) != 4 or len({r["group"] for r in eligible}) != 4:
        raise ValueError(f"Expected four development outer selections in {path}")
    results = Counter(tuple(float(r[col]) for col in columns) for r in eligible)
    # The lexical tie-break is fixed: prefer lower summed weights, then lower signal
    # weight, larger k, and a smaller geometry candidate pool.
    if len(columns) == 1:
        return min(results, key=lambda p: (-results[p], -p[0]))
    return min(results, key=lambda p: (-results[p], p[2] + p[3], p[3], -p[0], p[1]))


def freeze(args):
    with args.manifest.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    development = json.loads(args.manifest.read_text())
    result = dict(policy_version=1, development_revision=args.revision, development_manifest_sha256=digest,
                  development_inputs=[{k: v for k, v in source.items() if k != "database"}
                                      for source in development["sources"]],
                  classifier_family="exact KNN; canonical ties and uniform votes",
                  primary_policy="F1/T0 geometry; retain X4/R1 as the primary standalone signal comparison",
                  selection="mode of four nested development outer choices; ties lower sum weights, lower signal weight, larger k, smaller kg",
                  choice_of_primary_new_representation="X4, best R1 direct KNN end-to-end group-average BA in CNO development evidence; same representation retained for CNOS",
                  eligibility="Output target with qualified Joint stage and reconstruction, accepted point and required columns; restrict evaluation to the frozen class set",
                  missingness="report unavailable; keep in end-to-end denominators; zero-weight block excluded",
                  fallback="fixed search and voting settings; numerical failure makes prediction unavailable",
                  inference_contract="run-local unlabeled accepted Width median; nonlinear scales and MAD from development only",
                  relative_width_population="all finite positive accepted JointStage component Widths in the same run and fitting mapping, including optimized Buffer and legal bounds, excluding Fixed Halo",
                  metrics=["group-average BA", "worst-group BA", "pooled BA", "end-to-end BA", "coverage", "per-element recall", "paired corrected and introduced errors"],
                  paired_comparisons=["X3 and X4 versus F3/F5", "weighted and conditional versus F1"],
                  perturbation_confirmation="clean coordinates only",
                  class_sets={})
    cohort_file = args.study / "real-domain" / "signal_representation_group_results.csv"
    for cohort in ("CNO", "CNOS"):
        entries = []
        result["class_sets"][cohort] = entries

        def add(identifier, rep, transform, params, columns):
            setting = dict(zip(columns, params))
            entries.append(dict(id=identifier, representation=rep, transformation=transform,
                                k=int(setting.get("k", setting.get("kv"))), kg=int(setting.get("kg", 0)),
                                peeling=setting.get("peeling", 0), signal=setting.get("own_signal", 0)))

        for rep in ("F1", "F2"):
            source = args.feature / cohort.lower() / rep / "classification_group_metrics.csv"
            add(rep, rep, "T0", choose(source, {"method": "knn"}, ("k",)), ("k",))
        for identifier, source_rep, transform, source_transform in (("F3", "X0", "T0", "R0"),
                ("F5", "F5", "T0", "T0"), ("X3", "X3", "R1", "R1"), ("X4", "X4", "R1", "R1")):
            add(identifier, identifier, transform, choose(cohort_file,
                dict(cohort=cohort, representation=source_rep, transformation=source_transform, method="knn"), ("k",)), ("k",))
        columns = ("kv", "kg", "peeling", "own_signal")
        add("original-conditional", "F5", "T2", choose(args.conditional / "conditional_knn_selected_parameters.csv",
            dict(cohort=cohort.lower(), policy="C8"), columns), columns)
        add("relative-conditional", "X3", "R1", choose(args.study / "relative-conditional" / "X3" /
            "conditional_knn_selected_parameters.csv", dict(cohort=cohort.lower(), policy="C8"), columns), columns)
        for identifier, rep, transform, source, mode in (
                ("original-weighted", "F5", "T0", args.weighted, "A4"),
                ("relative-weighted", "X3", "R1", args.study / "relative-weighted" / "X3", "A5")):
            with (source / "weighted_knn_selected_parameters.csv").open(newline="") as stream:
                selected = [r for r in csv.DictReader(stream) if r["cohort"] == cohort.lower() and r["policy"] == mode]
            if len(selected) != 4 or len({r["group"] for r in selected}) != 4:
                raise ValueError(f"Incomplete development weighted selections for {identifier} {cohort}")
            count = Counter((int(r["k"]), float(r["peeling"]), float(r["own_signal"])) for r in selected)
            settings = min(count, key=lambda p: (-count[p], p[1] + p[2], p[2], -p[0]))
            # A zero-weight direct policy is exactly the geometry endpoint.
            if settings[1:] == (0, 0):
                rep, transform = "F1", "T0"
            add(identifier, rep, transform, settings, ("k", "peeling", "own_signal"))
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "study", "feature", "conditional", "weighted", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("revision")
    freeze(parser.parse_args())


if __name__ == "__main__":
    main()

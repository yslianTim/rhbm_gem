#!/usr/bin/env python3
"""Audit fixed-family transfers and the actual V4 fallback replay."""

import argparse
from collections import defaultdict
import csv
from pathlib import Path
from statistics import mean

from classification_geometry_external import paired_queries
from classification_geometry_stress_summary import scores, shared_qualified_keys, write
from classification_missingness_summary import prediction_groups


def compare_legacy(runner_output, legacy):
    groups = paired_queries(legacy)
    for key, data in prediction_groups(runner_output/"missingness_query_predictions.csv"):
        _, task, rep, _, _, _, family = key
        matches = [group for (t,f,_),group in groups.items() if t == task and f == family]
        if len(matches) != 1:
            raise ValueError(f"Legacy family identity is ambiguous for {key}")
        old = matches[0]
        actual = {(r["serial"],r["element"]):r for r in data}
        if actual.keys() != old.keys():
            raise ValueError(f"Legacy family target support changed for {key}")
        for identity,r in actual.items():
            if r["G1"] != old[identity]["G1"] or r["MT-M0"] != old[identity][rep]:
                raise ValueError(f"Legacy prediction mismatch for {key}, {identity}")
            if any(r[p] != r["MT-M0"] for p in ("MT-M1","MT-M2")):
                raise ValueError(f"Qualified V4 training unexpectedly changed the integrated prediction for {key}")


def summarize(fallback, output):
    grouped = defaultdict(dict)
    fields = ("task","representation","design","sigma","group","policy")
    with (fallback/"fallback_query_predictions.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = tuple(row[f] for f in fields)
            identity = (row["map_sha256"],row["serial"])
            if identity in grouped[key]:
                raise ValueError(f"Duplicate frozen family target in {key}: {identity}")
            grouped[key][identity] = {f:row[f] for f in ("element","Geometry","Integrated","Final","branch")}
    families, cohort, compensation = [], defaultdict(list), []
    for key, indexed in grouped.items():
        task,rep,design,sigma,group,policy = key
        context = dict(zip(fields,key))
        data = list(indexed.values())
        qualified = [r for r in data if r["Geometry"] and r["Integrated"]]
        if qualified:
            sg, ss = (scores(qualified,p)["ba"] for p in ("Geometry","Integrated"))
        else:
            sg = ss = None
        g,s,h = (scores(data,p) for p in ("Geometry","Integrated","Final"))
        branches = {branch:sum(r["branch"] == branch for r in data) for branch in
                    ("integrated","geometry-fallback","integrity-failure")}
        summary = dict(context, targets=len(data), geometry_ba=g["ba"], integrated_ba=s["ba"],
            hybrid_ba=h["ba"], hybrid_gain=h["ba"]-g["ba"], common_targets=len(qualified),
            common_signal_gain=ss-sg if qualified else None,
            integrated_predictions=branches["integrated"], fallback_predictions=branches["geometry-fallback"],
            final_predictions=h["predicted"], integrity_failures=branches["integrity-failure"],
            N_recall=h["N_recall"],N_precision=h["N_precision"],S_recall=h["S_recall"],S_precision=h["S_precision"])
        families.append(summary)
        cohort[task,rep,design,sigma,policy].append(summary)
        if design in ("GS-D1","GS-D2"):
            clean = grouped.get((task,rep,"clean-reference","0",group,policy))
            if clean is None:
                continue
            if clean.keys() != indexed.keys() or any(clean[i]["element"] != indexed[i]["element"] for i in indexed):
                raise ValueError(f"Stress replay changed full target support for {key}")
            common = shared_qualified_keys(clean,indexed,lambda r: r["Geometry"] and r["Integrated"])
            for population,identities in (("full",sorted(clean)),("common-qualified-both",common)):
                if not identities:
                    continue
                for branch in ("Integrated","Final"):
                    gains = []
                    for side in (clean,indexed):
                        sample = [side[idx] for idx in identities]
                        gains.append(scores(sample,branch)["ba"]-scores(sample,"Geometry")["ba"])
                    compensation.append(dict(context,population=population,branch=branch,
                        targets=len(identities),clean_gain=gains[0],stress_gain=gains[1],compensation=gains[1]-gains[0]))
    totals = []
    for key,data in sorted(cohort.items()):
        target = sum(r["targets"] for r in data)
        row = dict(zip(("task","representation","design","sigma","policy"),key), families=len(data),targets=target)
        for metric in ("geometry_ba","integrated_ba","hybrid_ba","hybrid_gain","common_signal_gain",
                       "N_recall","N_precision","S_recall","S_precision"):
            valid = [r[metric] for r in data if r[metric] is not None]
            row["family_average_"+metric] = mean(valid) if valid else None
        row["worst_family_hybrid_ba"] = min(r["hybrid_ba"] for r in data)
        for branch in ("integrated","fallback","final"):
            m = f"{branch}_predictions"
            row[f"pooled_{branch}_prediction_coverage"] = sum(r[m] for r in data)/target
            row[f"family_average_{branch}_prediction_coverage"] = mean(r[m]/r["targets"] for r in data)
        totals.append(row)
    output.mkdir(parents=True,exist_ok=True)
    write(output/"frozen_family_results.csv",families)
    write(output/"frozen_cohort_results.csv",totals)
    write(output/"frozen_paired_compensation.csv",compensation)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    modes = cli.add_subparsers(dest="mode",required=True)
    comparison = modes.add_parser("compare-legacy")
    comparison.add_argument("runner_output",type=Path)
    comparison.add_argument("legacy",type=Path)
    study = modes.add_parser("summary")
    study.add_argument("fallback",type=Path)
    study.add_argument("output",type=Path)
    args = cli.parse_args()
    if args.mode == "compare-legacy":
        compare_legacy(args.runner_output,args.legacy)
    else:
        summarize(args.fallback,args.output)

#!/usr/bin/env python3
"""Replay explicit Geometry fallback and reconstruct paired end-to-end BA changes."""

import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
from statistics import mean

from classification_geometry_stress_summary import scores, write
from classification_missingness_summary import CONTEXT, prediction_groups

INTEGRATED = ("MT-M0", "MT-M1", "MT-M2")
AVAILABILITY = frozenset(("query-signal-unavailable", "missing-geometry-candidate",
                          "insufficient-eligible-geometry-candidates", "missing-training-class"))


def decide(row, policy, support, signal_weight=.1):
    geometry, signal = row["G1"], row[policy]
    failure, gp = row[policy+"_failure"], row["G1_failure"]
    if (geometry and gp) or (signal and failure):
        raise ValueError("Inconsistent prediction and failure reason")
    if gp and not (gp == "feature-or-source-ineligible" and row["geometry_feature_available"] == "0"):
        return "", "integrity-failure", gp
    if signal_weight == 0:
        return (geometry, "geometry-only", "") if geometry else ("", "unavailable", gp)
    if signal:
        return signal, "integrated", ""
    if failure == "conditional-preprocessing-unavailable" and support == "missing-training-class":
        failure = support
    if failure == "feature-or-source-ineligible" and row["query_signal_available"] == "0":
        failure = "query-signal-unavailable" if row["geometry_feature_available"] == "1" else "query-geometry-unavailable"
    if failure in AVAILABILITY:
        return (geometry, "geometry-fallback", failure) if geometry else ("", "unavailable", gp or failure)
    if failure in ("query-geometry-unavailable", "feature-or-source-ineligible") and row["geometry_feature_available"] == "0":
        return "", "unavailable", "query-geometry-unavailable"
    return "", "integrity-failure", failure


def adjusted(raw, priors, alpha):
    if not raw:
        return ""
    values = [float(v) for v in raw.split("|")]
    mass = [v / p**alpha for v,p in zip(values,priors,strict=True)]
    norm = math.fsum(mass)
    return "|".join(str(v/norm) for v in mass)


def attribution(rows, before, after):
    support = Counter(row["element"] for row in rows)
    counts = Counter()
    for row in rows:
        truth = row["element"]
        a, b = row[before], row[after]
        state = lambda label: "missing" if not label else "correct" if label == truth else "wrong"
        key = (truth, state(a), state(b), row["branch"], a == b)
        counts[key] += 1
    values = []
    for (e,a,b,branch,unchanged), n in sorted(counts.items()):
        contribution = n * ((b == "correct") - (a == "correct")) / (len(support)*support[e])
        values.append(dict(element=e, before=a, after=b, branch=branch, unchanged_prediction=unchanged,
            count=n, element_support=support[e], ba_contribution=contribution))
    difference = scores(rows,after)["ba"] - scores(rows,before)["ba"]
    if not math.isclose(math.fsum(r["ba_contribution"] for r in values),difference,abs_tol=1e-12):
        raise ValueError("Transition contributions did not reconstruct BA difference")
    return values


def replay(paths, output):
    output.mkdir(parents=True,exist_ok=True)
    metrics, transitions = [], []
    with (output/"fallback_query_predictions.csv").open("w",newline="") as stream:
        fields = CONTEXT + ("scoped_source","map_sha256","serial","element","policy","Geometry","Integrated","Final",
            "branch","integrated_failure","fallback_reason","geometry_feature_available","query_signal_available",
            "raw_votes","adjusted_scores","effective_candidates","voting_k")
        writer = csv.DictWriter(stream,fieldnames=fields)
        writer.writeheader()
        for path in paths:
            support = {}
            with (path.parent/"missingness_training_support.jsonl").open() as fits:
                for line in fits:
                    state = json.loads(line)
                    key = tuple(state["context"].split(","))
                    if key in support:
                        raise ValueError(f"Duplicate fitted state {key}")
                    support[key] = state
            for key, rows in prediction_groups(path):
                context, fit = dict(zip(CONTEXT,key)), support[key]
                for policy in INTEGRATED:
                    evaluated = []
                    for row in rows:
                        final, branch, reason = decide(row,policy,fit["qualified_signal"]["failure"])
                        geometry = row["G1"]
                        if branch == "geometry-fallback" and final != geometry:
                            raise ValueError("Fallback changed the full-Geometry prediction")
                        if context["condition"] in ("all-query","all-training") and final != geometry:
                            raise ValueError("All-missing endpoint changed the Geometry prediction")
                        if context["condition"] == "CM0" and final != row[policy]:
                            raise ValueError("No-missingness endpoint changed integration")
                        raw = row["G1_raw_votes"] if branch == "geometry-fallback" else row[policy+"_raw_votes"] if final else ""
                        priors = fit["full_prior"] if branch == "geometry-fallback" else fit["qualified_prior"]
                        candidates = {"MT-M0":fit["kg"],"MT-M1":row["m1_candidates"],"MT-M2":row["m2_candidates"]}
                        writer.writerow(dict(context, scoped_source=row["source"],map_sha256=row["map_sha256"],
                            serial=row["serial"],element=row["element"],policy=policy+"-FB",Geometry=geometry,
                            Integrated=row[policy],Final=final,branch=branch,integrated_failure=row[policy+"_failure"],
                            fallback_reason=reason,geometry_feature_available=row["geometry_feature_available"],
                            query_signal_available=row["query_signal_available"],raw_votes=raw,
                            adjusted_scores=adjusted(raw,priors,fit["alpha"]),
                            effective_candidates=candidates[policy] if branch == "integrated" else fit["k"] if final else 0,
                            voting_k=fit["k"] if final else 0))
                        evaluated.append(dict(element=row["element"],Geometry=geometry,Integrated=row[policy],
                            Strict=row["MT-M0"],Final=final,branch=branch))
                    n = len(evaluated)
                    branches = Counter(r["branch"] for r in evaluated)
                    g,s,h = (scores(evaluated,p) for p in ("Geometry","Integrated","Final"))
                    qualified = [r for r in evaluated if r["branch"] == "integrated" and r["Geometry"]]
                    fallback = [r for r in evaluated if r["branch"] == "geometry-fallback"]
                    metrics.append(dict(context, policy=policy+"-FB", targets=n, geometry_ba=g["ba"],
                        integrated_ba=s["ba"],hybrid_ba=h["ba"],hybrid_gain=h["ba"]-g["ba"],
                        conditional_signal_gain=(scores(qualified,"Integrated")["ba"]-scores(qualified,"Geometry")["ba"]) if qualified else None,
                        recovered_vs_strict=sum(bool(r["Final"]) and not r["Strict"] for r in evaluated),
                        integrated_prediction_coverage=branches["integrated"]/n,
                        fallback_prediction_coverage=branches["geometry-fallback"]/n,
                        final_prediction_coverage=h["predicted"]/n, integrity_failure_count=branches["integrity-failure"],
                        fallback_correct=sum(r["Final"] == r["element"] for r in fallback),
                        fallback_wrong=sum(r["Final"] != r["element"] for r in fallback),
                        **{k:v for k,v in h.items() if "recall" in k or "precision" in k}))
                    for comparison in ("Geometry","Strict","Integrated"):
                        transitions.extend(dict(context, policy=policy+"-FB", baseline=comparison, **row)
                            for row in attribution(evaluated,comparison,"Final"))
    groups = defaultdict(list)
    fields = CONTEXT[:-1] + ("policy",)
    for row in metrics:
        groups[tuple(row[k] for k in fields)].append(row)
    totals = []
    for key,data in sorted(groups.items()):
        n = sum(r["targets"] for r in data)
        coverage = ("integrated_prediction_coverage","fallback_prediction_coverage","final_prediction_coverage")
        totals.append(dict(zip(fields,key), groups=len(data), targets=n, **{
            "pooled_"+c: math.fsum(r[c]*r["targets"] for r in data)/n for c in coverage}, **{
            "group_average_"+c: mean(r[c] for r in data) for c in coverage}, **{
            "group_average_"+c: mean(r[c] for r in data) for c in ("geometry_ba","integrated_ba","hybrid_ba","hybrid_gain")}))
    write(output/"fallback_group_results.csv",metrics)
    write(output/"fallback_condition_results.csv",totals)
    write(output/"fallback_ba_attribution.csv",transitions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("predictions",type=Path,nargs="+")
    args = parser.parse_args()
    replay(args.predictions,args.output)

#!/usr/bin/env python3
"""Attribute paired balanced accuracy to fixed geometry vote-margin strata."""

import argparse
from collections import Counter, defaultdict
import math
from pathlib import Path
import statistics

from classification_geometry_stress_summary import paired, rows, scores, write


BINS = ("B0", "B1", "B2", "B3", "B4", "geometry-unavailable")
CONDITIONS = ("task", "group", "representation", "design", "seed", "sigma")


def raw_bin(gap, k):
    if gap is None or k is None:
        return BINS[-1]
    if not 0 <= gap <= k or k <= 0:
        raise ValueError("Invalid geometry vote counts")
    return next(label for i,label in enumerate(BINS[:-1],1) if gap * 5 <= i * k)


def adjusted_bin(value):
    if value is None:
        return BINS[-1]
    if not math.isfinite(value) or not 0 <= value <= 1:
        raise ValueError("Invalid prior-adjusted score margin")
    return next(label for i,label in enumerate(BINS[:-1],1) if value <= i / 5)


def populations(data, axis):
    bins = {name: [] for name in BINS}
    for row in data:
        if axis == "raw":
            label = raw_bin(int(row["raw_vote_gap"]) if row["raw_vote_gap"] else None,
                            int(row["raw_vote_k"]) if row["raw_vote_k"] else None)
        else:
            label = adjusted_bin(float(row["adjusted_margin"]) if row["adjusted_margin"] else None)
        bins[label].append(row)
    return bins


def contribution(data, context, axis):
    support = Counter(row["element"] for row in data)
    table, elements, high_margin_errors = [], [], []
    for label, selected in populations(data,axis).items():
        tags = dict(context, axis=axis, stratum=label)
        g = scores(selected,"G1") if selected else {}
        s = scores(selected,"GS") if selected else {}
        total = 0.
        for element in sorted(support):
            values = [row for row in selected if row["element"] == element]
            transitions = paired(values)
            delta = (transitions["corrected"] + transitions["missing_to_correct"]
                     - transitions["introduced"] - transitions["correct_to_missing"])
            part = delta / (len(support)*support[element])
            total += part
            elements.append(dict(tags, element=element, target=len(values), group_support=support[element],
                geometry_recall=g.get(element+"_recall"), signal_recall=s.get(element+"_recall"),
                geometry_precision=g.get(element+"_precision"), signal_precision=s.get(element+"_precision"),
                ba_contribution=part if selected else None, **transitions))
        candidates = [row["true_class_candidate"] for row in selected if row.get("true_class_candidate")]
        row_status = lambda policy: (sum(r[policy] == r["element"] for r in selected),
            sum(bool(r[policy]) and r[policy] != r["element"] for r in selected),sum(not r[policy] for r in selected))
        gc, gw, gu = row_status("G1")
        sc, sw, su = row_status("GS")
        table.append(dict(tags, target=len(selected), geometry_correct=gc, geometry_wrong=gw,
            geometry_unavailable=gu, signal_correct=sc, signal_wrong=sw, signal_unavailable=su,
            geometry_ba=g.get("ba"), signal_ba=s.get("ba"), candidate_queries=len(candidates),
            true_class_available=candidates.count("1"), geometry_coverage=g.get("predicted",0)/len(selected)
            if selected else None, signal_coverage=s.get("predicted",0)/len(selected) if selected else None,
            ba_contribution=total if selected else None, **paired(selected)))
        if axis == "raw" and label == "B4":
            high_margin_errors.extend(dict(tags, source=row.get("map_family"), serial=row["serial"], element=row["element"],
                G1=row["G1"], GS=row["GS"], candidate=row.get("true_class_candidate"),
                raw_vote_gap=row["raw_vote_gap"], raw_vote_k=row["raw_vote_k"])
                for row in selected if row["G1"] and row["G1"] != row["element"])
    expected = scores(data,"GS")["ba"] - scores(data,"G1")["ba"]
    if not math.isclose(math.fsum(row["ba_contribution"] or 0 for row in table),expected,abs_tol=1e-12):
        raise ValueError(f"Stratified BA did not reconstruct end-to-end paired BA for {context}")
    return table, elements, high_margin_errors


def evaluate(inputs, output):
    records, errors, by_element, votes = [], [], [], []
    seen = set()
    for path in inputs:
        groups = defaultdict(list)
        for row in rows(path):
            key = tuple(row[attr] for attr in CONDITIONS)
            groups[key].append(row)
        for key, data in groups.items():
            if key in seen:
                if key[3] != "clean":
                    raise ValueError(f"Duplicate stressed group at {path}: {key}")
                continue
            seen.add(key)
            keys = [(row.get("map_family"),row["serial"]) for row in data]
            if len(set(keys)) != len(data):
                raise ValueError(f"Duplicate targets at {path}: {key}")
            meta = dict(zip(CONDITIONS,key))
            for axis in ("raw","prior-adjusted"):
                table, elements, high = contribution(data,meta,axis)
                records.extend(table)
                by_element.extend(elements)
                errors.extend(high)
            histogram = Counter((row["raw_vote_gap"],row["raw_vote_k"]) for row in data)
            votes.extend(dict(meta, raw_votes=gap, k=k, targets=n) for (gap,k),n in sorted(histogram.items()))
    output.mkdir(parents=True, exist_ok=True)
    write(output / "geometry_margin_distribution.csv", votes)
    write(output / "geometry_reliability_strata.csv", records)
    write(output / "geometry_reliability_corrections.csv", by_element)
    write(output / "geometry_reliability_ba_attribution.csv", [
        {k:r[k] for k in (*CONDITIONS,"axis","stratum","element","target","group_support","ba_contribution")}
        for r in by_element])
    write(output / "geometry_high_margin_errors.csv", errors)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("predictions", type=Path, nargs="+")
    args = parser.parse_args()
    evaluate(args.predictions,args.output)

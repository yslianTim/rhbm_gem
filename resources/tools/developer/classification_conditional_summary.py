"""Calculate paired conditional gains with failures retained in the target denominator."""
import argparse
from collections import Counter, defaultdict
import math
from pathlib import Path
from statistics import mean

from classification_knn_study_summary import summarize_groups
from classification_study_summary import read, write


def identity(row):
    return tuple(row[k] for k in ("cohort", "group", "sample"))


def compact(row):
    return (row["truth"], row["predicted"], int(row["k"]), row["tie"], row["nearest_id"],
            float(row["nearest_distance_squared"]) if row["nearest_distance_squared"] else None,
            tuple(float(row[f"p_{e}"]) if row[f"p_{e}"] else None for e in "CNOS"))


def stratum(row):
    if not row["geometry_margin_15"]:
        return "unavailable"
    k = int(row["ambiguity_neighbors"])
    difference = round(float(row["geometry_margin_15"]) * k)
    if 5 * difference <= k:
        return "[0,0.2]"
    if 2 * difference <= k:
        return "(0.2,0.5]"
    if 5 * difference <= 4 * k:
        return "(0.5,0.8]"
    return "(0.8,1]"


def compare(directory, weighted):
    observations = defaultdict(Counter)
    ambiguity = defaultdict(Counter)
    coverage = defaultdict(Counter)
    predictions = directory / "conditional_knn_predictions.csv"
    references = defaultdict(dict)
    references["F1"] = {identity(r):compact(r) for r in read(predictions) if r["policy"] == "C0"}
    if weighted:
        labels = {"A0":"direct-F1", "A1":"F2", "A4":"weighted-T0", "A5":"weighted-T2"}
        for row in read(weighted / "weighted_knn_predictions.csv"):
            if row["policy"] in labels:
                references[labels[row["policy"]]][identity(row)] = compact(row)
        if references.pop("direct-F1") != references["F1"]:
            raise RuntimeError("Geometry-only conditional endpoint differs from direct F1")

    def update(cohort, reference, policy, group, actual, before, after, cell):
        if before[0] != actual or after[0] != actual:
            raise RuntimeError("Paired truth differs")
        a, b = before[1] == actual, after[1] == actual
        outcome = ("both_correct" if b else "introduced") if a else ("corrected" if b else "both_incorrect")
        success = bool(before[1] and after[1])
        probabilities = None
        if success:
            index = "CNOS".index(actual)
            size = 3 if cohort == "cno" else 4
            probabilities = [(round(p[6][index]*p[2])+.5)/(p[2]+.5*size) for p in (before, after)]
        for g in ("all", group):
            for element in ("all", actual):
                counters = observations[cohort, reference, policy, g, element]
                counters.update({"target":1, outcome:1, "failures":int(not success)})
                if probabilities:
                    counters["loss_n"] += 1
                    counters["loss_gain"] += math.log(probabilities[1]) - math.log(probabilities[0])
                if cell is not None and reference == "F1":
                    ambiguity[cohort, policy, g, element, cell].update({"target":1, outcome:1, "failures":int(not success)})

    for pred, candidate in zip(read(predictions), read(directory / "conditional_candidate_availability.csv"), strict=True):
        key = identity(pred)
        cohort, group, _ = key
        policy, actual = pred["policy"], pred["truth"]
        if key != identity(candidate) or policy != candidate["policy"] or actual != candidate["truth"]:
            raise RuntimeError("Prediction and candidate evidence have different identities")
        available = int(candidate["available_candidates"])
        true_present = candidate["true_class_present"] == "1"
        members = candidate["geometry_ids"].split("|") if available else []
        reranked = candidate["ranked_ids"].split("|") if candidate["ranked_ids"] else []
        if (len(members) != available or not set(reranked).issubset(members) or
            available != sum(int(candidate[f"candidate_{e}"]) for e in "CNOS") or
            true_present != (int(candidate[f"candidate_{actual}"]) > 0) or
            pred["predicted"] == actual and not true_present):
            raise RuntimeError("Inconsistent candidate availability or reranking data")
        cell = stratum(candidate)
        for g in ("all", group):
            for element in ("all", actual):
                coverage[cohort, policy, g, element, cell].update(
                    {"eligible":1,"true_present":int(true_present),"candidate_available":int(available > 0)})
        for name, ref in references.items():
            update(cohort, name, policy, group, actual, ref[key], compact(pred), cell)
    if weighted:
        for policy, name in (("C1","F2"),("C4_T0","weighted-T0"),("C4_T2","weighted-T2")):
            for (cohort,group,sample), row in references[name].items():
                update(cohort,"F1",policy,group,row[0],references["F1"][cohort,group,sample],row,None)

    for row in read(directory / "conditional_f1_correction_accounting.csv"):
        key = row["cohort"], "F1", row["policy"], row["group"], row["element"]
        for field in ("target","corrected","introduced","both_correct","both_incorrect","failures"):
            if int(row[field]) != observations[key][field]:
                raise RuntimeError(f"Independent correction accounting differs for {key}, {field}")

    def stats(c):
        return dict(target=c["target"], corrected=c["corrected"], introduced=c["introduced"],
                    both_correct=c["both_correct"], both_incorrect=c["both_incorrect"], failures=c["failures"],
                    net_gain=(c["corrected"]-c["introduced"])/c["target"])
    gains = []
    for (cohort, reference, policy, group, element), c in sorted(observations.items()):
        class_gains = [stats(observations[cohort,reference,policy,group,e])["net_gain"] for e in "CNOS"
                       if observations[cohort,reference,policy,group,e]["target"]]
        gains.append(dict(cohort=cohort, reference=reference, policy=policy, group=group, element=element, **stats(c),
                          delta_end_to_end_ba=mean(class_gains) if element == "all" else None,
                          smoothed_n=c["loss_n"], smoothed_log_loss_gain=c["loss_gain"]/c["loss_n"] if c["loss_n"] else None))
    write(directory / "conditional_correction_gain.csv", gains)
    write(directory / "conditional_geometry_ambiguity.csv",
          (dict(cohort=c, policy=p, group=g, element=e, margin_slice=s, **stats(n))
           for (c,p,g,e,s), n in sorted(ambiguity.items())))
    write(directory / "conditional_candidate_summary.csv",
          (dict(cohort=c, policy=p, group=g, element=e, margin_slice=s, **n, candidate_recall=n["true_present"]/n["eligible"])
           for (c,p,g,e,s), n in sorted(coverage.items())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--weighted", type=Path)
    args = parser.parse_args()
    summarize_groups(args.directory / "conditional_knn_group_results.csv", args.directory / "conditional_knn_results.csv")
    compare(args.directory, args.weighted)

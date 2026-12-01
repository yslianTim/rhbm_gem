"""Verify weighted KNN endpoints and summarize held-out results."""
import argparse
from collections import Counter, defaultdict
import math
from pathlib import Path
from statistics import mean

from classification_study_summary import read, write


def summarize_groups(group_path, output):
    grouped = defaultdict(list)
    for row in read(group_path):
        grouped[row["cohort"], row["policy"]].append(row)
    baseline = {(r["cohort"], r["group"]): float(r["ba"]) for rows in grouped.values()
                for r in rows if r["policy"] == "A0" and r["ba"]}
    results, differences = [], []
    for (cohort, policy), rows in grouped.items():
        ba = [float(row["ba"]) for row in rows if row["ba"]]
        def total(column):
            return sum(int(row[column]) for row in rows if row[column])
        fields, recalls, all_recalls, f1 = {}, [], [], []
        for e in "CNOS":
            tp, support, pred, assigned = (total(f"{key}_{e}") for key in ("correct", "support", "predicted", "assigned"))
            recall, f = (tp/pred if pred else None), (2*tp/(assigned+pred) if pred+assigned else None)
            fields.update({f"recall_{e}":recall, f"precision_{e}":tp/assigned if assigned else None,
                           f"end_to_end_recall_{e}":tp/support if support else None, f"f1_{e}":f})
            if pred:
                recalls.append(recall)
                f1.append(f)
            if support:
                all_recalls.append(tp/support)
        results.append(dict(cohort=cohort, policy=policy, groups=len(ba), group_average_ba=mean(ba) if ba else None,
                            worst_group_ba=min(ba) if ba else None, pooled_ba=mean(recalls) if recalls else None,
                            macro_f1=mean(f1) if f1 else None, end_to_end_ba=mean(all_recalls) if all_recalls else None,
                            targets=total("target"), predicted=total("predicted"), **fields))
        for row in rows:
            ref = baseline.get((cohort, row["group"]))
            if ref is not None and row["ba"]:
                differences.append(dict(**row, delta_vs_f1=float(row["ba"])-ref))
    write(output, results)
    return differences


def endpoint_replay(directory, reference):
    paths = {
        "A0": reference / "feature-representation/{cohort}/F1",
        "A1": reference / "feature-representation/{cohort}/F2",
        "A2": reference / "feature-representation/{cohort}/F6",
        "A3": reference / "feature-transformation/{cohort}/F6/T2",
    }
    found = Counter()
    baselines = {}
    for cohort in ("cno", "cnos"):
        for policy, path in paths.items():
            folder = Path(str(path).format(cohort=cohort))
            predictions = {(r["group"],r["sample"]):r for r in read(folder / "classification_predictions.csv")
                           if r["method"] == "knn" and r["status"] == "predicted"}
            nearest = {(r["group"],r["sample"]):(r["nearest_sample"],float(r["first_distance"]))
                       for r in read(folder / "classification_neighbor_diagnostics.csv") if r["first_distance"]}
            baselines[cohort,policy] = (predictions, nearest)
    for row in read(directory / "weighted_knn_predictions.csv"):
        overall = row["cohort"], row["policy"]
        if overall not in baselines:
            continue
        pred, near = baselines[overall]
        key = row["group"],row["sample"]
        expected = pred[key]
        for actual_name, old_name in (("truth","true_element"),("predicted","predicted_element"),("k","k"),("tie","tie")):
            if row[actual_name] != expected[old_name]:
                raise RuntimeError(f"{overall} {key} {actual_name} differs")
        for e in row["cohort"].upper():
            if float(row[f"p_{e}"]) != float(expected[f"p_{e}"]):
                raise RuntimeError(f"{overall} {key} probability {e} differs")
        if (row["nearest_id"],math.sqrt(float(row["nearest_distance_squared"]))) != near[key]:
            raise RuntimeError(f"{overall} {key} nearest identity/distance differs")
        found[overall] += 1
    results = []
    for (cohort, policy), (predict, _) in sorted(baselines.items()):
        if found[cohort, policy] != len(predict):
            raise RuntimeError(f"{cohort} {policy} missing endpoint predictions")
        results.append(dict(cohort=cohort, policy=policy, predictions_compared=len(predict), status="Passed"))
    write(directory / "weighted_knn_endpoint_parity.csv", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("baseline_directory", type=Path)
    args = parser.parse_args()
    differences = summarize_groups(args.directory / "weighted_knn_group_results.csv", args.directory / "weighted_knn_results.csv")
    write(args.directory / "weighted_knn_paired_group_differences.csv", differences)
    endpoint_replay(args.directory, args.baseline_directory)

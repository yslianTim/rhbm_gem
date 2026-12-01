"""Summarize grouped classification runs and preserve atom-level loss influence."""
import argparse
from collections import Counter, defaultdict
import csv
from itertools import combinations
import json
import math
from pathlib import Path
import statistics as stats


def read(path):
    with path.open(newline="") as handle:
        yield from csv.DictReader(handle)


def write(path, rows):
    with path.open("w", newline="") as handle:
        first = next(iter(rows), None) if isinstance(rows, list) else next(rows, None)
        if first is None:
            return
        output = csv.DictWriter(handle, fieldnames=list(first))
        output.writeheader()
        output.writerow(first)
        output.writerows(rows[1:] if isinstance(rows, list) else rows)


def quantile(values, q):
    if not values:
        return None
    index = q * (len(values) - 1)
    lo, hi = math.floor(index), math.ceil(index)
    if lo == hi:
        return values[lo]
    return values[lo] * (hi - index) + values[hi] * (index - lo)


def ranks(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    result = [0.0] * len(values)
    start = 0
    while start < len(order):
        stop = start + 1
        while stop < len(order) and values[order[stop]] == values[order[start]]:
            stop += 1
        rank = (start + stop - 1) / 2
        for index in order[start:stop]:
            result[index] = rank
        start = stop
    return result


def correlation(x, y):
    if len(x) < 2:
        return None
    x_scale, y_scale = max(map(abs, x)), max(map(abs, y))
    if not x_scale or not y_scale:
        return None
    try:
        return stats.correlation([value / x_scale for value in x], [value / y_scale for value in y])
    except stats.StatisticsError:
        return None


def feature_diagnostics(inventory, metadata, output):
    grouped = defaultdict(list)
    features = metadata["feature_order"]
    for row in inventory:
        source = metadata["sources"][int(row["source_index"])]
        element = row["true_element"]
        values = tuple(float(row[name]) if row[name] else None for name in features)
        for scope, name in (("all", "all"), ("model", row["model_key"]), ("map", source["map_family"]),
                            ("group", source["validation_group"])):
            grouped[scope, name, ""].append((row, values))
            grouped[scope, name, element].append((row, values))
    descriptions, correlations, quality = [], [], []
    for (scope, name, element), records in sorted(grouped.items()):
        prefix = dict(scope=scope, identity=name, element=element)
        for fields in ("width_boundary", "local_conditioning", "point_quality"):
            for label, count in sorted(Counter(row[fields] for row, _ in records).items()):
                quality.append(dict(**prefix, diagnostic=fields, status=label, count=count,
                                    fraction=count / len(records)))
        for i, feature in enumerate(features):
            finite = sorted(values[i] for _, values in records if values[i] is not None)
            median = quantile(finite, .5)
            mad = quantile(sorted(abs(value - median) for value in finite), .5) if finite else None
            quartiles = [quantile(finite, q) for q in (.25, .75)]
            descriptions.append(dict(**prefix, feature=feature, sample_count=len(records), finite=len(finite),
                missing=len(records) - len(finite), minimum=quantile(finite, 0), q01=quantile(finite, .01),
                q25=quartiles[0], median=median, mad=mad, iqr=quartiles[1] - quartiles[0] if finite else None,
                q75=quartiles[1], q95=quantile(finite, .95), q99=quantile(finite, .99), maximum=quantile(finite, 1),
                zero_fraction=finite.count(0) / len(finite) if finite else None,
                positive_fraction=sum(x > 0 for x in finite) / len(finite) if finite else None,
                negative_fraction=sum(x < 0 for x in finite) / len(finite) if finite else None))
        for i, j in combinations(range(len(features)), 2):
            pairs = [(values[i], values[j]) for _, values in records if values[i] is not None and values[j] is not None]
            x, y = zip(*pairs) if pairs else ((), ())
            correlations.append(dict(**prefix, feature_a=features[i], feature_b=features[j], finite_pairs=len(pairs),
                pearson=correlation(x, y), spearman=correlation(ranks(x), ranks(y))))
    write(output / "classification_feature_statistics.csv", descriptions)
    write(output / "classification_feature_correlations.csv", correlations)
    write(output / "classification_quality_statistics.csv", quality)


def loss_influence(run, output):
    losses = defaultdict(list)
    counts = defaultdict(Counter)
    for row in read(run / "classification_predictions.csv"):
        if row["status"] != "predicted":
            continue
        element = row["true_element"]
        probability = float(row[f"p_{element}"])
        log_p = row[f"log_p_{element}"]
        nll = -float(log_p) if log_p else -math.log(probability) if probability else math.inf
        for group in (row["group"], ""):
            key = group, row["method"], row["prior"]
            counts[key]["n"] += 1
            counts[key]["zero"] += probability == 0
            if math.isfinite(nll):
                losses[key].append((nll, row["sample"], row["joint_run"], row["group"]))
            else:
                counts[key]["infinite"] += 1
    diagnostics, top_rows = [], []
    for (group, method, prior), count in sorted(counts.items()):
        key = group, method, prior
        points = sorted(losses[key])
        finite = [row[0] for row in points]
        total = math.fsum(finite)
        n = count["n"]
        ordered = finite + [math.inf] * count["infinite"]
        first = finite[-1] if finite else None
        diagnostics.append(dict(group=group, method=method, prior=prior, predictions=n,
            mean_log_loss="inf" if count["infinite"] else total / n, median_nll=quantile(ordered, .5),
            q95_nll=quantile(ordered, .95), q99_nll=quantile(ordered, .99), maximum_nll=ordered[-1],
            maximum_finite_nll=first, zero_true_probability=count["zero"], infinite_loss=count["infinite"],
            finite_sum=total, top_1_finite=first, top_10_finite=math.fsum(finite[-10:]),
            top_100_finite=math.fsum(finite[-100:]), max_finite_fraction=first / total if total else None,
            finite_mean_without_max=math.fsum(finite[:-1]) / (len(finite) - 1) if len(finite) > 1 else None))
        for rank, (nll, sample, joint_run, held_out) in enumerate(reversed(points[-100:]), 1):
            top_rows.append(dict(group=group, method=method, prior=prior, rank=rank, held_out_group=held_out,
                                 sample=sample, joint_run=joint_run, negative_log_probability=nll))
    write(output / "classification_extreme_loss_diagnostics.csv", diagnostics)
    write(output / "classification_top_finite_losses.csv", top_rows)
    return diagnostics


def knn_candidate_summary(run):
    groups = defaultdict(list)
    for row in read(run / "classification_knn_candidates.csv"):
        groups[row["outer"], int(row["k"])].append(row)
    selected = {row["group"]: int(row["k"]) for row in read(run / "classification_group_metrics.csv")
                if row["method"] == "knn"}
    rows = []
    for (outer, k), observations in sorted(groups.items()):
        means = {}
        for name in (name for name in observations[0] if name.startswith("recall_") or
                     name in ("balanced_accuracy", "macro_f1")):
            values = [float(row[name]) for row in observations if row[name]]
            means[name] = stats.mean(values) if len(values) == len(observations) else None
        rows.append(dict(outer=outer, k=k, selected=k == selected[outer], **means))
    for row in rows:
        scores = sorted((x["balanced_accuracy"] for x in rows
                         if x["outer"] == row["outer"] and x["balanced_accuracy"] is not None), reverse=True)
        row["best_minus_second"] = scores[0] - scores[1] if len(scores) > 1 and row["selected"] else None
    return rows


def baseline(run, output):
    inventory = list(read(run / "classification_dataset.csv"))
    metadata = json.loads((run / "classification_dataset.metadata.json").read_text())
    feature_diagnostics(inventory, metadata, output)
    loss_influence(run, output)
    write(output / "classification_knn_candidate_summary.csv", knn_candidate_summary(run))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    baseline(args.baseline, args.output)


if __name__ == "__main__":
    main()

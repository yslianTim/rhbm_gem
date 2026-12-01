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


def variant(row):
    return row["method"], row["prior"]


def study_metrics(run, case, representation, transformation):
    per_group = list(read(run / "classification_group_metrics.csv"))
    summaries = {(variant(row), row["metric"]): row for row in read(run / "classification_group_summary.csv")}
    elements = {(row["group"], variant(row), row["element"]): row
                for row in read(run / "classification_element_metrics.csv")}
    covariance = defaultdict(list)
    for row in read(run / "classification_covariance_diagnostics.csv"):
        if row["rcond"]:
            covariance[variant(row)].append(float(row["rcond"]))
    metadata = json.loads((run / "classification_experiment_metadata.json").read_text())
    max_test = max((row["test"] for row in metadata["maximum_absolute_standardized_feature"]
                    if row["test"] is not None), default=None)
    prefix = dict(class_set=case, representation=representation, transformation=transformation)
    group_rows, pooled_rows = [], []
    for row in per_group:
        recalls = {f"recall_{element}": elements[row["group"], variant(row), element]["recall"]
                   if (row["group"], variant(row), element) in elements else "" for element in ("N", "S")}
        group_rows.append(dict(**prefix, **row, **recalls))
    for row in read(run / "classification_metrics.csv"):
        key = variant(row)
        summary = summaries[key, "balanced_accuracy"]
        group_ba = [float(item["balanced_accuracy"]) for item in per_group
                    if variant(item) == key and item["balanced_accuracy"]]
        recalls = {f"recall_{element}": elements["", key, element]["recall"]
                   if ("", key, element) in elements else "" for element in ("N", "S")}
        pooled_rows.append(dict(**prefix, **row, group_average_ba=summary["mean"], group_median_ba=summary["median"],
            group_population_sd_ba=summary["population_sd"], worst_group_ba=min(group_ba, default=None),
            groups_with_ba=len(group_ba), minimum_rcond=min(covariance[key], default=None),
            max_abs_standardized_test=max_test, **recalls))
    return pooled_rows, group_rows


REPRESENTATION_CONTRASTS = (("F2", "F1"), ("F4", "F3"), ("F5", "F3"),
                            ("F5", "F4"), ("F6", "F2"), ("F6", "F5"))


def paired(rows):
    index = {(row["class_set"], row["representation"], row["transformation"],
              row["group"], variant(row)): row for row in rows}
    differences = []
    for row in rows:
        case, rep, policy = row["class_set"], row["representation"], row["transformation"]
        reference = [(b, "T0") for a, b in REPRESENTATION_CONTRASTS if a == rep] if policy == "T0" else [(rep, "T0")]
        for other_rep, other_policy in reference:
            before = index[case, other_rep, other_policy, row["group"], variant(row)]

            def delta(metric):
                a, b = row[metric], before[metric]
                return float(a) - float(b) if a and b else None

            differences.append(dict(class_set=case, representation=rep, reference_representation=other_rep,
                transformation=policy, reference_transformation=other_policy,
                group=row["group"], method=row["method"], prior=row["prior"],
                balanced_accuracy_delta=delta("balanced_accuracy"),
                end_to_end_balanced_accuracy_delta=delta("end_to_end_balanced_accuracy"),
                nitrogen_recall_delta=delta("recall_N"), sulfur_recall_delta=delta("recall_S"),
                prediction_coverage_delta=delta("successful_prediction_coverage")))
    return differences


def representation_study(root, output):
    pooled, groups = [], []
    for case in ("cno", "cnos"):
        for i in range(1, 7):
            rep = f"F{i}"
            p, g = study_metrics(root / case / rep, case, rep, "T0")
            pooled.extend(p)
            groups.extend(g)
    write(output / "classification_representation_summary.csv", pooled)
    write(output / "classification_representation_group_results.csv", groups)
    write(output / "classification_paired_group_differences.csv", paired(groups))


def trace_samples(root, output):
    records = defaultdict(set)
    for case in ("cno", "cnos"):
        run = root / case / "F6"
        for row in read(run / "classification_discriminant_trace.csv"):
            if row["method"] == "regularized-qda" and row["class"] == row["actual"]:
                records[row["sample"], row["joint_run"]].add(f"{case}:T0-QDA-extreme")
        metadata = json.loads((run / "classification_dataset.metadata.json").read_text())
        sources = metadata["sources"]
        groups = defaultdict(list)
        for row in read(run / "classification_dataset.csv"):
            if row["eligible"] == "1":
                group = sources[int(row["source_index"])]["validation_group"]
                for boundary in ("all", row["width_boundary"]):
                    if boundary in ("all", "lower", "upper"):
                        groups[group, boundary].append(row)
        features = metadata["feature_order"]
        for (_, boundary), rows in sorted(groups.items()):
            for feature in (features[i] for i in (4, 7, 8, 9)):
                candidates = [row for row in rows if row[feature]]
                candidates.sort(key=lambda row: (-abs(float(row[feature])), row["sample"]))
                for row in candidates[:3]:
                    records[row["sample"], row["joint_run"]].add(f"{case}:{boundary}:absolute-{feature}")
    (output / "classification_trace_samples.json").write_text(json.dumps([
        dict(sample=sample, joint_run=joint, reasons=sorted(reasons))
        for (sample, joint), reasons in sorted(records.items())], indent=2) + "\n")


def transformation_study(root, reference, output):
    pooled, groups, influence = [], [], []
    for case in ("cno", "cnos"):
        for i in range(1, 7):
            rep = f"F{i}"
            for t in range(4 if i >= 3 else 1):
                policy = f"T{t}"
                run = root / case / rep / policy if t else reference / case / rep
                p, g = study_metrics(run, case, rep, policy)
                diagnostics = loss_influence(run, run)
                key_diagnostics = {(record["group"], variant(record)): record for record in diagnostics}
                for row in p + g:
                    loss = key_diagnostics.get((row.get("group", ""), variant(row)), {})
                    row["maximum_finite_nll"] = loss.get("maximum_finite_nll")
                    row["infinite_loss_count"] = loss.get("infinite_loss", 0)
                pooled.extend(p)
                groups.extend(g)
                influence.extend(dict(class_set=case, representation=rep, transformation=policy, **row)
                                 for row in diagnostics)
    write(output / "classification_transformation_summary.csv", pooled)
    write(output / "classification_transformation_group_results.csv", groups)
    write(output / "classification_paired_group_differences.csv", paired(groups))
    write(output / "classification_transformation_loss_diagnostics.csv", influence)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--representation-study", action="store_true")
    parser.add_argument("--trace-samples", action="store_true")
    parser.add_argument("--transformation-reference", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.transformation_reference:
        transformation_study(args.baseline, args.transformation_reference, args.output)
    elif args.trace_samples:
        trace_samples(args.baseline, args.output)
    elif args.representation_study:
        representation_study(args.baseline, args.output)
    else:
        baseline(args.baseline, args.output)


if __name__ == "__main__":
    main()

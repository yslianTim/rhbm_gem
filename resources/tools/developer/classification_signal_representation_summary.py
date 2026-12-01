#!/usr/bin/env python3
"""Summarize saved signal-ratio studies without refitting policies."""

import argparse
import csv
import json
import math
import statistics as st
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path


FEATURES = ("A", "tau", "C", "charge_to_amplitude", "relative_width")
PAIRINGS = (("X1", "X2"), ("X3", "X1"), ("X3", "X2"), ("X4", "X0"), ("X3", "X5"),
            ("X6", "X3"), ("X7", "X0"), ("X3", "F4"), ("X3", "F5"), ("X6", "F4"), ("X6", "F5"))
FEATURE_FIELDS = {
    "amplitude joint": "A", "joint amplitude": "A", "width joint": "tau", "joint width": "tau",
    "offset joint": "C", "joint charge coefficient": "C", "joint model center height": "H0",
    "joint signal gaussian integral": "IG", "joint signal charge integral": "IC",
    "joint charge-to-amplitude ratio": "charge_to_amplitude",
    "joint width relative to global joint median": "relative_width",
}


def rows(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream)


def write(path, fields, data):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(data)


def values(records, key):
    return [float(row[key]) for row in records if row[key]]


def mean(values_):
    return st.mean(values_) if values_ else None


def quantile(ordered, point):
    index = point * (len(ordered) - 1)
    lo = math.floor(index)
    fraction = index - lo
    return ordered[lo] + fraction * (ordered[math.ceil(index)] - ordered[lo])


def fraction_between(partitions):
    data = [value for partition in partitions.values() for value in partition]
    if len(data) < 2:
        return None
    center = st.mean(data)
    total = sum((value - center) ** 2 for value in data)
    return (sum(len(part) * (st.mean(part) - center) ** 2 for part in partitions.values() if part) /
            total if total else None)


def domain(folder):
    inventory = list(rows(folder / "derived_signal_features.csv"))
    partitions = defaultdict(list)
    for row in inventory:
        amplitude = float(row["A"]) if row["A"] else None
        amplitude_band = ("unavailable" if amplitude is None else "zero" if amplitude == 0 else
                          "<1" if amplitude < 1 else "1-10" if amplitude < 10 else ">=10")
        occupancy = float(row["signal_peeling"]) if row["signal_peeling"] else None
        peeling_band = ("unavailable" if occupancy is None else "<0.5" if occupancy < .5 else ">=0.5")
        for field, val in (("all", "all"), ("element", row["element"]), ("source", row["source"]),
                           ("group", row["group"]), ("conditioning", row["conditioning"]),
                           ("width_boundary", row["width_boundary"]), ("amplitude_band", amplitude_band),
                           ("signal_peeling_band", peeling_band), ("joint_qualified", row["joint_qualified"]),
                           ("source_element", row["source"] + "/" + row["element"])):
            partitions[field, val].append(row)
    availability = []
    distributions = []
    correlations = []
    for (field, val), records in partitions.items():
        for feature in FEATURES:
            observed = sorted(values(records, feature))
            count = len(observed)
            status_key = {"charge_to_amplitude": "charge_status", "relative_width": "width_status"}.get(feature)
            if status_key:
                for reason, n in sorted(Counter(row[status_key] for row in records).items()):
                    availability.append(dict(stratum=field, value=val, feature=feature, status=reason, count=n,
                                             total=len(records)))
            summary = dict(stratum=field, value=val, feature=feature, total=len(records),
                           available=count, missing=len(records)-count)
            if observed:
                median = st.median(observed)
                summary.update(mean=st.mean(observed), median=median, sd=st.pstdev(observed),
                               mad=st.median(abs(x - median) for x in observed), minimum=observed[0],
                               maximum=observed[-1], **{name: quantile(observed, q) for name, q in
                               zip(("q01", "q25", "q75", "q99"), (.01, .25, .75, .99))})
            distributions.append(summary)
        for lhs, rhs in combinations(FEATURES, 2):
            paired = [(float(row[lhs]), float(row[rhs])) for row in records if row[lhs] and row[rhs]]
            coefficient = None
            if len(paired) >= 2:
                try:
                    coefficient = st.correlation(*zip(*paired))
                except st.StatisticsError:
                    pass
            correlations.append(dict(stratum=field, value=val, left=lhs, right=rhs,
                                     paired=len(paired), pearson=coefficient))
    write(folder / "derived_signal_feature_availability.csv",
          ("stratum", "value", "feature", "status", "count", "total"), availability)
    write(folder / "derived_signal_feature_statistics.csv",
          ("stratum", "value", "feature", "total", "available", "missing", "mean", "median", "sd", "mad",
           "minimum", "q01", "q25", "q75", "q99", "maximum"), distributions)
    write(folder / "derived_signal_correlations.csv",
          ("stratum", "value", "left", "right", "paired", "pearson"), correlations)
    variance = []
    for feature in FEATURES:
        element_values = defaultdict(list)
        fixed_element = defaultdict(lambda: defaultdict(list))
        for row in inventory:
            if not row[feature]:
                continue
            value = float(row[feature])
            element_values[row["element"]].append(value)
            fixed_element[row["element"]][row["source"]].append(value)
        variance.append(dict(feature=feature, population="all", factor="element",
                             fraction=fraction_between(element_values)))
        for element, sources in sorted(fixed_element.items()):
            variance.append(dict(feature=feature, population=element, factor="source",
                                 fraction=fraction_between(sources)))
    write(folder / "derived_signal_domain_variance.csv", ("feature", "population", "factor", "fraction"), variance)
    return {(r["source"], r["serial"]) for r in inventory if r["original_complete"] == "1" and
            all(r[name] == "available" for name in ("charge_status", "width_status"))}


def summarize(folder, group_file, output_file):
    by_policy = defaultdict(list)
    for row in rows(folder / group_file):
        key = tuple(row[k] for k in ("cohort", "representation", "transformation", "method", "prior"))
        by_policy[key].append(row)
    summary = []
    for key, groups in by_policy.items():
        ba = values(groups, "ba")
        class_set = "CNO" if key[0] == "CNO" else "CNOS"
        targets = sum(int(r["targets"]) for r in groups)
        predicted = sum(int(r["predicted"]) for r in groups)
        pooled, end_pooled = [], []
        for element in class_set:
            tp = sum(int(r[element + "_correct"]) for r in groups)
            classified = sum(int(r[element + "_predicted"]) for r in groups)
            support = sum(int(r[element + "_support"]) for r in groups)
            if classified:
                pooled.append(tp / classified)
            if support:
                end_pooled.append(tp / support)
        summary.append(dict(zip(("cohort", "representation", "transformation", "method", "prior"), key),
                            group_average_ba=mean(ba), worst_group_ba=min(ba, default=None), pooled_ba=mean(pooled),
                            group_average_end_to_end_ba=mean(values(groups, "end_to_end_ba")),
                            pooled_end_to_end_ba=mean(end_pooled), group_average_macro_f1=mean(values(groups, "macro_f1")),
                            targets=targets, predicted=predicted, coverage=predicted / targets))
    write(folder / output_file, tuple(summary[0]), summary)
    return by_policy


def paired(folder, by_policy, common):
    counts = defaultdict(Counter)
    for row in rows(folder / "signal_representation_predictions.csv"):
        if (row["source"], row["serial"]) not in common:
            continue
        key = tuple(row[k] for k in ("cohort", "representation", "transformation", "method", "prior", "group"))
        stats = counts[key]
        element = row["element"]
        stats[element, "support"] += 1
        stats[element, "correct"] += row["prediction"] == element
        stats[element, "predicted"] += bool(row["prediction"])
    result = []
    for key, groups in by_policy.items():
        cohort, lhs, transform, method, prior = key
        for first, rhs in PAIRINGS:
            if lhs != first:
                continue
            rhs_transform = {"R0": "T0", "R1": "T2"}[transform] if rhs.startswith("F") else transform
            rhs_key = (cohort, rhs, rhs_transform, method, prior)
            right = {r["group"]: r for r in by_policy[rhs_key]}
            for lrow in groups:
                group = lrow["group"]
                rrow = right[group]
                lcounts, rcounts = counts[key + (group,)], counts[rhs_key + (group,)]
                common_ba = lambda c: mean([c[e, "correct"] / c[e, "support"] for e in cohort
                                             if c[e, "support"]])
                lba, rba = common_ba(lcounts), common_ba(rcounts)
                value = lambda a, b: float(a) - float(b) if a and b else None
                result.append(dict(cohort=cohort, representation=lhs, comparator=rhs, transformation=transform,
                                   method=method, prior=prior, group=group,
                                   full_end_to_end_ba_difference=value(lrow["end_to_end_ba"], rrow["end_to_end_ba"]),
                                   common_left_ba=lba, common_right_ba=rba,
                                   common_ba_difference=None if lba is None or rba is None else lba - rba,
                                   common_support=sum(n for (_, metric), n in lcounts.items() if metric == "support")))
    write(folder / "signal_representation_paired_differences.csv", tuple(result[0]), result)


def paired_simulation(folder):
    experiments = {
        "scale_invariance": (("M1", "E6-half", .5), ("M1", "E6-double", 2.),
                             ("E6-normalized", "E6-normalized-half", 1.), ("E6-normalized", "E6-normalized-double", 1.),
                             ("U-neutral", "neutral-half", .5), ("U-neutral", "neutral-double", 2.),
                             ("neutral-normalized", "neutral-normalized-half", 1.),
                             ("neutral-normalized", "neutral-normalized-double", 1.)),
        "width_scale_invariance": (("E3-width", "width-0.8", 1.), ("E3-width", "width-1.25", 1.)),
        "blur_sensitivity": (("U-neutral", "neutral-blur-0.45", 1.), ("U-neutral", "neutral-blur-0.75", 1.)),
        "noise_grid_mixing": tuple(("M1", name, 1.) for name in ("E3-width", "E4-close", "E4-wide", "E5-fine",
                                   "E5-coarse", "E5-noise1", "E5-noise5", "E5-noise10", "E5-fine-noise5"))
    }
    for experiment, pairs in experiments.items():
        result = []
        for baseline, condition, scale in pairs:
            if not (folder / condition).is_dir():
                continue
            get_atoms = lambda name: {(r["source"][len(name)+1:], r["serial"]): r for r in
                                      rows(folder / name / "derived_signal_features.csv")}
            get_maps = lambda name: {r["source"][len(name)+1:]: r for r in
                                     rows(folder / name / "joint_width_median_population.csv")}
            left, right = get_atoms(baseline), get_atoms(condition)
            if left.keys() != right.keys():
                raise ValueError(f"Unpaired simulation populations for {baseline} and {condition}")
            shifts = sum(left[k]["joint_qualified"] != right[k]["joint_qualified"] for k in left)
            for feature in FEATURES + ("median",):
                a, b = (get_maps(baseline), get_maps(condition)) if feature == "median" else (left, right)
                factor = scale if feature in ("A", "C") else 1.
                errors = [abs(float(b[k][feature]) - factor * float(a[k][feature]))
                          for k in a if a[k][feature] and b[k][feature]]
                result.append(dict(baseline=baseline, condition=condition, feature=feature, map_amplitude_factor=scale,
                                   paired_count=len(errors), original_size=len(a), qualification_changes=shifts,
                                   qualification_rate=sum(r["joint_qualified"] == "1" for r in right.values()) / len(right),
                                   median_absolute_difference=st.median(errors) if errors else None,
                                   q95_absolute_difference=quantile(sorted(errors), .95) if errors else None))
        if result:
            write(folder / f"signal_ratio_{experiment}.csv", tuple(result[0]), result)


def standardized(raw, col):
    if not col["active"]:
        return 0.
    operation = col["operation"]
    if operation == "asinh":
        raw = math.asinh(raw / col["transform_scale"])
    elif operation != "identity":
        raise ValueError(f"Unexpected R0/R1 operation {operation}")
    exponent = col["exponent"]
    value = math.ldexp(raw, -exponent)
    lower, upper = col["median_lower_scaled"], col["median_upper_scaled"]
    half = (upper - lower) / 2
    deviation = (value - lower) - half if value <= lower else (value - upper) + half
    scaled = deviation / math.ldexp(col["denominator"], -exponent)
    if not math.isfinite(scaled) or (scaled == 0 and deviation != 0):
        raise ArithmeticError("Standardized value outside representable range")
    return scaled


def scaling_simulation(folder):
    conditions = ("M1", "E3-width", "E5-noise1", "E5-noise5", "E5-noise10")
    features = {condition: list(rows(folder / condition / "derived_signal_features.csv")) for condition in conditions}
    result = []
    with (folder / "signal_ratio_scaling_diagnostics.jsonl").open() as stream:
        for line in stream:
            fold = json.loads(line)
            train, rep = fold["cohort"], fold["representation"]
            if train not in features or rep not in ("X0", "X3", "X4", "F5") or "columns" not in fold:
                continue
            columns, outer, inner = fold["columns"], fold["outer"], fold["inner"]
            if fold["failure"]:
                continue
            fields = [FEATURE_FIELDS[c["feature"]] for c in columns]
            active = [i for i, col in enumerate(columns) if col["active"]]

            def extract(records):
                return [tuple(float(row[f]) for f in fields) for row in records if row["joint_qualified"] == "1"
                        and (rep != "F5" or row["original_complete"] == "1") and all(row[f] for f in fields)]

            def scale(records):
                good = []
                for row in records:
                    try:
                        good.append(tuple(standardized(row[i], columns[i]) for i in active))
                    except (ArithmeticError, ValueError):
                        pass
                return good

            raw_training = extract(r for r in features[train] if r["group"] not in (outer, inner))
            normalized_training = scale(raw_training)
            if not raw_training or not normalized_training:
                continue
            for test in (conditions if train == "M1" and not inner else (train,)):
                raw_test = extract(r for r in features[test] if r["group"] == (inner or outer))
                normalized_test = scale(raw_test)
                distances = [[] for _ in active]
                if not inner:
                    for point in normalized_test:
                        # Existing canonical fitted row order provides the second component of the tie-break.
                        candidates = [tuple((a - b) * (a - b) for a, b in zip(point, fitted))
                                      for fitted in normalized_training]
                        best = min(enumerate(candidates), key=lambda item: (sum(item[1]), item[0]))[1]
                        for d, square in zip(distances, best):
                            d.append(square)
                for i, (col, field) in enumerate(zip(columns, fields)):
                    values_ = [row[i] for row in raw_training]
                    middle = st.median(values_)
                    deviations = [abs(value - middle) for value in values_]
                    positive = [d for d in deviations if d > 0.]
                    scores, contributions = [], []
                    if i in active:
                        packed = active.index(i)
                        scores = sorted(row[packed] for row in normalized_test)
                        contributions = distances[packed]
                    result.append(dict(training_condition=train, test_condition=test, representation=rep,
                                       transformation=fold["transformation"], outer=outer, inner=inner, field=field,
                                       training_count=len(raw_training), test_count=len(raw_test),
                                       raw_median=middle, raw_mad=st.median(deviations),
                                       minimum_positive_deviation=min(positive, default=None),
                                       denominator=col["denominator"], active=col["active"],
                                       zero_mad_fallback=col["zero_mad_fallback"],
                                       test_z_q01=quantile(scores, .01) if scores else None,
                                       test_z_q50=quantile(scores, .50) if scores else None,
                                       test_z_q99=quantile(scores, .99) if scores else None,
                                       maximum_abs_test_z=max(map(abs, scores), default=None),
                                       median_first_neighbor_squared_contribution=st.median(contributions) if contributions else None,
                                       numerical_failures=len(raw_test) - len(normalized_test)))
    write(folder / "derived_signal_scaling_diagnostics.csv", tuple(result[0]), result)


def trace_2770(folder):
    atom = next(row for row in rows(folder / "derived_signal_features.csv")
                if row["source"] == "9evx_unsharpened" and row["serial"] == "2770")
    positions = {}
    with (folder / "derived_signal_scaling_diagnostics.jsonl").open() as stream:
        for line in stream:
            row = json.loads(line)
            if row["outer"] != "photosystem-ii" or "columns" not in row or row["inner"] or row["failure"]:
                continue
            key = tuple(row[k] for k in ("cohort", "representation", "transformation"))
            positions[key] = {c["feature"]: standardized(float(atom[FEATURE_FIELDS[c["feature"]]]), c)
                              for c in row["columns"] if atom[FEATURE_FIELDS[c["feature"]]]}
    selected = []
    with (folder / "signal_representation_predictions.csv").open() as stream:
        header = next(stream)
        lines = (line for line in stream if ",9evx_unsharpened,2770," in line)
        for row in csv.DictReader(lines, fieldnames=header.strip().split(",")):
            if row["method"] != "knn":
                continue
            key = tuple(row[k] for k in ("cohort", "representation", "transformation"))
            for feature, z_score in positions.get(key, {}).items():
                selected.append(dict(cohort=key[0], representation=key[1], transformation=key[2],
                                     source=atom["source"], serial=atom["serial"], label=atom["element"],
                                     prediction=row["prediction"], feature=feature,
                                     raw=atom[FEATURE_FIELDS[feature]], z_score=z_score))
    write(folder / "9evx-2770-training-only-trace.csv", tuple(selected[0]), selected)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--simulation", action="store_true")
    parser.add_argument("--scaling", action="store_true")
    args = parser.parse_args()
    if args.simulation:
        summarize(args.directory, "signal_ratio_group_results.csv", "signal_ratio_simulation_results.csv")
        paired_simulation(args.directory)
        if args.scaling:
            scaling_simulation(args.directory)
    elif args.scaling:
        trace_2770(args.directory)
    else:
        policies = summarize(args.directory, "signal_representation_group_results.csv", "signal_representation_results.csv")
        paired(args.directory, policies, domain(args.directory))


if __name__ == "__main__":
    main()

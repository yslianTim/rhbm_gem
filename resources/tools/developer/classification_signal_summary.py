"""Summarize fixed-geometry signal recovery and pinned real source variation."""
import argparse
from collections import Counter, defaultdict
import math
from pathlib import Path
import statistics as stats

from classification_study_summary import correlation, quantile, read, write


def grouped_scores(output):
    groups = defaultdict(list)
    key_fields = ("condition", "population", "representation", "transformation", "method", "prior")
    for row in read(output / "signal_condition_group_results.csv"):
        groups[tuple(row[k] for k in key_fields)].append(row)
    results = []
    for key, rows in groups.items():
        total = lambda column: sum(int(row[column]) for row in rows)
        ba = [float(row["ba"]) for row in rows if row["ba"]]
        end = [float(row["end_to_end_ba"]) for row in rows if row["end_to_end_ba"]]
        recalls, per_class = [], {}
        for element in "CNOS":
            tp, supported, pred, assigned = [total(f"{k}_{element}") for k in ("correct", "support", "predicted", "assigned")]
            recall = tp/pred if pred else None
            if recall is not None:
                recalls.append(recall)
            per_class[f"recall_{element}"] = recall
            per_class[f"precision_{element}"] = tp/assigned if assigned else None
            per_class[f"f1_{element}"] = 2*tp/(assigned+pred) if assigned+pred else None
            per_class[f"e2e_recall_{element}"] = tp/supported if supported else None
        results.append(dict(zip(key_fields, key, strict=True), groups=len(ba), generated=total("generated"),
                            complete=total("complete"), eligible=total("eligible"), predicted=total("predicted"),
                            prediction_coverage=total("predicted") / total("generated"),
                            group_mean_ba=stats.mean(ba) if ba else None, worst_group_ba=min(ba) if ba else None,
                            pooled_ba=stats.mean(recalls) if recalls else None,
                            group_mean_end_to_end_ba=stats.mean(end) if end else None, **per_class))
    write(output / "signal_identifiability_results.csv", results)
    by_key = {tuple(row[k] for k in key_fields): row for row in results}
    comparison = []
    for row in results:
        if row["population"] != "estimated" or row["representation"] not in ("F3", "F4"):
            continue
        key = tuple(row[k] for k in key_fields)
        source = [by_key.get((key[0], name, *key[2:]), {}) for name in ("truth-all", "truth-qualified")]
        all_ba, qualified_ba = [x.get("group_mean_ba") for x in source]
        estimate = row["group_mean_ba"]
        comparison.append(dict(condition=key[0], representation=key[2], transformation=key[3], method=key[4],
                               prior=key[5], truth_all_ba=all_ba, truth_qualified_ba=qualified_ba,
                               estimate_ba=estimate, estimate_minus_truth=estimate-qualified_ba if
                               estimate is not None and qualified_ba is not None else None,
                               estimate_end_to_end_ba=row["group_mean_end_to_end_ba"],
                               generated=row["generated"], complete=row["complete"], predicted=row["predicted"]))
    write(output / "signal_truth_estimated_comparison.csv", comparison)


def recovery(output):
    params, radials = defaultdict(list), defaultdict(list)
    for row in read(output / "signal_parameter_recovery.csv"):
        params[row["condition"]].append(row)
    for row in read(output / "signal_response_recovery.csv"):
        radials[row["condition"]].append(row)
    result = []
    for condition, rows in params.items():
        common = dict(condition=condition, generated=len(rows), qualified=sum(r["joint_qualified"] == "1" for r in rows),
                      complete=sum(r["complete"] == "1" for r in rows))
        for name in ("A", "tau", "C", "radial_rmse", "sampled_rmse"):
            key = f"error_{name}"
            if name.endswith("rmse"):
                values = sorted(float(r[name]) for r in radials[condition] if r[name])
                key = name
            else:
                values = sorted(float(r[key]) for r in rows if r[key])
            absolute = sorted(map(abs, values))
            result.append(dict(**common, metric=key, n=len(values), mean_signed=stats.mean(values) if values else None,
                               mae=stats.mean(absolute) if absolute else None,
                               rmse=math.sqrt(stats.mean(v*v for v in values)) if values else None,
                               median_absolute=quantile(absolute, .5), signed_q05=quantile(values,.05),
                               signed_q95=quantile(values,.95), absolute_q95=quantile(absolute,.95)))
    write(output / "signal_recovery_summary.csv", result)
    diagnostics, correlations = [], []
    for condition, rows in params.items():
        for field in ("joint_qualified", "complete", "width_state", "truth_width_state", "conditioning", "reconstruction"):
            for status, count in sorted(Counter(r[field] for r in rows).items()):
                diagnostics.append(dict(condition=condition, field=field, status=status, count=count))
        for a, b in (("A","tau"),("A","C"),("tau","C")):
            pairs = [(float(r[f"error_{a}"]),float(r[f"error_{b}"])) for r in rows if r[f"error_{a}"] and r[f"error_{b}"]]
            x, y = zip(*pairs) if pairs else ((), ())
            correlations.append(dict(condition=condition, parameter_a=a, parameter_b=b, n=len(pairs), pearson=correlation(x,y)))
    write(output / "signal_quality_summary.csv", diagnostics)
    write(output / "signal_parameter_error_correlations.csv", correlations)


def domains(output, inventory):
    features = ("amplitude joint", "width joint", "offset joint", "joint model center height",
                "joint signal gaussian integral", "joint signal charge integral")
    grouped = defaultdict(list)
    for row in read(inventory):
        if row["eligible"] != "1":
            continue
        for feature in features:
            if row[feature]:
                value = float(row[feature])
                for source, element in (("", ""), (row["model_key"], ""), ("", row["true_element"]),
                                        (row["model_key"], row["true_element"])):
                    grouped[feature, source, element].append(value)
    records, variance = [], []
    for (feature, source, element), values in sorted(grouped.items()):
        values.sort()
        records.append(dict(feature=feature, model=source, element=element, n=len(values), mean=stats.mean(values),
                            sd=stats.pstdev(values), q10=quantile(values,.1),
                            median=quantile(values,.5), q90=quantile(values,.9)))
        if source:
            continue
        children = [(k, v) for (f, k, e), v in grouped.items() if f == feature and e == element and k] if element else [
            (e, v) for (f, k, e), v in grouped.items() if f == feature and not k and e]
        overall = stats.mean(values)
        between = sum(len(v)*(stats.mean(v)-overall)**2 for _, v in children) / len(values)
        within = sum(len(v)*stats.pvariance(v) for _, v in children) / len(values)
        variance.append(dict(feature=feature, conditioned_element=element, grouping="source" if element else "element",
                             between_variance=between, within_variance=within, between_fraction=between/(between+within)))
    write(output / "signal_domain_shift_statistics.csv", records)
    write(output / "signal_domain_variance_decomposition.csv", variance)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("real_inventory", type=Path)
    args = parser.parse_args()
    grouped_scores(args.directory)
    recovery(args.directory)
    domains(args.directory, args.real_inventory)

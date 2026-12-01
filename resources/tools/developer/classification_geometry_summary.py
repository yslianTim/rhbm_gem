"""Summarize the geometry study while retaining coverage and dependence by group."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, pstdev

from classification_study_summary import quantile, read, write


def decomposition(root):
    results, paired = [], []
    for path in sorted((root / "decomposition").glob("*/G*")):
        groups = defaultdict(dict)
        for row in read(path / "classification_group_metrics.csv"):
            groups[row["method"], row["prior"]][row["group"]] = row
        reference = path.parent / "G6/classification_group_metrics.csv"
        baseline = {(r["method"], r["prior"], r["group"]): r for r in read(reference)}
        for row in read(path / "classification_metrics.csv"):
            method, prior = row["method"], row["prior"]
            group_rows = groups[method, prior]
            ba = [float(g["balanced_accuracy"]) for g in group_rows.values() if g["balanced_accuracy"]]
            record = dict(cohort=path.parent.name, representation=path.name, **row)
            record.update(group_average_ba=mean(ba) if ba else None, worst_group_ba=min(ba) if ba else None,
                          scored_groups=len(ba), coverage=int(row["predicted"]) / int(row["target"]))
            results.append(record)
            for group, values in group_rows.items():
                before = baseline[method, prior, group]["end_to_end_balanced_accuracy"]
                after = values["end_to_end_balanced_accuracy"]
                paired.append(dict(cohort=path.parent.name, representation=path.name, **values,
                                   end_to_end_delta_vs_g6=float(after) - float(before) if before and after else None))
    write(root / "geometry_decomposition_results.csv", results)
    write(root / "geometry_decomposition_group_results.csv", paired)


def distributions(root):
    counts, labels, values, overlaps = Counter(), Counter(), defaultdict(list), Counter()
    sites = {f"{r['source']}/{r['serial']}": r for r in read(root / "geometry_sites.csv") if r["f6_eligible"] == "1"}
    with (root / "geometry_scatter_points.tsv").open("w") as plot:
        for row in sites.values():
            if row["element"] in ("C", "N", "O", "S"):
                plot.write(f"{row['element']}\t{row['d']}\t{row['S']}\n")
    for row in sites.values():
        element = row["element"]
        for scope, key in (("all", ""), ("source", row["source"]), ("group", row["group"]),
                           ("residue", row["residue"]), ("atom_name", row["atom_name"]),
                           ("structure_category", row["structure_category"]), ("neighbor_count", row["n"])):
            counts[scope, key, element, row["n"]] += 1
            labels[scope, key, row["n"]] += 1
            values[scope, key, element].append(row)
    write(root / "geometry_neighbor_count_statistics.csv",
          (dict(scope=s, key=k, element=e, neighbor_count=n, count=c, element_given_count=c / labels[s, k, n])
           for (s, k, e, n), c in sorted(counts.items())))
    stats = []
    for (scope, key, element), rows in sorted(values.items()):
        for feature in ("S", "d", "n", "S/n", "S/d"):
            v = sorted(float(row[feature]) for row in rows if row[feature])
            stats.append(dict(scope=scope, key=key, element=element, feature=feature, valid=len(v),
                              unavailable=len(rows) - len(v), zeros=v.count(0.),
                              **{f"q{q:02d}": quantile(v, q/100) for q in (0, 1, 10, 25, 50, 75, 90, 99, 100)}))
    write(root / "geometry_feature_statistics.csv", stats)
    write(root / "geometry_element_distribution.csv", [r for r in stats if r["scope"] in ("all", "source", "group")])
    for row in read(root / "geometry_neighbor_agreement.csv"):
        site = sites[f"{row['source']}/{row['sample'].split('/')[1]}"]
        # Fixed spatial bins for descriptive overlap, not for prediction or tuning.
        d_bin, sum_bin = (round(float(site[key]) // .025 * .025, 3) for key in ("d", "S"))
        overlaps[row["cohort"], site["n"], d_bin, sum_bin, row["truth"], row["predicted"]] += 1
    write(root / "geometry_overlap_and_errors.csv",
          (dict(cohort=c, n=n, d_bin=d, sum_bin=s, truth=t, predicted=p, count=v)
           for (c, n, d, s, t, p), v in sorted(overlaps.items())))


def perturbation(root):
    observations, shifts = defaultdict(list), defaultdict(Counter)
    for row in read(root / "geometry_perturbation_group_results.csv"):
        observations[tuple(row[key] for key in ("cohort", "representation", "design", "sigma", "seed"))].append(row)
    for row in read(root / "geometry_perturbation_shifts.csv"):
        if row["role"] == "3":
            shifts[row["sigma"], row["seed"]].update(
                {key: int(row[key]) for key in ("compared", "nearest_identity_changes", "count_changes", "membership_changes")})
    results = []
    for (cohort, rep, design, sigma, seed), rows in observations.items():
        def total(key):
            return sum(int(row[key]) for row in rows if row[key])
        group_ba = [float(row["balanced_accuracy"]) for row in rows if row["balanced_accuracy"]]
        recalls, f1, all_recalls = {}, [], []
        for element in cohort.upper():
            tp, pred, assigned, support = (total(f"{key}_{element}") for key in ("correct", "predicted", "assigned", "support"))
            recalls[f"recall_{element}"] = tp / pred if pred else None
            if pred:
                f1.append(2 * tp / (pred + assigned))
            if support:
                all_recalls.append(tp / support)
        change = shifts[sigma, seed]
        results.append(dict(cohort=cohort, representation=rep, design=design, sigma=sigma, seed=seed,
                            group_average_ba=mean(group_ba) if group_ba else None,
                            worst_group_ba=min(group_ba) if group_ba else None,
                            pooled_ba=mean(v for v in recalls.values() if v is not None),
                            pooled_macro_f1=mean(f1), pooled_end_to_end_ba=mean(all_recalls),
                            coverage=total("predicted") / total("targets"),
                            **{f"recall_{e}": recalls.get(f"recall_{e}") for e in "CNOS"},
                            **{key: change[key] / change["compared"] if change["compared"] else 0
                               for key in ("nearest_identity_changes", "count_changes", "membership_changes")}))
    write(root / "geometry_perturbation_results.csv", results)
    seeds = defaultdict(list)
    for row in results:
        seeds[tuple(row[k] for k in ("cohort", "representation", "design", "sigma"))].append(row)
    write(root / "geometry_perturbation_seed_summary.csv",
          (dict(cohort=k[0], representation=k[1], design=k[2], sigma=k[3], realizations=len(rows),
                mean_group_ba=mean(r["group_average_ba"] for r in rows),
                sd_group_ba=pstdev(r["group_average_ba"] for r in rows))
           for k, rows in seeds.items()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    path = parser.parse_args().directory
    decomposition(path)
    distributions(path)
    perturbation(path)

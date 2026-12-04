"""Select on development reconstructions and evaluate a frozen B4 policy."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import hashlib
from itertools import product
import json
import math
from pathlib import Path
from statistics import median

from metrics import KNOWN, evaluate

M_VALUES = (1, 3, 5, 10, 15)
ALPHAS = (0.01, 0.025, 0.05, 0.075, 0.10)
METHODS = ("quantile", "conformal")
INTEGRATED = "7N8O"
FALLBACK = "6V21"
DEVELOPMENT = ("8DQV", "6CVM")
REGRESSION = ("8DQV", "9EVX", "6CVM")
FINAL = ("8TO5", "9GHE")


def read_rows(folder, name):
    with (folder / (name + ".tsv")).open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def sample_scores(rows, branch, m):
    by_class = {c: sorted(float(row[f"{branch}_{c}_{m}"]) for row in rows
                          if row["truth"] == c and row[f"{branch}_{c}_{m}"]) for c in KNOWN}
    if any(not values or any(v < 0 or not math.isfinite(v) for v in values)
           for values in by_class.values()):
        raise ValueError(f"Missing or invalid calibration scores for {branch} and m={m}")
    return by_class


def quantile(scores, probability):
    """Empirical inverse CDF, with the lower endpoint included."""
    return scores[max(0, math.ceil(probability * len(scores)) - 1)]


def p_value(scores, score):
    return (1 + len(scores) - bisect_left(scores, score)) / (len(scores) + 1)


def ranked_rows(rows, samples, branch, m, masked=False):
    for row in rows:
        winner = row["masked_B3" if masked else "B3"]
        if winner not in KNOWN:
            yield row, winner, None, None
        else:
            values = {c: float(row[f"{branch}_{c}_{m}"]) for c in KNOWN}
            ranks = {c: p_value(samples[c], value) for c, value in values.items()}
            yield row, winner, values, ranks


def decide(winner, compatible):
    if winner == "-":
        return "Unavailable"
    if not compatible:
        return "Unknown"
    return winner if winner in compatible else "Ambiguous"


def prediction(winner, values, ranks, method, alpha, threshold):
    if ranks is None:
        return "Unavailable"
    if method == "quantile":
        return decide(winner, {c for c in KNOWN if values[c] <= threshold[c]})
    return decide(winner, {c for c in KNOWN if ranks[c] > alpha})


def discrimination(group):
    """Rank AUC for maximum compatibility, and OSCR for winner compatibility."""
    valid = [(row["truth"], winner, max(ranks.values()), ranks[winner])
             for row, winner, _, ranks, _ in group if ranks is not None
             and row["truth"] not in ("", "?", "UNKNOWN", "Unknown")]
    known = sum(truth in KNOWN for truth, *_ in valid)
    other = len(valid) - known
    if not known or not other:
        return {"auroc": None, "oscr": None, "scored_known": known, "scored_other": other}

    def area(index, correct_only):
        bins = defaultdict(lambda: [0, 0])
        for truth, winner, *scores in valid:
            box = bins[scores[index]]
            if truth not in KNOWN:
                box[0] += 1
            elif not correct_only or truth == winner:
                box[1] += 1
        false_accepted = 0
        total = 0
        for negatives, positives in (bins[x] for x in sorted(bins)):
            total += (false_accepted + negatives / 2) * positives
            false_accepted += negatives
        return total / (known * other)

    return {"auroc": area(0, False), "oscr": area(1, True), "scored_known": known, "scored_other": other}


def summarize(group):
    known_metrics = evaluate((r["truth"], decision) for r, _, _, _, decision in group)
    known_metrics.update(discrimination(group))
    known_metrics["other_by_element"] = dict(sorted(
        (element, dict(Counter(decision for r, _, _, _, decision in group if r["truth"] == element)))
        for element in {r["truth"] for r, *_ in group}.difference((*KNOWN, "", "?", "UNKNOWN", "Unknown"))))
    known_metrics["sulfur_by_component"] = dict(sorted(
        (component, dict(Counter(decision for r, _, _, _, decision in group
                                if r["truth"] == "S" and r["component"] == component)))
        for component in {r["component"] for r, *_ in group if r["truth"] == "S"}))
    return known_metrics


def classify(scored, samples, method, alpha):
    threshold = {c: quantile(scores, 1 - alpha) for c, scores in samples.items()}
    return [(*row, prediction(row[1], row[2], row[3], method, alpha, threshold)) for row in scored]


def diagnostics(rows):
    values = defaultdict(list)
    for row in rows:
        for branch, cls, m in product(("G", "S", "I"), KNOWN, M_VALUES):
            point = row[f"{branch}_{cls}_{m}"]
            if point:
                values[branch, row["truth"], cls, m].append(float(point))
    return {"_".join(map(str, key)): [len(x), quantile(x, .05), median(x), quantile(x, .95)]
            for key, collection in sorted(values.items()) if (x := sorted(collection))}


def controls(calibration, rows, alpha):
    results = {}
    for key in ("max_score", "margin", "global_distance"):
        direction = 1 if key == "global_distance" else -1
        known = sorted(direction * float(r[key]) for r in calibration if r["truth"] in KNOWN and r[key])
        threshold = quantile(known, 1 - alpha)
        ranked = []
        for row in rows:
            if not row[key]:
                ranked.append((row, row["B3"], None, None, "Unavailable"))
                continue
            score = direction * float(row[key])
            compatibility = p_value(known, score)
            ranks = dict.fromkeys(KNOWN, compatibility)
            ranked.append((row, row["B3"], None, ranks, row["B3"] if score <= threshold else "Unknown"))
        results[key] = summarize(ranked)
    return results


def eligible(metrics):
    return (metrics["known_coverage"] >= .95 and metrics["known_effective_accuracy"] >= .95
            and metrics["known_false_rejection"] <= .05
            and all(metrics["per_class"][c]["recall"] >= .90 for c in KNOWN))


def candidate_key(item):
    metrics = item["development"]
    return (eligible(metrics), metrics["unknown_recall"], metrics["known_effective_accuracy"],
            item["m"] == 3, -item["m"], item["method"] == "quantile", -item["alpha"])


def develop(folder, output):
    sources = {pdb: read_rows(folder, pdb) for pdb in (*REGRESSION, INTEGRATED, FALLBACK)}
    integrated = [r for r in sources[INTEGRATED] if r["branch"] == "integrated"]
    fallback = [r for r in sources[FALLBACK] if r["branch"] == "fallback"]
    combined = [r for key in DEVELOPMENT for r in sources[key]]
    trials = []
    for m in M_VALUES:
        samples = {branch: sample_scores(rows, branch, m) for branch, rows in (
            ("I", integrated), ("G", fallback), ("S", integrated))}
        main = list(ranked_rows(combined, samples["I"], "I", m))
        masked = list(ranked_rows(combined, samples["G"], "G", m, masked=True))
        own_signal = list(ranked_rows(combined, samples["S"], "S", m))
        for method, alpha in product(METHODS, ALPHAS):
            trials.append(dict(m=m, alpha=alpha, method=method,
                               development=summarize(classify(main, samples["I"], method, alpha)),
                               masked_geometry=summarize(classify(masked, samples["G"], method, alpha)),
                               signal_only=summarize(classify(own_signal, samples["S"], method, alpha))))
    selected = max(trials, key=candidate_key)
    m, alpha, method = (selected[key] for key in ("m", "alpha", "method"))
    calibration = {branch: sample_scores(rows, branch, m) for branch, rows in (
        ("I", integrated), ("G", fallback))}
    policy = dict(m=m, alpha=alpha, method=method, development=list(DEVELOPMENT),
                  regression=list(REGRESSION), declared_final=list(FINAL), reference="B3",
                  calibration_sources={"I": INTEGRATED, "G": FALLBACK},
                  calibration_input_sha256={key: hashlib.sha256((folder / f"{key}.tsv").read_bytes()).hexdigest()
                                             for key in (INTEGRATED, FALLBACK)},
                  calibration_sample_sha256=digest(calibration),
                  calibrated_support={b: {c: len(scores) for c, scores in by_class.items()}
                                      for b, by_class in calibration.items()},
                  empirical_thresholds={b: {c: quantile(scores, 1 - alpha) for c, scores in by_class.items()}
                                        for b, by_class in calibration.items()},
                  selection="Prefer satisfying all known-element targets on pooled development, maximize Other recall, "
                            "then known effective accuracy, then m=3 or smaller m, empirical quantile, and lower alpha")
    (output / "policy.json").write_text(json.dumps(policy, indent=2) + "\n")
    comparisons = dict(selected=selected, trials=trials, development_controls=controls(integrated, combined, alpha),
                       distributions={key: diagnostics(rows) for key, rows in sources.items()},
                       runtime={key: json.loads((folder / f"{key}.time.json").read_text()) for key in sources})
    (output / "development.json").write_text(json.dumps(comparisons, separators=(",", ":")) + "\n")
    print(json.dumps(policy, indent=2))
    print({x: selected["development"][x] for x in ("known_effective_accuracy", "unknown_recall", "auroc", "oscr")})


def validate(folder, output, policy_path, names):
    policy = json.loads(policy_path.read_text())
    if not set(names).issubset(set(policy["declared_final"] + policy["regression"])):
        raise ValueError("Unexpected validation dataset")
    m, alpha, method = (policy[key] for key in ("m", "alpha", "method"))
    inputs = policy["calibration_sources"]
    for source, expected in policy["calibration_input_sha256"].items():
        if hashlib.sha256((folder / f"{source}.tsv").read_bytes()).hexdigest() != expected:
            raise ValueError(f"Calibration input changed for {source}")
    samples = {branch: sample_scores(
        [r for r in read_rows(folder, source) if r["branch"] == ("integrated" if branch == "I" else "fallback")],
        branch, m) for branch, source in inputs.items()}
    if digest(samples) != policy["calibration_sample_sha256"]:
        raise ValueError("Frozen calibration provenance changed")

    summaries, combined, combined_masked = {}, [], []
    for name in names:
        rows = read_rows(folder, name)
        decisions = []
        for state, branch in (("integrated", "I"), ("fallback", "G"), ("unavailable", "G")):
            scored = ranked_rows((r for r in rows if r["branch"] == state), samples[branch], branch, m)
            decisions.extend(classify(scored, samples[branch], method, alpha))
        masked = classify(ranked_rows((r for r in rows if r["branch"] == "integrated"),
                                      samples["G"], "G", m, masked=True), samples["G"], method, alpha)
        decisions.sort(key=lambda entry: int(entry[0]["serial"]))
        snapshot = summarize(decisions)
        strata = {key: summarize([x for x in decisions if applies(x[0])]) for key, applies in (
            ("integrated", lambda r: r["branch"] == "integrated"), ("fallback", lambda r: r["branch"] == "fallback"),
            ("width_bound", lambda r: r["boundary"] in ("1", "2")),
            ("width_interior", lambda r: r["boundary"] == "0"))}
        summaries[name] = dict(B4=snapshot, B3=evaluate(
            (r["truth"], r["B3"] if r["B3"] in KNOWN else "Unavailable") for r in rows),
            strata=strata, masked_geometry_diagnostic=summarize(masked),
            distributions=diagnostics(rows),
            runtime=json.loads((folder / f"{name}.time.json").read_text()))
        combined.extend(decisions)
        combined_masked.extend(masked)
        with (output / f"{name}.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("atom_serial", "branch", "knn_candidate", "decision", "compatible_classes",
                             "score_C", "score_N", "score_O", "p_C", "p_N", "p_O"))
            for r, winner, values, ranks, decision in decisions:
                branch = "I" if r["branch"] == "integrated" else "G"
                compatible = [c for c in KNOWN if ranks is not None and (
                    ranks[c] > alpha if method == "conformal"
                    else values[c] <= policy["empirical_thresholds"][branch][c])]
                writer.writerow((r["serial"], r["branch"], winner, decision, ",".join(compatible),
                                 *(values[c] if values else "" for c in KNOWN),
                                 *(ranks[c] if ranks else "" for c in KNOWN)))
    summaries["combined"] = dict(B4=summarize(combined), B3=evaluate(
        (row["truth"], winner if winner in KNOWN else "Unavailable") for row, winner, *_ in combined),
        masked_geometry_diagnostic=summarize(combined_masked))
    summaries["policy_file_sha256"] = hashlib.sha256(policy_path.read_bytes()).hexdigest()
    (output / "validation.json").write_text(json.dumps(summaries, separators=(",", ":")) + "\n")
    print(summaries["combined"]["B4"]["matrix"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("develop", "validate"))
    parser.add_argument("scores", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--policy", type=Path)
    parser.add_argument("--datasets", nargs="+")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.mode == "develop":
        develop(args.scores, args.output)
    else:
        if not args.policy or not args.datasets:
            parser.error("validate requires --policy and --datasets")
        validate(args.scores, args.output, args.policy, args.datasets)

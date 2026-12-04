"""Qualify rejection on the three fixed Protein reconstructions."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
from itertools import product
import json
from math import log
from pathlib import Path

from calibrate import (ALPHAS, FALLBACK, INTEGRATED, METHODS, M_VALUES, REGRESSION,
                       p_value, quantile, read_rows, sample_scores, summarize)
from metrics import KNOWN, evaluate

THRESHOLDS = {
    "closed_accuracy": (">=", 95), "closed_balanced_accuracy": (">=", 95),
    "known_coverage": (">=", 95), "known_effective_accuracy": (">=", 95),
    "recall_C": (">=", 90), "recall_N": (">=", 90), "recall_O": (">=", 90),
    "s_unknown_recall": (">=", 85), "unknown_recall": (">=", 85),
    "unknown_false_acceptance": ("<=", 15), "known_false_rejection": ("<=", 5),
}
REFINED_ALPHAS = tuple(i / 1000 for i in range(55, 100, 5) if i != 75)


def count_metrics(result, closed, sulfur):
    cno = result["matrix"][:3]
    correct = sum(cno[c][c] for c in range(3))
    closed_correct = sum(closed[c][c] for c in range(3))
    closed_macro = sum(Fraction(closed[c][c], sum(closed[c])) for c in range(3)) / 3
    accepted = sum(sum(row[:3]) for row in cno)
    known, other = result["known"], result["other"]
    unknown = sum(row[3] for row in cno)
    counts = dict(closed_accuracy=(closed_correct, known),
                  closed_balanced_accuracy=(closed_macro.numerator, closed_macro.denominator),
                  known_coverage=(accepted, known), known_effective_accuracy=(correct, known),
                  known_false_rejection=(unknown, known), known_abstention=(known - accepted, known),
                  s_unknown_recall=sulfur, unknown_recall=(result["matrix"][3][3], other),
                  unknown_false_acceptance=(sum(result["matrix"][3][:3]), other))
    counts.update({f"recall_{label}": (cno[c][c], sum(cno[c])) for c, label in enumerate(KNOWN)})
    checks = {}
    for metric, (operator, threshold) in THRESHOLDS.items():
        numerator, denominator = counts[metric]
        checks[metric] = bool(denominator) and (
            numerator * 100 >= threshold * denominator if operator == ">="
            else numerator * 100 <= threshold * denominator)
    return dict(counts=counts, checks=checks, passes=all(checks.values()))


def detail(rows, candidates, decisions, ranks=None):
    pairs = [(row["truth"], decision) for row, decision in zip(rows, decisions, strict=True)]
    result = evaluate(pairs) if ranks is None else summarize([
        (row, winner, None, rank, decision)
        for row, winner, rank, decision in zip(rows, candidates, ranks, decisions, strict=True)])
    closed = evaluate((row["truth"], winner if winner in KNOWN else "Unavailable")
                      for row, winner in zip(rows, candidates, strict=True))["matrix"]
    sulfur = [decision for truth, decision in pairs if truth == "S"]
    result.update(count_metrics(result, closed, (sulfur.count("Unknown"), len(sulfur))))
    result.update(closed_matrix=closed, elements=dict(Counter(truth for truth, _ in pairs)))
    assert result["excluded"] == 0 and sum(map(sum, result["matrix"])) == len(rows)
    return result


class Benchmark:
    """Bitsets keep full per-atom decisions during a threshold sweep."""

    def __init__(self, rows):
        self.groups = {}
        self.closed = {}
        all_rows = sum(map(len, rows.values()))
        self.rows = [row for group in rows.values() for row in group]
        self.candidates = [row["B3"] for row in self.rows]
        self.winners = [bits(self.candidates, c) for c in KNOWN]
        self.unavailable = (1 << all_rows) - 1
        for winner in self.winners:
            self.unavailable ^= winner
        self.truth = [row["truth"] for row in self.rows]
        truth_masks = [bits(self.truth, c) for c in KNOWN]
        truth_masks.append(((1 << all_rows) - 1) ^ (truth_masks[0] | truth_masks[1] | truth_masks[2]))
        sulfur = bits(self.truth, "S")
        scopes = {}
        offset = 0
        for name, group in rows.items():
            scopes[name] = len(group), offset
            offset += len(group)
        for name, (size, start) in (*scopes.items(), ("pooled", (all_rows, 0))):
            scope = ((1 << size) - 1) << start
            self.groups[name] = [scope & truth for truth in truth_masks], scope & sulfur
            self.closed[name] = [[(mask & candidate).bit_count()
                                  for candidate in (*self.winners, 0, 0, self.unavailable)]
                                 for mask in self.groups[name][0]]

    def check(self, compatible, unavailable=None):
        if unavailable is None:
            unavailable = self.unavailable
        decided = [winner & match & ~unavailable for winner, match in zip(self.winners, compatible)]
        any_compatible = compatible[0] | compatible[1] | compatible[2]
        unknown = ~(any_compatible | unavailable)
        ambiguous = any_compatible & ~(decided[0] | decided[1] | decided[2] | unavailable)
        predictions = (*decided, unknown, ambiguous, unavailable)
        summaries = {}
        for name, (truth, sulfur) in self.groups.items():
            matrix = [[(expected & actual).bit_count() for actual in predictions] for expected in truth]
            result = dict(matrix=matrix, known=sum(t.bit_count() for t in truth[:3]), other=truth[3].bit_count())
            result.update(count_metrics(result, self.closed[name], ((sulfur & unknown).bit_count(), sulfur.bit_count())))
            summaries[name] = result
        return summaries


def bits(labels, match):
    return pack(label == match for label in labels)


def pack(flags):
    encoded = bytearray()
    cell = 0
    for i, flag in enumerate(flags, 1):
        cell |= int(flag) << ((i - 1) % 8)
        if i % 8 == 0:
            encoded.append(cell)
            cell = 0
    if cell:
        encoded.append(cell)
    return int.from_bytes(encoded, "little")


def compatibility(benchmark, calibration, branch, m, alphas=ALPHAS):
    slots = [tuple(float(row[f"{branch}_{c}_{m}"]) for row in benchmark.rows) for c in KNOWN]
    samples = sample_scores(calibration, branch, m)
    ranks = [tuple(p_value(samples[c], score) for score in scores) for c, scores in zip(KNOWN, slots)]
    results = {}
    for alpha in alphas:
        limits = [quantile(samples[c], 1 - alpha) for c in KNOWN]
        results["quantile", alpha] = tuple(pack(score <= limit for score in scores)
                                           for scores, limit in zip(slots, limits))
        results["conformal", alpha] = tuple(pack(rank > alpha for rank in values) for values in ranks)
    return results


def trial(benchmark, compatible, unavailable=None, **policy):
    result = benchmark.check(compatible, unavailable)
    return dict(policy=policy, result=result, passes=all(entry["passes"] for entry in result.values()))


def joint_trials(benchmark, integrated, features):
    chains = {r["serial"]: r["chain"] for r in features}
    partitions = {chain: [r for r in integrated if chains[r["serial"]] == chain] for chain in ("A", "B")}
    assert sum(map(len, partitions.values())) == len(integrated)
    for primary, secondary in (("A", "B"), ("B", "A")):
        def first_layer(view, m):
            samples = sample_scores(partitions[primary], view, m)
            return {c: [[p_value(samples[c], float(r[f"{view}_{c}_{m}"])) for r in rows]
                        for rows in (partitions[secondary], benchmark.rows)] for c in KNOWN}

        fits_i = {m: first_layer("I", m) for m in M_VALUES}
        fits_g = {m: first_layer("G", m) for m in M_VALUES}
        for mi, mg in product(M_VALUES, repeat=2):
            cal, queries = {}, {}
            for c in KNOWN:
                cal[c] = sorted(-log(min(i, g)) for r, i, g in zip(partitions[secondary],
                                fits_i[mi][c][0], fits_g[mg][c][0]) if r["truth"] == c)
                queries[c] = [p_value(cal[c], -log(min(i, g))) for i, g in zip(fits_i[mi][c][1], fits_g[mg][c][1])]
            for alpha in ALPHAS:
                masks = tuple(pack(p > alpha for p in queries[c]) for c in KNOWN)
                yield trial(benchmark, masks, view="joint-min", m_i=mi, m_g=mg, method="conformal",
                            alpha=alpha, primary=primary, secondary=secondary)


def rank(entry):
    failures, shortfalls = 0, []
    for result in entry["result"].values():
        for metric, (operator, threshold) in THRESHOLDS.items():
            numerator, denominator = result["counts"][metric]
            value = Fraction(numerator * 100, denominator)
            shortfall = (threshold - value) if operator == ">=" else (value - threshold)
            failures += shortfall > 0
            shortfalls.append(max(0, shortfall))
    def values(metric):
        return [Fraction(*result["counts"][metric]) for result in entry["result"].values()]
    policy = entry["policy"]
    return (failures, max(shortfalls), sum(shortfalls), policy["m_i"] is not None and policy["m_g"] is not None,
            policy["method"] != "quantile", -min(values("known_effective_accuracy")),
            -min(values("s_unknown_recall")), values("known_false_rejection")[-1],
            policy["m_i"] or 0, policy["m_g"] or 0, policy["alpha"], policy["view"])


def audit_width(benchmark, p0, integrated, fallback, output):
    official = {name: read_rows(p0 / "features", name) for name in REGRESSION}
    known_by_group = dict(zip(REGRESSION, ([r for r in rows if r["width_boundary"] != "0"]
                                           for rows in official.values())))
    bound_counts = {name: len(group) for name, group in known_by_group.items()}
    assert all(r["element"] in KNOWN for group in known_by_group.values() for r in group)
    bound_counts["pooled"] = sum(bound_counts.values())
    fixed = [json.loads((p0.parent / phase / file).read_text())["trials"] for phase, file in (
        ("p1", "sweep.json"), ("p2", "sweep.json"), ("p2", "refine.json"), ("p2", "joint.json"))]
    potentially_repairable = []
    for entry in (item for group in fixed for item in group):
        if all(all(r["checks"][k] for k in ("s_unknown_recall", "unknown_recall", "unknown_false_acceptance"))
               and 100 * (r["counts"]["known_effective_accuracy"][0] + bound_counts[name])
               >= 95 * r["counts"]["known_effective_accuracy"][1] for name, r in entry["result"].items()):
            potentially_repairable.append(entry)
    # W0 retains the frozen B4 and nearest dual-view control. W1 uses Geometry compatibility
    # only on bound widths. W2 leaves all bound widths unavailable, in the original denominator.
    variants = []
    bound = pack(row["boundary"] in ("1", "2") for row in benchmark.rows)
    controls = [dict(view="I", m_i=1, m_g=None, method="conformal", alpha=.10), fixed[1][0]["policy"]]
    controls.extend(entry["policy"] for entry in potentially_repairable)
    for policy in controls:
        assert policy["view"] in ("I", "G", "min", "max"), "Joint repair requires its joint compatibility masks"
        method, alpha = policy["method"], policy["alpha"]
        mi, mg = policy["m_i"], policy["m_g"]
        geometry = compatibility(benchmark, fallback, "G", mg or 1, (alpha,))[method, alpha]
        inc = compatibility(benchmark, integrated, "I", mi or 1, (alpha,))[method, alpha]
        base = {"I": inc, "G": geometry, "min": tuple(i & g for i, g in zip(inc, geometry)),
                "max": tuple(i | g for i, g in zip(inc, geometry))}[policy["view"]]
        variants.append(trial(benchmark, base, reliability="W0", **policy))
        variants.append(trial(benchmark, tuple((i & ~bound) | (g & bound) for i, g in zip(base, geometry)),
                              reliability="W1", **policy))
        variants.append(trial(benchmark, base, benchmark.unavailable | bound, reliability="W2", **policy))
    audit = {}
    with (output.parent / "width-bound.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(("dataset", "serial", "truth", "bound", "B3", "B4", "magnitude", "width", "charge",
                         *(f"{view}_{c}_1" for view, c in product(("G", "I"), KNOWN))))
        for name, features in official.items():
            scored = read_rows(p0 / "scores", name)
            with (p0 / "b4" / f"{name}.csv").open() as frozen:
                decisions = list(csv.DictReader(frozen))
            strata = {"0": [], "1": [], "2": []}
            for feat, row, pred in zip(features, scored, decisions, strict=True):
                assert feat["serial"] == row["serial"] == pred["atom_serial"]
                code = feat["width_boundary"]
                strata[code].append((row["truth"], pred["decision"]))
                if code != "0":
                    writer.writerow((name, row["serial"], row["truth"], code, row["B3"], pred["decision"],
                                     feat["magnitude"], feat["width"], feat["charge"],
                                     *(row[f"{view}_{c}_1"] for view, c in product(("G", "I"), KNOWN))))
            audit[name] = {code: dict(metrics=evaluate(pairs), truth=dict(Counter(t for t, _ in pairs)))
                           for code, pairs in strata.items()}
    return dict(variants=variants, strata=audit, potential_repairs=len(potentially_repairable),
                qualified=sum(entry["passes"] for entry in variants))


def local_trials(benchmark, calibration, fallback):
    fits = {(branch, m): compatibility(benchmark, calibration if branch.startswith("I") else fallback, branch, m)
            for branch, m in product(("I5", "I15", "G5", "G15", "I", "G"), M_VALUES)}
    trials = [trial(benchmark, masks, view=view, m_i=m if view.startswith("I") else None,
                    m_g=m if view.startswith("G") else None, method=method, alpha=alpha)
              for (view, m), by_key in fits.items() if len(view) > 1
              for (method, alpha), masks in by_key.items()]
    if any(entry["passes"] for entry in trials):
        return trials
    for first, second in product(("I5", "I15", "I"), ("G5", "G15", "G")):
        if (first, second) == ("I", "G"):
            continue
        for mi, mg, method, alpha in product(M_VALUES, M_VALUES, METHODS, ALPHAS):
            inc, geo = fits[first, mi][method, alpha], fits[second, mg][method, alpha]
            trials.append(trial(benchmark, tuple(i & g for i, g in zip(inc, geo)), view=f"min-{first}-{second}",
                                m_i=mi, m_g=mg, method=method, alpha=alpha))
    return trials


def refined_calibration(benchmark, integrated, fallback, features, phase):
    chains = {r["serial"]: r["chain"] for r in features}
    sources = {"7N8O": integrated, "6V21": fallback}
    sources.update({f"7N8O-{c}": [r for r in integrated if chains[r["serial"]] == c] for c in "AB"})
    alphas = ALPHAS if phase == "p4-source" else tuple(sorted(set((*ALPHAS, .015, .02, .035, .04, .06, .08, .09))))
    integrated_sources = ("7N8O", "7N8O-A", "7N8O-B") if phase == "p4-source" else ("7N8O",)
    geometry_sources = tuple(sources) if phase == "p4-source" else ("7N8O", "6V21")
    all_i = {(source, m): compatibility(benchmark, sources[source], "I", m, alphas)
             for source, m in product(integrated_sources, M_VALUES)}
    all_g = {(source, m): compatibility(benchmark, sources[source], "G", m, alphas)
             for source, m in product(geometry_sources, M_VALUES)}
    if phase == "p4-source":
        for view, fits in (("I", all_i), ("G", all_g)):
            for (source, m), fit in fits.items():
                if (view, source) in (("I", "7N8O"), ("G", "6V21")):
                    continue
                for (method, alpha), masks in fit.items():
                    yield trial(benchmark, masks, view=view, m_i=m if view == "I" else None,
                                m_g=m if view == "G" else None, method=method, alpha=alpha,
                                source_i=source if view == "I" else None, source_g=source if view == "G" else None)
    for (si, mi), (sg, mg) in product(all_i, all_g):
        for method, ai in product(METHODS, alphas):
            for ag in ((ai,) if phase == "p4-source" else alphas):
                if (si, sg) == ("7N8O", "6V21") and ai == ag:
                    continue
                inc, geo = all_i[si, mi][method, ai], all_g[sg, mg][method, ag]
                yield trial(benchmark, tuple(i & g for i, g in zip(inc, geo)), view="min", m_i=mi, m_g=mg,
                            method=method, alpha=ai, alpha_g=ag, source_i=si, source_g=sg)


def baselines(folder, rows):
    regression = {name: read_rows(folder / "closed", name) for name in REGRESSION}
    frozen = {}
    for name in REGRESSION:
        with (folder / "b4" / (name + ".csv")).open() as stream:
            frozen[name] = list(csv.DictReader(stream))
        assert [(r["serial"], r["truth"], r["B3"]) for r in regression[name]] == [
            (r["serial"], r["truth"], r["B3"]) for r in rows[name]]
        assert [(r["atom_serial"], r["knn_candidate"]) for r in frozen[name]] == [
            (r["serial"], r["B3"]) for r in rows[name]]
    result = {}
    for name in (*REGRESSION, "pooled"):
        selection = REGRESSION if name == "pooled" else (name,)
        target = [r for label in selection for r in regression[label]]
        result[name] = {}
        for policy in ("B0", "B1", "B2", "B3"):
            original = [row[policy] for row in target]
            decision = [{"S": "Unknown", "-": "Unavailable"}.get(value, value) for value in original]
            result[name][policy] = detail(target, original, decision)
        decisions = [r for label in selection for r in frozen[label]]
        result[name]["B4"] = detail(target, [r["knn_candidate"] for r in decisions],
                                    [r["decision"] for r in decisions],
                                    [{c: float(r[f"p_{c}"]) for c in KNOWN} for r in decisions])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("p0", "p1", "p2", "p2-refine", "p2-joint", "p3-width", "p3-local",
                                          "p4-source", "p4-alpha"))
    parser.add_argument("p0", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    scores = args.p0.parent / "p3" / "scores" if args.phase == "p3-local" else args.p0 / "scores"
    rows = {name: read_rows(scores, name) for name in REGRESSION}
    if args.phase == "p0":
        result = baselines(args.p0, rows)
    else:
        benchmark = Benchmark(rows)
        integrated = read_rows(scores, INTEGRATED)
        fallback = read_rows(scores, FALLBACK)
        assert all(r["branch"] == "integrated" for r in benchmark.rows + integrated)
        assert all(r["branch"] == "fallback" for r in fallback)
        alphas = tuple(i / 1000 for i in range(11, 25)) if args.phase == "p2-refine" else ALPHAS
        if args.phase == "p3-width":
            args.output.parent.mkdir(parents=True, exist_ok=True)
            result = audit_width(benchmark, args.p0, integrated, fallback, args.output)
            args.output.write_text(json.dumps(result, separators=(",", ":")) + "\n")
            print(args.phase, len(result["variants"]), result["qualified"], result["potential_repairs"])
            return
        if args.phase.startswith("p4-"):
            trials = list(refined_calibration(benchmark, integrated, fallback, read_rows(args.p0 / "features", INTEGRATED),
                                              args.phase))
        elif args.phase == "p3-local":
            trials = local_trials(benchmark, integrated, fallback)
        elif args.phase == "p2-joint":
            trials = list(joint_trials(benchmark, integrated, read_rows(args.p0 / "features", INTEGRATED)))
        else:
            fits_i = {m: compatibility(benchmark, integrated, "I", m, alphas) for m in M_VALUES}
            trials = [trial(benchmark, masks, view="I", m_i=m, m_g=None, method=method, alpha=alpha)
                      for m, fits in fits_i.items() for (method, alpha), masks in fits.items()]
        if args.phase == "p1" and not any(entry["passes"] for entry in trials):
            for m in M_VALUES:
                for (method, alpha), masks in compatibility(benchmark, integrated, "I", m, REFINED_ALPHAS).items():
                    trials.append(trial(benchmark, masks, view="I", m_i=m, m_g=None, method=method, alpha=alpha))
        if args.phase in ("p2", "p2-refine"):
            fits_g = {m: compatibility(benchmark, fallback, "G", m, alphas) for m in M_VALUES}
            trials = ([trial(benchmark, masks, view="G", m_i=None, m_g=m, method=method, alpha=alpha)
                       for m, fits in fits_g.items() for (method, alpha), masks in fits.items()]
                      if args.phase == "p2" else [])
            if not any(entry["passes"] for entry in trials):
                views = ("min", "max") if args.phase == "p2" else ("min",)
                for view in views:
                    for mi, mg, method, alpha in product(M_VALUES, M_VALUES, METHODS, alphas):
                        first, second = fits_i[mi][method, alpha], fits_g[mg][method, alpha]
                        combined = tuple((a & b) if view == "min" else (a | b) for a, b in zip(first, second))
                        trials.append(trial(benchmark, combined, view=view, m_i=mi, m_g=mg, method=method, alpha=alpha))
                    if any(entry["passes"] for entry in trials):
                        break
        trials.sort(key=rank)
        result = dict(thresholds=THRESHOLDS, trials=trials, qualified=sum(e["passes"] for e in trials))
        print(args.phase, len(trials), result["qualified"], trials[0]["policy"], rank(trials[0])[:3])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()

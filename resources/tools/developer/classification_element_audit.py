#!/usr/bin/env python3
"""Evaluate chemistry and dependence using evidence from existing classification runs."""

import argparse
from collections import Counter, defaultdict
from contextlib import closing
import json
from pathlib import Path
import sqlite3
import statistics

from classification_element_evidence import ratio, read_csv, write_csv


ELEMENTS = {6: "C", 7: "N", 8: "O", 16: "S"}
STANDARD = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())


def environment(element, residue, atom, component_type):
    if element == "O" and residue == "HOH":
        return "water"
    if "peptide linking" not in (component_type or "").lower() or residue not in STANDARD:
        return "ligand-or-other"
    if element == "C":
        if atom == "C":
            return "backbone-carbonyl"
        if atom == "CA":
            return "alpha"
        if (residue in {"PHE", "TYR", "TRP", "HIS"} and atom != "CB") or (
                residue, atom) in {("ASN", "CG"), ("ASP", "CG"), ("GLN", "CD"), ("GLU", "CD"), ("ARG", "CZ")}:
            return "aromatic-or-other"
        return "other-aliphatic"
    if element == "N":
        if atom == "N":
            return "backbone-proline" if residue == "PRO" else "backbone-amide"
        if (residue, atom) in {("ASN", "ND2"), ("GLN", "NE2")}:
            return "sidechain-amide"
        if (residue, atom) in {("LYS", "NZ"), ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2")}:
            return "basic-sidechain"
        if (residue, atom) in {("HIS", "ND1"), ("HIS", "NE2"), ("TRP", "NE1")}:
            return "aromatic"
    if element == "O":
        if atom in {"O", "OXT"}:
            return "backbone-carbonyl"
        if (residue, atom) in {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}:
            return "sidechain-carboxyl"
        return "sidechain-hydroxyl-or-other"
    if element == "S":
        if (residue, atom) == ("CYS", "SG"):
            return "cysteine"
        if (residue, atom) == ("MET", "SD"):
            return "methionine"
    return "unknown-or-other"


def load_metadata(manifest, universe):
    metadata, chains = {}, defaultdict(lambda: defaultdict(set))
    for source in json.loads(manifest.read_text())["sources"]:
        key = source["model_key"]
        database = (manifest.parent / source["database"]).resolve()
        with closing(sqlite3.connect(f"{database.as_uri()}?mode=ro", uri=True)) as connection:
            atoms = connection.execute(
                """SELECT serial_id, chain_id, sequence_id, component_id, atom_id, element, c.type
                   FROM model_atom a LEFT JOIN model_component c USING (key_tag, component_key)
                   WHERE a.key_tag=? AND a.is_selected=1 AND a.element IN (6, 7, 8, 16)""", (key,))
            for serial, chain, position, residue, atom, number, kind in atoms:
                element = ELEMENTS[number]
                geometry = environment(element, residue, atom, kind)
                metadata[key, str(serial)] = (element, geometry, chain, position, residue, atom)
                if universe == "D-APF" and position > 0 and "peptide linking" in (kind or "").lower():
                    chains[key, chain][position].add(residue)
    return metadata, chains


def site_alignment(reference, sequence):
    """Return residue-identical matches present in all optimal global alignments."""
    def scores(a, b):
        grid = [[-2 * j for j in range(len(b) + 1)]]
        for i, residue in enumerate(a, 1):
            row = [-2 * i]
            previous = grid[-1]
            for j, other in enumerate(b, 1):
                row.append(max(previous[j] - 2, row[j - 1] - 2, previous[j - 1] + (2 if residue == other else -1)))
            grid.append(row)
        return grid

    positions = list(reference)
    a, b = list(reference.values()), list(sequence.values())
    forward, backward = scores(a, b), scores(a[::-1], b[::-1])
    n, m = len(a), len(b)
    optimum = forward[-1][-1]
    mapping = {}
    for i, position in enumerate(sequence):
        partners = [j for j in range(n) if forward[j][i] + (2 if a[j] == b[i] else -1)
                    + backward[n - j - 1][m - i - 1] == optimum]
        gap = any(forward[j][i] - 2 + backward[n - j][m - i - 1] == optimum for j in range(n + 1))
        if not gap and len(partners) == 1 and a[partners[0]] == b[i]:
            mapping[position] = positions[partners[0]]
    if len(mapping) < 0.85 * min(n, m):
        raise ValueError("Could not verify homologous apoferritin sequence alignment")
    return mapping


def map_sites(atoms, chains):
    sequences = {key: {position: next(iter(residues)) for position, residues in sorted(chain.items())
                       if len(residues) == 1}
                 for key, chain in chains.items()}
    reference = sequences["8rqb_unsharpened", "A"]
    maps = {key: site_alignment(reference, sequence) for key, sequence in sequences.items()}
    sites = {}
    for (source, serial), (element, chemistry, chain, sequence, residue, atom) in atoms.items():
        position = maps.get((source, chain), {}).get(sequence)
        if position is not None and residue == sequences[source, chain][sequence] and residue in STANDARD:
            sites[source, serial] = f"{position}/{residue}/{atom}"
    return sites


def prior_predictions(previous):
    for folder, keep in (
        ("apoferritin-grouped-validation", {"F1", "F5"}),
        ("relative-parameters", {"Y2"}),
        ("bounded-response", {"Y0", "Y1", "Y5"}),
    ):
        for row in read_csv(previous / folder / "signal_representation_predictions.csv"):
            if row["representation"] in keep and (row["method"] == "knn" or (
                    row["representation"] in {"Y2", "Y5"} and row["method"].startswith("regularized-"))):
                yield ("D-APF", row["cohort"], row["group"], row["representation"],
                       row["method"], row["prior"], row["transformation"], row)
    for row in read_csv(previous / "external-validation/results-final/external_predictions.csv"):
        classifiers = {"V-F1": "F1", "V-F3": "Y0", "V-F5": "F5", "V-Y1": "Y1", "V-Y2": "Y2", "V-Y5": "Y5"}
        if row["policy"] in classifiers:
            yield ("V-Historical", row["task"], row["family"], classifiers[row["policy"]],
                   "knn", "frozen", "frozen", row)


def confusion(previous, output, atoms, training, common, qualified):
    matrix, strata, eligible = defaultdict(Counter), defaultdict(Counter), Counter()
    for universe, task, group, representation, method, prior, transform, row in prior_predictions(previous):
        identity = row["source"], row["serial"]
        truth, prediction = row["element"], row["prediction"]
        available = row.get("eligible", row.get("complete")) == "1"
        if not prediction:
            prediction = ("joint-unqualified" if identity[0] in qualified and not qualified[identity[0]]
                          and representation != "F1" else "numerical-failure" if available else "feature-unavailable")
        chemistry = atoms[identity][1] if identity in atoms else "unknown-or-other"
        for held in (group, "pooled"):
            for region in (("end-to-end", "common-qualified") if identity in common else ("end-to-end",)):
                key = universe, task, held, region, representation, transform, method, prior
                matrix[key][truth, prediction] += 1
                eligible[key, truth] += available
                strata[key, truth, chemistry][prediction] += 1

    header = ("cohort", "task", "group", "population", "representation", "transformation", "method", "prior")
    raw, normalized, metrics = [], [], []
    for key, cell in sorted(matrix.items()):
        rows, cols = Counter(), Counter()
        task = key[1]
        for (truth, prediction), n in cell.items():
            rows[truth] += n
            cols[prediction] += n
        categories = (*task, "joint-unqualified", "feature-unavailable", "numerical-failure")
        for truth in task:
            predicted = sum(cell[truth, label] for label in task)
            correct = cell[truth, truth]
            metrics.append((*key, truth, rows[truth], eligible[key, truth], predicted, cols[truth], correct,
                            cols[truth] - correct, rows[truth] - correct, ratio(correct, rows[truth]),
                            ratio(correct, cols[truth]), ratio(2 * correct, rows[truth] + cols[truth]),
                            ratio(predicted, rows[truth])))
            for prediction in categories:
                n = cell[truth, prediction]
                raw.append((*key, truth, prediction, n))
                normalized.append((*key, truth, prediction, ratio(n, rows[truth]), ratio(n, cols[prediction])))
    write_csv(output / "element_confusion_counts.csv", (*header, "truth", "prediction", "count"), raw)
    write_csv(output / "element_confusion_normalized.csv",
              (*header, "truth", "prediction", "row_fraction", "column_fraction"), normalized)
    write_csv(output / "element_identifiability_results.csv",
              (*header, "element", "support", "eligible", "predicted", "assigned", "correct", "false_positive",
               "false_negative", "recall", "precision", "f1", "coverage"), metrics)
    write_csv(output / "element_environment_confusion.csv", (*header, "element", "environment", "training_support",
              "prediction", "count"), ((*key, training[key[-2:]], prediction, n)
                                       for key, cell in sorted(strata.items()) for prediction, n in cell.items()))


def feature_distributions(previous, output):
    groups, pairs, quality = defaultdict(list), defaultdict(list), {}
    for universe, folder in (("D-APF", previous / "relative-parameters"),
                             ("V-Historical", previous / "external-validation/results-final/external-audit")):
        for row in read_csv(folder / "derived_signal_features.csv"):
            quality[row["source"], row["serial"]] = (
                row["width_boundary"], row["A"] == "0", row["joint_qualified"])
        values = defaultdict(dict)
        for file, columns in (("relative_signal_feature_availability.csv", ("R_A", "R_tau", "R_Cg")),
                              ("bounded_joint_response_features.csv", ("R_M", "B_integral"))):
            path = folder / file
            if not path.is_file():
                path = previous / "bounded-response" / file
            for row in read_csv(path):
                identity = row["source"], row["serial"]
                strata = quality.get(identity, ("unknown", False, "0"))
                for column in columns:
                    if row[column]:
                        val = float(row[column])
                        groups[universe, row["parent"], row["source"], row["element"], column, *strata].append(val)
                        values[row["parent"], row["element"], identity][column] = val
        for (parent, element, _), row in values.items():
            for i, (first, a) in enumerate(row.items()):
                for second, b in list(row.items())[i + 1:]:
                    pairs[universe, parent, element, first, second].append((a, b))
    rows = []
    for key, data in sorted(groups.items()):
        median = statistics.median(data)
        q1, _, q3 = statistics.quantiles(data, n=4, method="inclusive") if len(data) > 1 else (median,) * 3
        rows.append((*key, len(data), min(data), q1, median, q3, max(data),
                     statistics.median(abs(value - median) for value in data)))
    write_csv(output / "element_class_conditional_statistics.csv",
              ("cohort", "group", "source", "element", "column", "width_bound", "zero_amplitude",
               "joint_qualified", "n", "min", "q1", "median", "q3", "max", "mad"), rows)
    rows = []
    for key, data in sorted(pairs.items()):
        if len(data) < 2:
            continue
        a, b = zip(*data)
        cov = statistics.covariance(a, b)
        rows.append((*key, len(data), cov, ratio(cov, statistics.stdev(a) * statistics.stdev(b))))
    write_csv(output / "element_feature_covariance.csv",
              ("cohort", "group", "element", "first", "second", "n", "covariance", "correlation"), rows)


def summarize_neighbors(output):
    groups = ("APF-G1", "APF-G2", "APF-G3", "APF-G4")
    totals = defaultdict(Counter)
    for row in read_csv(output / "element_neighbor_availability.csv"):
        if row["k"] not in {"15", "51"}:
            continue
        key = tuple(row[field] for field in ("task", "representation", "group", "element", "k"))
        truth, prediction, k = row["element"], row["prediction"], int(row["k"])
        outcome = "correct" if prediction == truth else "wrong" if prediction else "unavailable"
        margin = ("low" if float(row["margin"]) <= 1 / k else "high") if prediction else "unavailable"
        cell = totals[(*key, outcome, margin)]
        cell["targets"] += 1
        if not prediction:
            continue
        votes = [int(row[f"n_{parent}"]) for parent in groups]
        if sum(votes) != k or sum(int(row[f"n_{label}"]) for label in "CNOS") != k:
            raise ValueError("Exact neighbor counts do not match k")
        cell["predicted"] += 1
        cell["true_class_present"] += int(row[f"n_{truth}"]) > 0
        cell["true_class_closer"] += bool(row["d_relative"]) and float(row["d_relative"]) < .5
        cell["neighbors"] += k
        cell["unique_sources"] += int(row["unique_sources"])
        cell["unique_parents"] += int(row["unique_parents"])
        cell["mapped"] += int(row["mapped_neighbors"] or 0)
        cell["unique_sites"] += int(row["unique_sites"] or 0)
        for parent, count in zip(groups, votes):
            cell[parent] += count
    fields = ("task", "representation", "group", "element", "k", "outcome", "margin", "targets", "predicted",
              "true_class_present", "true_class_closer", "neighbors", "unique_sources", "unique_parents",
              "mapped", "unique_sites", *groups)
    write_csv(output / "element_neighbor_group_summary.csv", fields,
              ((*key, *(cell[column] for column in fields[7:])) for key, cell in sorted(totals.items())))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--neighbors-only", action="store_true")
    args = parser.parse_args()
    previous, output = args.previous, args.output
    if args.neighbors_only:
        summarize_neighbors(output)
        return
    output.mkdir(parents=True, exist_ok=True)
    training, chains = load_metadata(previous / "source-audit/classification_dataset_manifest.json", "D-APF")
    external, _ = load_metadata(previous / "external-validation/classification_dataset_manifest.json", "V-Historical")
    for row in read_csv(previous / "external-validation/results-final/external-audit/external_model_only_targets.csv"):
        external[row["source"], row["serial"]] = (row["element"], row["category"], row["chain"], None, None, None)
    sites = map_sites(training, chains)
    write_csv(output / "homologous_site_mapping.csv", ("source", "serial", "element", "site"),
              ((*key, value[0], sites.get(key)) for key, value in sorted(training.items())))
    primary = previous / "relative-parameters/derived_signal_features.csv"
    secondary = previous / "external-validation/results-final/external-audit/derived_signal_features.csv"
    source_group = {}
    qualified = {}
    eligible_y1 = set()
    for path in (primary, secondary):
        for row in read_csv(path):
            key = row["source"], row["serial"]
            source_group[key[0]] = row["group"]
            qualified[key[0]] = row["joint_qualified"] == "1" or qualified.get(key[0], False)
            if row["joint_qualified"] == "1" and all(row[f] for f in ("A", "C", "relative_width")):
                eligible_y1.add(key)
    common = set()
    for relative, response in (
        (previous / "relative-parameters", previous / "bounded-response"),
        (secondary.parent, secondary.parent),
    ):
        y2 = {(row["source"], row["serial"]) for row in read_csv(relative / "relative_signal_feature_availability.csv")
              if all(row[key] for key in ("R_A", "R_tau", "R_Cg"))}
        y5 = {(row["source"], row["serial"]) for row in read_csv(response / "bounded_joint_response_features.csv")
              if all(row[key] for key in ("R_M", "B_integral"))}
        common.update(eligible_y1 & y2 & y5)
    support, support_sites, support_sources, support_groups, usable = (
        Counter(), defaultdict(set), defaultdict(set), defaultdict(set), Counter())
    for identity, value in training.items():
        cell = value[:2]
        source = identity[0]
        support[cell] += 1
        usable[cell] += identity in common
        if identity in sites:
            support_sites[cell].add(sites[identity])
        support_sources[cell].add(source)
        support_groups[cell].add(source_group[source])
    write_csv(output / "element_chemical_environment_support.csv",
              ("element", "environment", "atoms", "qualified", "mapped_sites", "sources", "groups"),
              ((*key, count, usable[key], len(support_sites[key]), len(support_sources[key]), len(support_groups[key]))
               for key, count in sorted(support.items())))
    feature_distributions(previous, output)
    confusion(previous, output, training | external, support, common, qualified)


if __name__ == "__main__":
    main()

"""Run and compare a paired deposited 6Z6U/EMD-11103 label permutation."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import random
import re
import sqlite3
import subprocess

SEED = 20261201
KEY = "6z6u_unsharpened"
ATOM = re.compile(rb"^(?:ATOM|HETATM)\s+(\d+)\s+(\S+)")
LABELS = (b"C", b"N", b"O", b"S")


def connect(path):
    return sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)


def sha256(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def snapshot(connection):
    return json.loads(connection.execute(
        "SELECT result_json FROM model_joint_result WHERE key_tag=?", (KEY,)
    ).fetchone()[0])


def permute(model, destination):
    lines = model.read_bytes().splitlines(keepends=True)
    start = next(i for i, line in enumerate(lines) if line.startswith(b"_atom_site.group_PDB"))
    assert [lines[start + i].strip() for i in range(3)] == [
        b"_atom_site.group_PDB", b"_atom_site.id", b"_atom_site.type_symbol"]
    rows = [(i, match) for i, line in enumerate(lines[start:], start) if (match := ATOM.match(line))]
    selected = [(i, match) for i, match in rows if match[2] in LABELS]
    values = [match[2] for _, match in selected]
    random.Random(SEED).shuffle(values)
    original = {int(match[1]): match[2] for _, match in rows}
    expected = original.copy()
    for (i, match), label in zip(selected, values, strict=True):
        expected[int(match[1])] = label
        left, right = match.span(2)
        lines[i] = lines[i][:left] + label + lines[i][right:]
    with destination.open("xb") as output:
        output.writelines(lines)
    assert len(rows) == len(original) and len(selected) > 1000
    return original, expected


def summarize_equal(left, right):
    before, after = (json.dumps(value, separators=(",", ":"), sort_keys=True).encode() for value in (left, right))
    return {"equal": before == after,
            "sha256": [hashlib.sha256(item).hexdigest() for item in (before, after)]}


def compare_model(left, right, original, expected):
    query = """SELECT serial_id,sequence_id,component_id,atom_id,chain_id,indicator,
        occupancy,temperature,position_x,position_y,position_z,is_selected,element
        FROM model_atom WHERE key_tag=? ORDER BY serial_id"""
    a, b = (list(db.execute(query, (KEY,))) for db in (left, right))
    first, second = ({row[0]: row[-1] for row in records} for records in (a, b))
    labels = {original[serial]: value for serial, value in first.items()}
    assert all(original[serial] in labels and value == labels[original[serial]]
               for serial, value in first.items())
    matched = first.keys() == second.keys() and all(second[serial] == labels[expected[serial]] for serial in first)
    changes = Counter(f"{original[serial].decode()}->{expected[serial].decode()}"
                      for serial in first if first[serial] != second[serial])
    return {"identity": summarize_equal([row[:-1] for row in a], [row[:-1] for row in b]),
            "parser_matches_permutation": matched, "changed_imported": sum(changes.values()),
            "changed_output": sum(row[-2] and first[row[0]] != second[row[0]] for row in a),
            "transitions": dict(sorted(changes.items()))}


def compare_joint(a, b):
    for item in (a, b):
        metadata = item["metadata"]
        for key in ("model_path", "model_sha256"):
            del metadata[key]
        del item["costs"]
        for component in item["components"]:
            del component["local_conditioning_seconds"]
        reconstruction = item["contributor_reconstruction"]
        del reconstruction["joint_run_id"]
        for replacement in reconstruction["replacements"]:
            del replacement["joint_run_id"]
    checks = {"map_and_configuration": ("metadata",),
              "original_domain": ("row_ids", "atom_ids", "observation_scale"),
              "selection_and_buffer": ("selection_domain",),
              "fitting_domain": ("fitting_row_ids", "fitting_to_original_contributors", "fitting_to_original_rows"),
              "initialization": ("initialization",),
              "width_calibration": ("evidence",),
              "endpoint_and_reconstruction": ("components", "assembled_state", "contributor_reconstruction",
                   "objective", "available_row_mask", "search_completed", "target_evidence",
                   "runtime_convergence", "target_runtime_convergence")}
    return {name: {key: summarize_equal(a[key], b[key]) for key in keys} for name, keys in checks.items()}


def compare_stages(left, right):
    query = """SELECT value FROM model_stage_result AS stage, json_each(stage.result_json, '$.atoms')
               WHERE stage.key_tag=?"""
    fields = ("id", "initial", "initial_native", "joint", "geometry", "raw", "peeling",
              "post_joint_qscore", "post_joint_local")
    hashes = [{field: hashlib.sha256() for field in fields} for _ in range(2)]
    counts = []
    for db, digests in zip((left, right), hashes, strict=True):
        count = 0
        for (raw,) in db.execute(query, (KEY,)):
            atom = json.loads(raw)
            for field in fields:
                value = atom[field]
                if isinstance(value, dict) and "source" in value:
                    value["source"].pop("run", None)
                digests[field].update(json.dumps(value, separators=(",", ":"), sort_keys=True).encode() + b"\n")
            count += 1
        counts.append(count)
    return {"counts": counts, "fields": {field: {"equal": a.digest() == b.digest(),
                 "sha256": [a.hexdigest(), b.hexdigest()]}
            for field, a, b in ((name, hashes[0][name], hashes[1][name]) for name in fields)}}


def compare_inventory(left, right):
    ignored = {"source_identity", "true_element", "joint_run"}
    def contents(path):
        with path.open(newline="") as file:
            return [{key: val for key, val in row.items() if key not in ignored}
                    for row in csv.DictReader(file)]
    return summarize_equal(contents(left), contents(right))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("cli", type=Path)
    parser.add_argument("evaluator", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("revision")
    parser.add_argument("--compare-only", action="store_true", help="Reuse the two CLI database outputs")
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    entry = next(s for s in json.loads(args.manifest.read_text())["sources"] if s["model_key"] == KEY)
    with connect(args.manifest.parent / entry["database"]) as baseline:
        saved = snapshot(baseline)
        info = saved["metadata"]
        chains = ",".join(row[0] for row in baseline.execute(
            "SELECT DISTINCT chain_id FROM model_atom WHERE key_tag=? AND is_selected ORDER BY chain_id", (KEY,)))
    model, em_map = Path(info["model_path"]), Path(info["map_path"])
    assert sha256(model) == entry["model_sha256"] and sha256(em_map) == entry["map_sha256"]
    altered = args.work / "permuted.cif"
    if args.compare_only:
        scratch = args.work / "permutation-verification.cif"
        original, expected = permute(model, scratch)
        try:
            assert sha256(scratch) == sha256(altered)
        finally:
            scratch.unlink()
    else:
        original, expected = permute(model, altered)
    evidence = {"seed": SEED, "original_model_sha256": entry["model_sha256"],
                "map_sha256": entry["map_sha256"], "permuted_model_sha256": sha256(altered),
                "chains": chains, "jobs": 4, "cli_revision": args.revision, "commands": []}
    for name, input_model in (("original", model), ("permuted", altered)):
        output = args.work / name
        output.mkdir(exist_ok=True)
        database = output / "fitting.sqlite"
        command = [str(args.cli), "potential_analysis", "--model", str(input_model), "--map", str(em_map),
                   "--select-chain", chains, "--jobs", "4", "--database", str(database), "--folder", str(output),
                   "--save-key", KEY]
        evidence["commands"].append(command)
        if not args.compare_only:
            with (output / "fitting.log").open("w") as log:
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        manifest = output / "manifest.json"
        manifest.write_text(json.dumps({"dataset_version": 1, "sources": [
            dict(entry, database=database.name, model_sha256=sha256(input_model))]}) + "\n")
        if args.evaluator.is_file():
            subprocess.run([args.evaluator, manifest, output, "C,N,O,S", "4", args.revision, "--inventory-only"], check=True)
    with connect(args.work / "original/fitting.sqlite") as left, connect(args.work / "permuted/fitting.sqlite") as right:
        a, b = snapshot(left), snapshot(right)
        evidence["model"] = compare_model(left, right, original, expected)
        evidence["joint"] = compare_joint(a, b)
        evidence["stages"] = compare_stages(left, right)
    left, right = (args.work / name / "classification_dataset.csv" for name in ("original", "permuted"))
    if left.is_file() and right.is_file():
        evidence["dataset"] = compare_inventory(left, right)
        support = args.work / "support.json"
        subprocess.run([args.evaluator, "--compare-support", args.work / "original/fitting.sqlite",
                        args.work / "permuted/fitting.sqlite", KEY, support], check=True)
        evidence["support"] = json.loads(support.read_text())
    (args.work / "label_invariance.json").write_text(json.dumps(evidence, indent=2) + "\n")


if __name__ == "__main__":
    main()

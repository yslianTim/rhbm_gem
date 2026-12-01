"""Run and compare a paired deposited 6Z6U/EMD-11103 label permutation."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import re
import sqlite3
import subprocess
import tempfile

SEED = 20261201
KEY = "6z6u_unsharpened"
ATOM = re.compile(rb"^(?:ATOM|HETATM)\s+(\d+)\s+(\S+)")
LABELS = (b"C", b"N", b"O", b"S")
ATOMIC_NUMBERS = dict(zip(LABELS, (6, 7, 8, 16), strict=True))
RAW_FEATURES = (
    "neighbor distance sum in 2A", "distance to closest neighbor", "signal peeling ratio",
    "tail peeling ratio", "amplitude joint", "width joint", "offset joint",
    "joint model center height", "joint signal gaussian integral", "joint signal charge integral",
)
ELIGIBILITY = (
    "sample", "source_index", "model_key", "serial", "known_nonhydrogen_label", "target_element",
    "complete_case", "eligible", "missing_mask", "role", "joint_qualification", "local_convergence",
    "point_parameter_validity", "reconstruction_snapshot", "width_boundary", "local_conditioning",
    "point_quality", "joint_reason",
)
STAGE_FIELDS = ("id", "initial", "initial_native", "joint", "geometry", "raw", "peeling",
                "post_joint_qscore", "post_joint_local")
JOINT_GROUPS = {
    "map_and_configuration": ("metadata", "schema_version", "estimator", "estimator_contract",
                              "objective_contract", "support_contract", "parameterization_contract"),
    "original_domain": ("row_ids", "atom_ids", "observation_scale"),
    "selection_and_buffer": ("selection_domain",),
    "fitting_domain": ("fitting_row_ids", "fitting_to_original_contributors", "fitting_to_original_rows"),
    "initialization": ("initialization",),
    "width_calibration": ("evidence",),
    "joint_acceptance": ("components", "assembled_state", "objective", "available_row_mask",
                         "search_completed", "target_evidence", "runtime_convergence",
                         "target_runtime_convergence"),
    "contributor_reconstruction": ("contributor_reconstruction",),
}
SUPPORT_FLAGS = ("support_incidence_and_distances_equal", "observations_equal", "row_identities_equal",
                 "contributor_identities_equal", "selection_equal")
SUPPORT_MAPS = ("row_mapping_equal", "contributor_mapping_equal")


class MissingEvidence(ValueError):
    pass


def connect(path):
    return sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)


def sha256(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def snapshot(connection):
    row = connection.execute(
        "SELECT result_json FROM model_joint_result WHERE key_tag=?", (KEY,)
    ).fetchone()
    if not row:
        raise MissingEvidence("Missing Joint result")
    return json.loads(row[0])


def permute(model, destination):
    lines = model.read_bytes().splitlines(keepends=True)
    start = next((i for i, line in enumerate(lines) if line.startswith(b"_atom_site.group_PDB")), len(lines))
    if [line.strip() for line in lines[start:start + 3]] != [
        b"_atom_site.group_PDB", b"_atom_site.id", b"_atom_site.type_symbol"
    ]:
        raise MissingEvidence("Missing expected atom-site columns")
    rows = [(i, match) for i, line in enumerate(lines[start:], start) if (match := ATOM.match(line))]
    selected = [(i, match) for i, match in rows if match[2] in LABELS]
    values = [match[2] for _, match in selected]
    random.Random(SEED).shuffle(values)
    original = {int(match[1]): match[2] for _, match in rows}
    if not original or len(rows) != len(original):
        raise MissingEvidence("Missing atom rows or duplicate atom-site IDs")
    expected = original.copy()
    for (i, match), label in zip(selected, values, strict=True):
        expected[int(match[1])] = label
        left, right = match.span(2)
        lines[i] = lines[i][:left] + label + lines[i][right:]
    with destination.open("xb") as output:
        output.writelines(lines)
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
    if not first or not second:
        raise MissingEvidence("Missing imported model atoms")
    matched = first.keys() == second.keys() and all(
        serial in original and value == ATOMIC_NUMBERS.get(original[serial], value)
        and second[serial] == ATOMIC_NUMBERS.get(expected[serial], value)
        for serial, value in first.items())
    actual_changes = {serial for serial in first.keys() & second.keys()
                      if first[serial] > 1 and second[serial] > 1 and first[serial] != second[serial]}
    changes = Counter(f"{original[serial].decode()}->{expected[serial].decode()}"
                      for serial in actual_changes if serial in original)
    return {"identity": summarize_equal([row[:-1] for row in a], [row[:-1] for row in b]),
            "parser_matches_permutation": matched, "changed_imported": len(actual_changes),
            "changed_output": sum(row[-2] and row[0] in actual_changes for row in a),
            "transitions": dict(sorted(changes.items()))}


def compare_joint(a, b):
    for item in (a, b):
        metadata = item["metadata"]
        for key in ("model_path", "model_sha256"):
            del metadata[key]
        for component in item["components"]:
            component.pop("local_conditioning_seconds", None)
        reconstruction = item["contributor_reconstruction"]
        reconstruction.pop("joint_run_id", None)
        for replacement in reconstruction["replacements"]:
            replacement.pop("joint_run_id", None)
        if not item["initialization"]["atoms"] or not item["selection_domain"]["buffer_expansion"]:
            raise MissingEvidence("Missing InitialStage or Buffer evidence")
        checks = {check["name"]: check for check in item["evidence"]}
        for name in ("global-width-calibration", "global-width-lower-bound", "independent-kkt-consistency",
                     "numerical-qualification", "endpoint-verification"):
            if checks[name]["status"] not in ("passed", "failed"):
                raise MissingEvidence(f"Numerical evidence unavailable: {name}")
        for required in (item["row_ids"], item["atom_ids"], item["fitting_row_ids"],
                         item["fitting_to_original_contributors"], item["fitting_to_original_rows"],
                         item["components"], item["assembled_state"]["ac"], item["assembled_state"]["tau"],
                         item["target_evidence"]["point_atoms"], item["target_evidence"]["checks"],
                         reconstruction["contract"], metadata["map_normalization"]):
            if not required:
                raise MissingEvidence("Required Joint evidence is empty")
        reconstruction["qualified_donor_count"]
    return {name: {key: summarize_equal(a[key], b[key]) for key in keys} for name, keys in JOINT_GROUPS.items()}


def compare_stages(left, right, target_ids):
    query = """SELECT value FROM model_stage_result AS stage, json_each(stage.result_json, '$.atoms')
               WHERE stage.key_tag=?"""
    hashes = [{field: hashlib.sha256() for field in STAGE_FIELDS} for _ in range(2)]
    counts, output_evidence = [], []
    for db, digests in zip((left, right), hashes, strict=True):
        count = 0
        available = {field: set() for field in ("initial", "initial_native", "joint", "raw", "peeling")}
        for (raw,) in db.execute(query, (KEY,)):
            atom = json.loads(raw)
            serial = int(atom["id"])
            for field in STAGE_FIELDS:
                value = atom[field]
                if field in available and value and serial in target_ids:
                    available[field].add(serial)
                if isinstance(value, dict) and "source" in value:
                    value["source"].pop("run", None)
                digests[field].update(json.dumps(value, separators=(",", ":"), sort_keys=True).encode() + b"\n")
            count += 1
        counts.append(count)
        output_evidence.append({field: len(ids) for field, ids in available.items()})
        if not count or any(not ids for ids in available.values()):
            raise MissingEvidence("Missing InitialStage, Joint, raw observation or Peeling output evidence")
    return {"counts": counts, "fields": {field: {"equal": a.digest() == b.digest(),
                 "sha256": [a.hexdigest(), b.hexdigest()]}
            for field, a, b in ((name, hashes[0][name], hashes[1][name]) for name in STAGE_FIELDS)},
            "output_evidence_counts": output_evidence}


def compare_inventory(left, right, targets, original, expected):
    def contents(path):
        with path.open(newline="") as file:
            reader = csv.DictReader(file, strict=True)
            required = {*RAW_FEATURES, *ELIGIBILITY, "true_element"}
            if not reader.fieldnames or not required.issubset(reader.fieldnames):
                raise MissingEvidence(f"Incomplete inventory columns: {path}")
            rows = {}
            for row in reader:
                if None in row or any(row[field] is None for field in required):
                    raise MissingEvidence(f"Incomplete inventory row: {path}")
                serial = int(row["serial"])
                if serial in rows:
                    raise MissingEvidence(f"Duplicate inventory serial: {serial}")
                rows[serial] = row
            if not rows:
                raise MissingEvidence(f"Empty inventory: {path}")
            return rows

    a, b = contents(left), contents(right)
    return {
        "counts": [len(a), len(b)],
        "covers_output": a.keys() == b.keys() == targets,
        "labels_match_parser": all(
            rows.get(serial, {}).get("true_element") == labels[serial].decode()
            for rows, labels in ((a, original), (b, expected))
            for serial in targets if labels[serial] in LABELS
        ),
        "raw_features": {key: summarize_equal({i: row[key] for i, row in a.items()},
                                               {i: row[key] for i, row in b.items()}) for key in RAW_FEATURES},
        "eligibility": summarize_equal({i: [row[k] for k in ELIGIBILITY] for i, row in a.items()},
                                       {i: [row[k] for k in ELIGIBILITY] for i, row in b.items()}),
    }


def support_matches(data):
    flags = [data[key] for key in SUPPORT_MAPS]
    for name in ("original_domain", "fitting_domain"):
        domain = data[name]
        if any(type(domain[key]) is not int or domain[key] <= 0
               for key in ("rows", "contributors", "incidences")):
            raise MissingEvidence(f"Empty reconstructed support: {name}")
        flags.extend(domain[key] for key in SUPPORT_FLAGS)
    if any(type(flag) is not bool for flag in flags):
        raise MissingEvidence("Invalid support equality flags")
    return all(flags)


def prepare_sources(manifest):
    entry = next((s for s in json.loads(manifest.read_text())["sources"] if s["model_key"] == KEY), None)
    if entry is None:
        raise MissingEvidence(f"Missing source {KEY}")
    with connect(manifest.parent / entry["database"]) as baseline:
        info = snapshot(baseline)["metadata"]
        chains = ",".join(row[0] for row in baseline.execute(
            "SELECT DISTINCT chain_id FROM model_atom WHERE key_tag=? AND is_selected ORDER BY chain_id", (KEY,)))
    if not chains:
        raise MissingEvidence("Missing selected model chains")
    return entry, info, chains


def run_certification(args):
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    evidence = {"contract": "6z6u-label-invariance-v2", "seed": SEED, "jobs": 4,
                "cli_revision": args.revision, "compare_only": args.compare_only, "commands": []}
    checks = evidence["checks"] = {}

    def run(name, operation, match=lambda _: True):
        result = None
        try:
            result = operation()
            checks[name] = {"status": "Passed" if match(result) else "Failed"}
        except (OSError, sqlite3.Error, ValueError, KeyError, IndexError, TypeError,
                subprocess.CalledProcessError) as error:
            checks[name] = {"status": "Unavailable", "reason": str(error)}
        return result

    def require(value, name):
        if value is None:
            raise MissingEvidence(f"Missing prerequisite: {name}")
        return value

    def executable(path):
        path = path.resolve()
        if not path.is_file() or not os.access(path, os.X_OK):
            raise MissingEvidence(f"Executable unavailable: {path}")
        return path

    source = run("source_manifest", lambda: prepare_sources(args.manifest))
    evaluator = run("evaluator", lambda: str(executable(args.evaluator)))
    altered = work / "permuted.cif"

    def fingerprints():
        entry, info, _ = require(source, "source manifest")
        return {name: {"manifest": entry[f"{name}_sha256"], "saved": info[f"{name}_sha256"],
                       "actual": sha256(Path(info[f"{name}_path"]))} for name in ("model", "map")}

    evidence["source_fingerprints"] = run("source_fingerprints", fingerprints,
        lambda results: all(len(set(values.values())) == 1 for values in results.values()))

    labels = None
    def reproduce():
        nonlocal labels
        _, info, _ = require(source, "source manifest")
        with tempfile.TemporaryDirectory(dir=work) as scratch:
            candidate = Path(scratch) / "permuted.cif"
            labels = permute(Path(info["model_path"]), candidate)
            if not args.compare_only:
                os.link(candidate, altered)
            return {"expected_sha256": sha256(candidate), "saved_sha256": sha256(altered)}

    permutation = evidence["permutation"] = run("permutation_reproducibility", reproduce,
        lambda hashes: hashes["expected_sha256"] == hashes["saved_sha256"])

    databases = [work / name / "fitting.sqlite" for name in ("original", "permuted")]
    inventories = [database.with_name("classification_dataset.csv") for database in databases]
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="4", OMP_MAX_ACTIVE_LEVELS="1",
               OMP_DYNAMIC="FALSE", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
               MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")

    if not args.compare_only:
        def generate():
            entry, info, chains = require(source, "source manifest")
            if any(checks[name]["status"] != "Passed"
                   for name in ("source_fingerprints", "permutation_reproducibility", "evaluator")):
                raise MissingEvidence("Source, permutation or evaluator did not pass")
            cli = executable(args.cli)
            for model, database in zip((Path(info["model_path"]), altered), databases, strict=True):
                output = database.parent
                output.mkdir(exist_ok=True)
                command = [str(cli), "potential_analysis", "--model", str(model), "--map", info["map_path"],
                           "--select-chain", chains, "--jobs", "4", "--database", str(database), "--folder",
                           str(output), "--save-key", KEY]
                evidence["commands"].append(command)
                with (output / "fitting.log").open("x") as log:
                    subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=env, check=True)
                manifest = output / "manifest.json"
                manifest.write_text(json.dumps({"dataset_version": 1, "sources": [
                    dict(entry, database=database.name, model_sha256=sha256(model))]}) + "\n")
                subprocess.run([evaluator, manifest, output, "C,N,O,S", "4", args.revision, "--inventory-only"],
                               env=env, check=True)
        run("generate_pair", generate)

    def model_comparison():
        original, expected = require(labels, "atom-site permutation")
        with connect(databases[0]) as left, connect(databases[1]) as right:
            return compare_model(left, right, original, expected)

    model = evidence["model"] = run("model_comparison", model_comparison)
    for name, test in (
        ("parser_matches_permutation", lambda m: m["parser_matches_permutation"]),
        ("changed_nonhydrogen_labels", lambda m: m["changed_imported"] > 0),
        ("changed_output_labels", lambda m: m["changed_output"] > 0),
        ("model_identity_and_coordinates", lambda m: m["identity"]["equal"]),
    ):
        run(name, lambda: require(model, "model comparison"), test)

    def read_joint():
        with connect(databases[0]) as left, connect(databases[1]) as right:
            return snapshot(left), snapshot(right)

    joint = run("read_joint", read_joint)
    def pair_fingerprints():
        entry, _, _ = require(source, "source manifest")
        before, after = require(joint, "paired Joint results")
        return {"models": [before["metadata"]["model_sha256"], after["metadata"]["model_sha256"]],
                "maps": [item["metadata"]["map_sha256"] for item in (before, after)],
                "expected_models": [entry["model_sha256"], require(permutation, "permutation")["saved_sha256"]],
                "expected_maps": [entry["map_sha256"]] * 2}

    evidence["pair_fingerprints"] = run("pair_fingerprints", pair_fingerprints,
        lambda f: f["models"] == f["expected_models"] and f["maps"] == f["expected_maps"])

    def target_ids():
        before, _ = require(joint, "paired Joint results")
        result = {int(before["atom_ids"][i]) for i in before["selection_domain"]["output_indices"]}
        if not result:
            raise MissingEvidence("Empty Output domain")
        return result

    targets = run("output_domain", target_ids)
    comparisons = evidence["joint"] = run("joint_comparison", lambda: compare_joint(*require(joint, "Joint results")))
    for name in JOINT_GROUPS:
        run(name, lambda: require(comparisons, "Joint comparison")[name],
            lambda fields: all(field["equal"] for field in fields.values()))

    def stages():
        with connect(databases[0]) as left, connect(databases[1]) as right:
            return compare_stages(left, right, require(targets, "Output domain"))

    stage = evidence["stages"] = run("stages", stages,
        lambda s: s["counts"][0] == s["counts"][1]
        and all(field["equal"] for field in s["fields"].values()))
    run("peeling", lambda: require(stage, "stages")["fields"]["peeling"], lambda p: p["equal"])

    inventory = evidence["dataset"] = run("inventory", lambda: compare_inventory(
        *inventories, require(targets, "Output domain"), *require(labels, "atom-site permutation")),
        lambda inv: inv["covers_output"] and inv["labels_match_parser"])
    run("ten_raw_features", lambda: require(inventory, "inventory")["raw_features"],
        lambda f: all(field["equal"] for field in f.values()))
    run("missingness_and_eligibility", lambda: require(inventory, "inventory")["eligibility"],
        lambda field: field["equal"])

    def compare_support():
        program = require(evaluator, "evaluator")
        saved_path = work / "support.json"
        saved = json.loads(saved_path.read_text()) if args.compare_only else None
        with tempfile.TemporaryDirectory(dir=work) as scratch:
            output = Path(scratch) / "support.json"
            subprocess.run([program, "--compare-support", *databases, KEY, output], env=env, check=True)
            rebuilt = json.loads(output.read_text())
        if not args.compare_only:
            saved_path.write_text(json.dumps(rebuilt) + "\n")
        return {"saved": saved, "rebuilt": rebuilt}

    def support_passes(data):
        current = support_matches(data["rebuilt"])
        if not args.compare_only:
            return current
        old = support_matches(data["saved"])
        return current and old and data["rebuilt"] == data["saved"]

    evidence["support"] = run("original_and_fitting_support", compare_support, support_passes)
    statuses = {check["status"] for check in checks.values()}
    overall = "Failed" if "Failed" in statuses else "Unavailable" if "Unavailable" in statuses else "Passed"
    evidence["overall"] = overall
    (work / "label_invariance.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(f"Label invariance {overall}. Evidence: {work / 'label_invariance.json'}")
    return {"Passed": 0, "Failed": 1, "Unavailable": 2}[overall]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("cli", type=Path)
    parser.add_argument("evaluator", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("revision")
    parser.add_argument("--compare-only", action="store_true", help="Replay an existing complete pair")
    return run_certification(parser.parse_args())


if __name__ == "__main__":
    raise SystemExit(main())

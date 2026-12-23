"""Check LORO calibration on saved Joint runs and predict a separate reconstruction."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import sqlite3
import statistics
import struct
import subprocess
import sys
import tempfile


def run(executable, *args, success=True):
    result = subprocess.run([executable, *map(str, args)], capture_output=True, text=True)
    assert (result.returncode == 0) == success, result.stdout + result.stderr
    return result.stdout + result.stderr


def make_snapshot(executable, root, key, variant):
    source = Path(__file__).resolve().parents[1] / "fixtures" / "test_model.cif"
    header = source.read_text().split("ATOM 1 C CA", 1)[0]
    model = root / f"{key}.cif"
    database = root / f"{key}.sqlite"
    atoms = []
    for index in range(40):
        serial = index + 1
        x = 3 + 7 * (index % 7) + ((index + variant) % 3) * 0.25
        y = 3 + (7 + variant * 0.25) * (index // 7)
        element, name, residue = (
            ("C", "CA", "ALA"), ("N", "N", "ALA"), ("O", "O", "ALA"), ("S", "SG", "CYS")
        )[index % 4]
        atoms.append(f"ATOM {serial} {element} {name} . {residue} A {serial} {x} {y} 3.0 1.0 0.0 1")
    model.write_text(header + "\n".join(atoms) + "\n#\n")
    map_dir = root / key
    run(executable, "map_simulation", "-a", model, "-o", map_dir, "--potential-model", "single",
        "--blurring-width", 0.5, "-g", 0.5, "-v", 0)
    run(executable, "potential_joint", "--select-chain", "A", "-a", model,
        "-m", next(map_dir.glob("*.map")), "-d", database, "-k", key, "-j", 1, "-v", 0)
    return database


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def binary64(bits):
    return struct.unpack(">d", bytes.fromhex(bits))[0]


def check_calibration(artifact, sidecar):
    saved = json.loads(sidecar.read_text())
    assert saved["model_payload_sha256"] == artifact["payload_sha256"]
    calibration = artifact["rejection"]["integrated"]
    assert binary64(calibration["alpha"]) == 0.02
    assert calibration["support"] == artifact["provenance"]["class_counts"]
    points = [list(map(binary64, row)) for row in artifact["states"]["integrated"]["references"]]
    rows = list(zip(artifact["identities"], points, strict=True))

    def distance(a, b):
        total = 0.
        for x, y in zip(a, b, strict=True):
            total += (x - y) * (x - y)
        return total

    for label, element in enumerate("CNO"):
        pooled = []
        for source in artifact["provenance"]["training_sources"]:
            key = source["source_id"]
            scores = saved["sources"][key][element]
            eligible = [p for (other, _, y), p in rows if other != key and y == label]
            assert scores == sorted(min(distance(q, p) for p in eligible)
                                    for (src, _, y), q in rows if src == key and y == label)
            pooled.extend(scores)
        assert len(pooled) == calibration["support"][label]
        assert binary64(calibration["cutoffs"][label]) == sorted(pooled)[math.ceil(.98 * len(pooled)) - 1]


def refit_permuted_labels(executable, root, original):
    model = root / "permuted.cif"
    lines = original.with_suffix(".cif").read_text().replace("PDB 1ABC", "PDB 2DEF").splitlines()
    for i, line in enumerate(lines):
        if line.startswith("ATOM "):
            fields = line.split()
            fields[2] = {"C": "N", "N": "O", "O": "S", "S": "C"}[fields[2]]
            lines[i] = " ".join(fields)
    model.write_text("\n".join(lines) + "\n")
    rerun = root / "rerun.sqlite"
    run(executable, "potential_joint", "--select-chain", "A", "-a", model,
        "-m", next(original.with_suffix("").glob("*.map")), "-d", rerun, "-k", "rerun", "-j", 1, "-v", 0)
    with sqlite3.connect(original) as before, sqlite3.connect(rerun) as after:
        for db in (before, after):
            assert not db.execute("SELECT 1 FROM model_atom").fetchall()
            assert not db.execute("SELECT 1 FROM model_component").fetchall()
        geometry = "SELECT * FROM model_joint_geometry ORDER BY ordinal"
        assert [r[1:] for r in before.execute(geometry)] == [r[1:] for r in after.execute(geometry)]
        observations = "SELECT first_row, values_f64le FROM model_joint_observation ORDER BY first_row"
        assert before.execute(observations).fetchall() == after.execute(observations).fetchall()
        a, b = (json.loads(db.execute("SELECT result_json FROM model_joint_result").fetchone()[0])
                for db in (before, after))
    assert a["metadata"]["map_sha256"] == b["metadata"]["map_sha256"]
    assert a["metadata"]["model_sha256"] != b["metadata"]["model_sha256"]
    assert a["metadata"]["geometry_sha256"] == b["metadata"]["geometry_sha256"]
    assert a["metadata"]["selection_sha256"] == b["metadata"]["selection_sha256"]
    for first, second in zip(a["components"], b["components"], strict=True):
        assert first["atoms"] == second["atoms"]
        for field in ("ac", "tau", "log_tau"):
            assert [struct.pack(">d", x) for x in first["state"][field]] == [
                struct.pack(">d", x) for x in second["state"][field]]
    for key in ("selection_domain", "initialization", "assembled_state", "objective", "available_row_mask", "evidence"):
        assert a[key] == b[key], key
    return rerun


def main():
    executable = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory(prefix="rhbm_element_cli_") as directory:
        root = Path(directory)
        train_a = make_snapshot(executable, root, "train_a", 1)
        train_b = make_snapshot(executable, root, "train_b", 2)
        query = make_snapshot(executable, root, "query", 3)
        input_digests = {path: digest(path) for path in (train_a, train_b, query)}
        ids = root / "training_ids.txt"
        ids.write_text("".join(f"{i}\n" for i in range(38, 0, -1)))
        manifest = root / "training.json"
        datasets = [
            {"database": train_b.name, "model_key": "train_b", "source_id": "B"},
            {"database": train_a.name, "model_key": "train_a", "source_id": "A", "family": "first", "atom_ids": ids.name,
             "map_processing": "unsharpened"},
        ]

        calibrated = {"alpha": 0.02, "method": "leave-one-reconstruction-out"}

        def train(folder, jobs, inputs, success=True, calibration_inputs=calibrated):
            payload = {"model_version": "smoke-v1", "datasets": inputs}
            if calibration_inputs is not None:
                payload["calibration"] = calibration_inputs
            manifest.write_text(json.dumps(payload))
            return run(executable, "element_model_training", "--training-manifest", manifest,
                       "-o", root / folder, "-j", jobs, "-v", 3, success=success)

        assert "requires Integrated calibration" in train(
            "missing_calibration", 1, datasets, success=False, calibration_inputs=None)
        assert "at least two" in train("single", 1, datasets[:1], success=False)
        for family in ("", None):
            assert "family" in train("invalid_family", 1, [datasets[0] | {"family": family}, datasets[1]], success=False)
        for extra, error in (
            ({"snapshot_sha256": "0" * 64}, "snapshot SHA-256"),
            ({"joint_run_id": "different-run"}, "Joint run ID"),
            ({"reference_count": 1}, "Qualified CNO support"),
        ):
            assert error in train("incorrect_manifest_provenance", 1, [datasets[0] | extra, datasets[1]], success=False)
        for extra in ({"alpha": 0.035}, {"weighting": "protein-family-balanced"}, {"method": "leave-one-atom-out"}):
            train("invalid_calibration", 1, datasets, success=False, calibration_inputs=calibrated | extra)
        train_rhbm = root / "training-rhbm.sqlite"
        run(executable, "potential_rhbm", "-d", train_a, "-k", "train_a", "--output-database", train_rhbm)
        moved_training = train_a.with_suffix(".cif").rename(root / "relocated_training.cif")
        train("missing_source", 1, datasets, success=False)
        train("wrong_source", 1, [datasets[0], datasets[1] | {"model_file": "train_b.cif"}], success=False)
        log = train("fit", 1, [datasets[0] | {"snapshot_sha256": digest(train_b), "reference_count": 30},
                               datasets[1] | {"model_file": moved_training.name}])
        linked = datasets[1] | {"database": train_rhbm.name, "joint_database": train_a.name,
                                "snapshot_sha256": digest(train_rhbm)}
        train("wrong_parent", 1, [datasets[0], linked | {"joint_database": train_b.name}], success=False)
        assert "snapshot SHA-256" in train("wrong_hash", 1, [
            datasets[0], linked | {"snapshot_sha256": digest(train_a)}], success=False)
        train("linked", 1, [datasets[0], linked])
        moved_training.rename(train_a.with_suffix(".cif"))
        model = root / "fit" / "custom_element_model.json"
        model_digest = digest(model)
        assert model_digest in log and "Qualified references: 59" in log, log
        assert "Declared map processing is unknown" in log, log
        assert "Inactive features" in log and "Normalized neighbor distance sum" in log
        train("fit", 2, datasets, success=False)
        assert digest(model) == model_digest
        train("duplicate", 1, [datasets[0], datasets[0]], success=False)
        rerun = refit_permuted_labels(executable, root, train_b)
        duplicate = {"source_id": "B-rerun", "database": rerun.name, "model_key": "rerun"}
        assert "Duplicate training reconstruction" in train("duplicate_rerun", 1, [datasets[0], duplicate], success=False)
        ids.write_text("".join(f"{i}\n" for i in range(1, 40) if i % 4 in (1, 2)))
        missing_oxygen = [{**dataset, "atom_ids": ids.name} for dataset in datasets]
        assert "insufficient support in a CNO class" in train("missing_class", 1, missing_oxygen, success=False)
        assert not (root / "missing_class" / model.name).exists()
        assert "lacks support for O" in train("missing_fold_class", 1, [datasets[0], missing_oxygen[1]], success=False)
        minimum_ids = root / "minimum_ids.txt"
        minimum_ids.write_text("1\n2\n3\n")
        limited = dict(datasets[0], atom_ids=minimum_ids.name)
        boundary = root / "boundary.txt"
        boundary.write_text("".join(f"{i}\n" for i in range(1, 17)))
        assert "Qualified references: 15" in train("exact_minimum", 1,
            [limited, dict(datasets[1], atom_ids=boundary.name)])
        boundary.write_text("".join(f"{i}\n" for i in range(1, 15)))
        assert "must contain at least 15 references" in train("one_short", 1,
            [limited, dict(datasets[1], atom_ids=boundary.name)], success=False)
        artifact = json.loads(model.read_text())
        assert json.loads((root / "linked" / model.name).read_text())["states"] == artifact["states"]
        assert artifact["format_version"] == 13
        assert artifact["rejection"]["calibration_method"] == calibrated["method"]
        sources = artifact["provenance"]["training_sources"]
        assert "family" not in sources[1]
        assert [s["class_support"] for s in sources] == [[10, 10, 9], [10, 10, 10]]
        assert sources[0]["target_serials"] == list(range(1, 39))
        assert artifact["states"]["integrated"]["columns"][0]["active"] is False
        check_calibration(artifact, model.parent / "calibration_scores.json")

        def predict(folder, *options, database=query, key="query", success=True):
            return run(executable, "element_prediction", "-d", database, "-k", key,
                       "-o", root / folder, "-v", 3, *options, success=success)

        def csv_path(folder):
            return root / folder / "query_element_prediction.csv"

        custom = ("--element-model-file", model)
        log = predict("prediction", *custom, "-j", 1)
        assert "Evaluation shares" not in log
        original = csv_path("prediction").read_bytes()
        metadata = json.loads((root / "prediction" / "query_element_prediction_metadata.json").read_text())
        assert metadata["model_source"] == "custom"
        assert metadata["model_version"] == "smoke-v1"
        assert metadata["reference_count"] == 59
        assert metadata["artifact_sha256"] == model_digest
        assert metadata["integrated_count"] == 40
        assert metadata["classifier"]["dimensions"] == 9
        assert metadata["classifier"]["candidate_pool"] == "all-references"
        assert "integrated_search_worker_sum" in metadata["seconds"]
        for jobs in (2, 4):
            log = predict("evaluated", *custom, "--evaluate-labels", "-j", jobs)
            assert "Evaluation shares a structure with training source" in log, log
            assert csv_path("evaluated").read_bytes() == original

        # A new run, model and PDB ID still share the original training map.
        predict("baseline", *custom, database=train_b, key="train_b")
        log = predict("map_only", *custom, "--evaluate-labels", database=rerun, key="rerun")
        warning = "Evaluation shares a density map with training source B"
        assert warning in log and "Training-set evaluation" not in log and "shares a structure" not in log, log
        shared = json.loads((root / "map_only" / "rerun_element_prediction_metadata.json").read_text())
        assert shared["joint_run_id"] != sources[1]["joint_run_id"]
        assert shared["provenance"]["pdb_id"] != sources[1]["pdb_id"]
        assert sum(warning in message for message in shared["warnings"]) == 1
        assert (root / "map_only" / "rerun_element_prediction.csv").read_bytes() == (
            root / "baseline" / "train_b_element_prediction.csv").read_bytes()

        ids.write_text("5\n2\n")
        log = predict("subset", *custom, "--atom-ids", ids, "--evaluate-labels")
        evaluated = next(line for line in log.splitlines() if line.startswith("Evaluated"))
        assert evaluated.split() == "Evaluated 2 / 2 2 / 2 0 / 0".split(), log
        assert next(line for line in log.splitlines() if line.startswith("Known Coverage")).endswith("N/A"), log
        expected = list(csv.DictReader(original.decode().splitlines()))
        actual = list(csv.DictReader(csv_path("subset").read_text().splitlines()))
        assert actual == [expected[1], expected[4]]
        subset = json.loads((root / "subset" / "query_element_prediction_metadata.json").read_text())
        center = metadata["joint_population"]["original_map_union_median_1_2a"]
        mad = metadata["joint_population"]["original_map_union_mad_1_2a"]
        assert subset["joint_population"] == metadata["joint_population"]
        # Compact Peeling rows identify each atom's samples in the parent observations.
        rhbm = root / "downstream.sqlite"
        run(executable, "potential_rhbm", "-d", query, "-k", "query", "--output-database", rhbm)
        predict("missing_parent", *custom, database=rhbm, success=False)
        predict("wrong_parent", *custom, "--joint-database", train_a, database=rhbm, success=False)
        predict("downstream", *custom, "--joint-database", query, "--evaluate-labels", database=rhbm)
        assert csv_path("downstream").read_bytes() == original
        with sqlite3.connect(query) as database:
            stage = json.loads(database.execute("SELECT result_json FROM model_stage_result").fetchone()[0])
            assert not any(atom.get("peeling") for atom in stage["atoms"])
            joint = json.loads(database.execute("SELECT result_json FROM model_joint_result").fetchone()[0])
            assert not joint.get("contributor_reconstruction")
            assert joint["joint_run_id"] == metadata["joint_run_id"]
            raw = b"".join(row[0] for row in database.execute(
                "SELECT values_f64le FROM model_joint_observation ORDER BY first_row"))
            by_grid = dict(zip(map(int, joint["row_ids"]), struct.unpack(f"<{len(raw) // 8}d", raw), strict=True))
        with sqlite3.connect(rhbm) as database:
            stage = json.loads(database.execute("SELECT result_json FROM model_stage_result").fetchone()[0])
        shell = [sample for atom in stage["atoms"] for sample in atom["peeling"]["samples"]
                 if 1 < sample["squared_distance"] <= 4]
        grids = {int(joint["row_ids"][sample["original_row"]]) for sample in shell}
        union = {index: by_grid[index] for index in grids}
        assert math.isclose(center, statistics.median(union.values()), rel_tol=1e-14)
        assert math.isclose(mad, statistics.median(abs(x - center) for x in union.values()), rel_tol=1e-14)

        tampered = root / "tampered.sqlite"
        shutil.copyfile(query, tampered)
        with sqlite3.connect(tampered) as database:
            chunk = bytearray(database.execute(
                "SELECT values_f64le FROM model_joint_observation WHERE first_row=0").fetchone()[0])
            chunk[0] ^= 1
            database.execute("UPDATE model_joint_observation SET values_f64le=? WHERE first_row=0", (chunk,))
        predict("tampered_grid", *custom, database=tampered, success=False)
        assert not csv_path("tampered_grid").exists()

        # Annotation loss affects the three descriptive CSV columns only.
        moved = query.with_suffix(".cif").rename(root / "moved.cif")
        log = predict("no_model", *custom)
        assert "No verified annotations" in log, log
        rows = list(csv.DictReader(csv_path("no_model").read_text().splitlines()))
        assert rows == [row | {"chain_id": "", "residue_id": "", "atom_name": ""} for row in expected]
        missing = json.loads((root / "no_model" / "query_element_prediction_metadata.json").read_text())
        assert not missing["provenance"]["annotations_available"]
        predict("missing_labels", *custom, "--evaluate-labels", success=False)
        shutil.copyfile(train_b.with_suffix(".cif"), query.with_suffix(".cif"))
        predict("mismatched_source", *custom)
        assert csv_path("mismatched_source").read_bytes() == csv_path("no_model").read_bytes()
        predict("mismatched_labels", *custom, "--evaluate-labels", success=False)
        predict("wrong_labels", *custom, "--evaluate-labels", "-a", train_b.with_suffix(".cif"), success=False)
        predict("moved", *custom, "--evaluate-labels", "-a", moved)
        assert csv_path("moved").read_bytes() == original
        predict("detached", *custom, "--joint-database", query, "--evaluate-labels", database=rhbm)
        assert csv_path("detached").read_bytes() == original
        moved.replace(query.with_suffix(".cif"))

        # Unknown non-hydrogen labels cannot change the estimates or predictions.
        unknown = root / "unknown.cif"
        unknown.write_text(query.with_suffix(".cif").read_text().replace("ATOM 1 C CA", "ATOM 1 X CA"))
        relabeled = root / "relabeled.sqlite"
        run(executable, "potential_joint", "-a", unknown, "-m", next((root / "query").glob("*.map")),
            "-d", relabeled, "-k", "query", "-v", 0)
        log = predict("excluded", *custom, "--evaluate-labels", database=relabeled)
        assert "39 / 40" in log, log
        assert next(line for line in log.splitlines() if line.startswith("Excluded labels")).split() == [
            "Excluded", "labels", "1", "1", "0"], log
        assert csv_path("excluded").read_bytes() == original
        assert all(digest(path) == sha for path, sha in input_digests.items())

        predict("absent", "--element-model-file", root / "absent.json", success=False)
        predict("empty_model", "--element-model-file", "", success=False)
        tampered = root / "tampered.json"
        tampered.write_text(json.dumps({**artifact, "model_version": "changed"}))
        assert "artifact payload SHA-256 mismatch" in predict("tampered", "--element-model-file", tampered, success=False)
        assert all(not csv_path(folder).exists() for folder in ("absent", "empty_model", "tampered"))

        def deactivate(state, index):
            zero = "0000000000000000"
            one = "3ff0000000000000"
            state["columns"][index].update(active=False, exponent=0, lower=zero, upper=zero, half_gap=zero,
                                           mad_denominator=one, multiplier=one, zero_mad_fallback=False)
            for row in state["references"]:
                row[index] = zero

        for state in artifact["states"].values():
            for index in (0, 1, 2, 3, 8):
                deactivate(state, index)
        inactive = root / "inactive_geometry.json"
        inactive.write_text(json.dumps(artifact))
        log = predict("inactive_geometry", "--element-model-file", inactive, success=False)
        assert "all local geometry features are inactive" in log, log
        assert not csv_path("inactive_geometry").exists()

        predict("bundled")
        bundled = json.loads((root / "bundled" / "query_element_prediction_metadata.json").read_text())
        assert bundled["model_source"] == "bundled" and bundled["reference_count"] == 94045
        models = Path(__file__).resolve().parents[2] / "resources/models"
        frozen = models / "element_prediction_v14.json"
        sidecar = models / "element_prediction_v14_calibration_scores.json"
        assert digest(frozen) == bundled["artifact_sha256"]
        assert digest(sidecar) == "25b6e7840cfea159c39a7d2edbc991847ec22f27b054bade7493d58a92c6cf1e"
        official = models / "element_prediction_training.json"
        assert digest(official) == "7d54f87cc9fbb8d62caa91b350dfe6dff23f2407550fd611e803f93fc0928cc2"
        manifest_data = json.loads(official.read_text())
        assert manifest_data["model_version"] == bundled["model_version"]
        assert manifest_data["calibration"] == calibrated
        inventory = {s["source_id"]: s for s in manifest_data["datasets"]}
        assert len(manifest_data["datasets"]) == len(inventory) == 34
        assert not inventory.keys() & {"8DQV", "7UUR", "9EVX"}
        assert sum(s["reference_count"] for s in inventory.values()) == 94045
        assert bundled["rejection"]["calibration_method"] == calibrated["method"]
        for source in bundled["rejection"]["provenance"]["integrated"]:
            entry = inventory[source["source_id"]]
            assert all(entry[key] == source[key] for key in ("model_key", "family", "joint_run_id", "map_processing"))
            assert set(entry["selected_chains"]) == set(source["selected_chains"])
            assert entry["reference_count"] == source["qualified_count"]
            assert "weight_denominator" not in source


if __name__ == "__main__":
    main()

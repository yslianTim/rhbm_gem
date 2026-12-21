"""Check LORO calibration on saved Joint runs and predict a separate reconstruction."""
from __future__ import annotations

from bisect import bisect_left, bisect_right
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
    run(executable, "potential_analysis", "--select-chain", "A", "-a", model,
        "-m", next(map_dir.glob("*.map")), "-d", database, "-k", key, "-j", 1, "-v", 0)
    return database


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def binary64(bits):
    return struct.unpack(">d", bytes.fromhex(bits))[0]


def check_calibration(model, sidecar, *, brute_force=False):
    artifact = json.loads(model.read_text())
    saved = json.loads(sidecar.read_text())
    assert saved["model_payload_sha256"] == artifact["payload_sha256"]
    calibration = artifact["rejection"]["integrated"]
    assert binary64(calibration["alpha"]) == 0.02
    assert calibration["support"] == artifact["provenance"]["class_counts"]
    sources = artifact["provenance"]["training_sources"]
    assert list(saved["sources"]) == [s["source_id"] for s in sources]
    if brute_force:
        points = [list(map(binary64, row)) for row in artifact["states"]["integrated"]["references"]]
        rows = list(zip(artifact["identities"], points, strict=True))

        def distance(a, b):
            total = 0.
            for x, y in zip(a, b, strict=True):
                total += (x - y) * (x - y)
            return total

    for label, element in enumerate("CNO"):
        cutoff = binary64(calibration["cutoffs"][label])
        below = through = 0
        count = 0
        for source in sources:
            key = source["source_id"]
            scores = saved["sources"][key][element]
            assert scores == sorted(scores) and len(scores) == source["class_support"][label]
            assert all(math.isfinite(score) and score >= 0 for score in scores)
            count += len(scores)
            assert "weight_denominator" not in source
            below += bisect_left(scores, cutoff)
            through += bisect_right(scores, cutoff)
            if brute_force:
                eligible = [p for (other, _, y), p in rows if other != key and y == label]
                assert scores == sorted(min(distance(q, p) for p in eligible)
                                        for (src, _, y), q in rows if src == key and y == label)
        assert count == calibration["support"][label]
        assert 50 * below < 49 * count <= 50 * through


def main():
    executable = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory(prefix="rhbm_element_cli_") as directory:
        root = Path(directory)
        train_a = make_snapshot(executable, root, "train_a", 1)
        train_b = make_snapshot(executable, root, "train_b", 2)
        query = make_snapshot(executable, root, "query", 3)
        train_c = make_snapshot(executable, root, "train_c", 4)
        input_digests = {path: digest(path) for path in (train_a, train_b, query, train_c)}
        ids = root / "training_ids.txt"
        ids.write_text("".join(f"{i}\n" for i in range(38, 0, -1)))
        manifest = root / "training.json"
        datasets = [
            {"database": train_b.name, "model_key": "train_b", "source_id": "B", "family": "first"},
            {"database": train_a.name, "model_key": "train_a", "source_id": "A", "family": "first", "atom_ids": ids.name,
             "map_processing": "unsharpened"},
        ]

        calibrated = {"alpha": 0.02,
                      "method": "leave-one-reconstruction-out"}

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
        no_family = {k: v for k, v in datasets[0].items() if k != "family"}
        train("missing_family", 1, [no_family, datasets[1]])
        assert "Remove calibration.weighting" in train("old_policy", 1, datasets, success=False,
            calibration_inputs=calibrated | {"weighting": "protein-family-balanced"})
        for extra, error in (
            ({"snapshot_sha256": "0" * 64}, "snapshot SHA-256"),
            ({"joint_run_id": "different-run"}, "Joint run ID"),
            ({"reference_count": 1}, "Qualified CNO support"),
        ):
            assert error in train("incorrect_manifest_provenance", 1, [datasets[0] | extra, datasets[1]], success=False)
        for extra in ({"alpha": 0.035}, {"weighting": "unsupported"}, {"method": "leave-one-atom-out"},
                      {"integrated": datasets}, {"geometry": datasets}):
            train("invalid_calibration", 1, datasets, success=False, calibration_inputs=calibrated | extra)
        train("legacy_calibration", 1, datasets, success=False,
              calibration_inputs={"alpha": 0.02, "integrated": datasets})
        log = train("fit", 1, [datasets[0] | {"snapshot_sha256": digest(train_b), "reference_count": 30}, datasets[1]])
        model = root / "fit" / "custom_element_model.json"
        model_digest = digest(model)
        assert model_digest in log and "Qualified references: 59" in log, log
        assert "Declared map processing is unknown" in log, log
        assert "Inactive features" in log and "Normalized neighbor distance sum" in log
        train("fit_parallel", 4, datasets[::-1])
        assert (root / "fit_parallel" / model.name).read_bytes() == model.read_bytes()
        train("fit", 2, datasets, success=False)
        assert digest(model) == model_digest
        train("duplicate", 1, [datasets[0], datasets[0]], success=False)
        copied = root / "copied.sqlite"
        shutil.copyfile(train_b, copied)
        duplicate = {**datasets[0], "database": copied.name, "source_id": "B-copy"}
        assert "Duplicate training reconstruction" in train("duplicate_copy", 1, [datasets[0], duplicate], success=False)
        assert not (root / "duplicate_copy" / model.name).exists()
        rerun = root / "rerun.sqlite"
        run(executable, "potential_analysis", "--select-chain", "A", "-a", root / "train_b.cif",
            "-m", next((root / "train_b").glob("*.map")), "-d", rerun, "-k", "rerun", "-j", 1, "-v", 0)
        duplicate = {**duplicate, "database": rerun.name, "model_key": "rerun"}
        assert "Duplicate training reconstruction" in train("duplicate_rerun", 1, [datasets[0], duplicate], success=False)
        disjoint_ids = root / "disjoint.txt"
        disjoint_ids.write_text("39\n")
        disjoint = {**datasets[1], "source_id": "A-disjoint", "atom_ids": disjoint_ids.name}
        assert "Duplicate training reconstruction" in train("disjoint", 1, [*datasets, disjoint], success=False)
        ids.write_text("".join(f"{i}\n" for i in range(1, 40) if i % 4 in (1, 2)))
        missing_oxygen = [{**dataset, "atom_ids": ids.name} for dataset in datasets]
        assert "insufficient support in a CNO class" in train("missing_class", 1, missing_oxygen, success=False)
        assert not (root / "missing_class" / model.name).exists()
        assert "lacks support for O" in train("missing_fold_class", 1, [datasets[0], missing_oxygen[1]], success=False)
        minimum_ids = root / "minimum_ids.txt"
        minimum = [datasets[0], {**datasets[1], "atom_ids": minimum_ids.name}]
        minimum_ids.write_text("".join(f"{i}\n" for i in range(1, 21)))
        assert "Qualified references: 45" in train("minimum_population", 1, minimum)
        minimum_ids.write_text("".join(f"{i}\n" for i in range(1, 21) if i != 19))
        assert "Qualified references: 44" in train("smaller_population", 1, minimum)
        minimum_ids.write_text("1\n2\n3\n")
        limited = [dict(dataset, atom_ids=minimum_ids.name) for dataset in datasets]
        boundary = root / "boundary.txt"
        boundary.write_text("".join(f"{i}\n" for i in range(1, 17)))
        assert "Qualified references: 15" in train("exact_minimum", 1,
            [limited[0], dict(datasets[1], atom_ids=boundary.name)])
        boundary.write_text("".join(f"{i}\n" for i in range(1, 15)))
        assert "must contain at least 15 references" in train("one_short", 1,
            [limited[0], dict(datasets[1], atom_ids=boundary.name)], success=False)
        assert "must contain at least 15 references" in train("below_minimum", 1, limited, success=False)
        artifact = json.loads(model.read_text())
        assert artifact["format_version"] == 13
        assert artifact["configuration"]["voting_policy"] == "uniform"
        assert "weighting" not in artifact["rejection"]
        assert artifact["rejection"]["method"] == "integrated-class-conditional-empirical-quantile"
        without_family = json.loads((root / "missing_family" / model.name).read_text())
        assert "family" not in without_family["provenance"]["training_sources"][1]
        assert without_family["rejection"] == artifact["rejection"]
        assert artifact["rejection"]["calibration_method"] == calibrated["method"]
        sources = artifact["provenance"]["training_sources"]
        assert [s["class_support"] for s in sources] == [[10, 10, 9], [10, 10, 10]]
        check_calibration(model, model.parent / "calibration_scores.json", brute_force=True)
        assert (model.parent / "calibration_scores.json").read_bytes() == (
            root / "fit_parallel" / "calibration_scores.json").read_bytes()
        assert artifact["configuration"]["dimensions"] == 9
        assert artifact["configuration"]["candidate_pool"] == "all-references"
        assert "geometry_candidates" not in artifact["configuration"]
        assert artifact["configuration"]["neighbors"] == 15
        assert artifact["feature_contract"] == "local-geometry-integrated-own-signal-robust-shell-contrast-weighted-angular-cosine-dispersion-mad-v1"
        for column in artifact["states"]["integrated"]["columns"]:
            assert set(column) == {"active", "exponent", "lower", "upper", "half_gap",
                                   "mad_denominator", "multiplier", "zero_mad_fallback"}
        assert artifact["identities"][0] == ["A", 1, 0]
        assert artifact["identities"][-1] == ["B", 39, 2]
        assert artifact["provenance"]["class_counts"] == [20, 20, 19]
        assert artifact["provenance"]["training_sources"][0]["target_serials"] == list(range(1, 39))
        assert artifact["provenance"]["training_sources"][0]["map_processing"] == "unsharpened"
        assert artifact["provenance"]["training_sources"][0]["resolution_angstrom"] == 2.0
        assert artifact["provenance"]["training_sources"][0]["simulation"] is False
        assert len({s["map_sha256"] for s in artifact["provenance"]["training_sources"]}) == 2
        assert len({s["joint_run_id"] for s in artifact["provenance"]["training_sources"]}) == 2
        assert artifact["states"]["integrated"]["columns"][0]["active"] is False

        ids.write_text("".join(f"{i}\n" for i in range(38, 0, -1)))
        three_sources = [*datasets, {"database": train_c.name, "model_key": "train_c", "family": "second"}]
        train("three_sources", 1, three_sources)
        train("three_sources_parallel", 4, three_sources[::-1])
        three_sources_model = root / "three_sources" / model.name
        distributions = root / "three_sources" / "calibration_scores.json"
        train("three_sources", 1, three_sources, success=False)
        for path in (three_sources_model, distributions):
            assert path.read_bytes() == (root / "three_sources_parallel" / path.name).read_bytes()
        three_sources_artifact = json.loads(three_sources_model.read_text())
        check_calibration(three_sources_model, distributions, brute_force=True)
        train("single_family", 1, [dataset | {"family": "first"} for dataset in three_sources])
        single_family = root / "single_family" / model.name
        single_artifact = json.loads(single_family.read_text())
        for key in ("configuration", "identities", "states", "rejection"):
            assert three_sources_artifact[key] == single_artifact[key]

        def predict(folder, *options, database=query, key="query", verbosity=3, success=True):
            return run(executable, "element_prediction", "-d", database, "-k", key,
                       "-o", root / folder, "-v", verbosity, *options, success=success)

        def csv_path(folder):
            return root / folder / "query_element_prediction.csv"

        custom = ("--element-model-file", model)
        log = predict("prediction", *custom, "-j", 1)
        assert "Evaluation shares" not in log
        assert "bundled model's historical" not in log
        original = csv_path("prediction").read_bytes()
        for jobs in (1, 4):
            predict(f"three_sources_{jobs}", "--element-model-file", three_sources_model, "-j", jobs)
        assert csv_path("three_sources_1").read_bytes() == csv_path("three_sources_4").read_bytes()
        predict("single_family_prediction", "--element-model-file", single_family)
        for old, new in zip(csv.DictReader(csv_path("single_family_prediction").read_text().splitlines()),
                            csv.DictReader(csv_path("three_sources_1").read_text().splitlines()), strict=True):
            assert old["candidate_element"] == new["candidate_element"]
        metadata = json.loads((root / "prediction" / "query_element_prediction_metadata.json").read_text())
        assert metadata["model_source"] == "custom"
        assert metadata["model_version"] == "smoke-v1"
        assert metadata["reference_count"] == 59
        assert metadata["artifact_sha256"] == model_digest
        assert metadata["integrated_count"] == 40
        assert metadata["classifier"]["dimensions"] == 9
        assert metadata["classifier"]["candidate_pool"] == "all-references"
        assert "geometry_candidates" not in metadata["classifier"]
        assert "integrated_search_worker_sum" in metadata["seconds"]
        for jobs in (1, 2, 4):
            log = predict("evaluated", *custom, "--evaluate-labels", "-j", jobs)
            assert "Element Prediction Performance" in log and "All atoms" in log, log
            assert "\nMain-chain\n" in log and "\nSide-chain (all remaining targets)\n" in log, log
            evaluated = next(line for line in log.splitlines() if line.startswith("Evaluated"))
            assert evaluated.split() == "Evaluated 40 / 40 30 / 30 10 / 10".split(), log
            assert "Evaluation shares a structure with training source" in log, log
            assert csv_path("evaluated").read_bytes() == original

        log = predict("overlap", *custom, "--evaluate-labels", database=train_a, key="train_a")
        assert "Training-set evaluation includes 29 requested atoms from training source A" in log, log
        log = predict("disjoint_query", *custom, "--evaluate-labels", "--atom-ids", disjoint_ids,
                      database=train_a, key="train_a")
        assert "disjoint targets from training reconstruction A" in log and "Training-set evaluation" not in log, log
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
        with sqlite3.connect(query) as database:
            stage = json.loads(database.execute("SELECT result_json FROM model_stage_result").fetchone()[0])
        shell = [sample for atom in stage["atoms"] for sample in atom["peeling"]["samples"]
                 if 1 < sample["squared_distance"] <= 4]
        union = {sample["grid"]: sample["raw_response"] for sample in shell}
        assert math.isclose(center, statistics.median(union.values()), rel_tol=1e-14)
        assert math.isclose(mad, statistics.median(abs(x - center) for x in union.values()), rel_tol=1e-14)

        # A zero median with positive MAD is valid. A constant nonzero shell is not.
        for folder, scale in (("centered", 1), ("rescaled", 2), ("constant", 0)):
            db = root / (folder + ".sqlite")
            shutil.copyfile(query, db)
            for sample in shell:
                sample["raw_response"] = scale * (union[sample["grid"]] - center) if scale else 1.
            with sqlite3.connect(db) as database:
                database.execute("UPDATE model_stage_result SET result_json=?", (json.dumps(stage),))
            predict(folder, *custom, database=db)
            rows = list(csv.DictReader(csv_path(folder).read_text().splitlines()))
            assert len(rows) == 40
            if scale:
                assert all(row["candidate_element"] == ref["candidate_element"]
                           for row, ref in zip(rows, expected, strict=True))
                assert all(math.isclose(float(row["integrated_nonconformity_" + c]),
                                        float(ref["integrated_nonconformity_" + c]), abs_tol=1e-12)
                           for row, ref in zip(rows, expected, strict=True) for c in "CNO")
            else:
                assert all(row["prediction_status"] == "unavailable" and
                           row["signal_unavailable_reason"] == "invalid-output-mad" for row in rows)

        relabeled = root / "relabeled.sqlite"
        shutil.copyfile(query, relabeled)
        with sqlite3.connect(relabeled) as database:
            database.execute("UPDATE model_atom SET element = CASE element "
                             "WHEN 6 THEN 7 WHEN 7 THEN 8 WHEN 8 THEN 16 WHEN 16 THEN 6 END")
        predict("relabeled", *custom, "--evaluate-labels", database=relabeled)
        assert csv_path("relabeled").read_bytes() == original
        with sqlite3.connect(relabeled) as database:
            database.execute("UPDATE model_atom SET element=0 WHERE serial_id=1")
        log = predict("excluded", *custom, "--evaluate-labels", database=relabeled)
        assert "39 / 40" in log, log
        assert next(line for line in log.splitlines() if line.startswith("Excluded labels")).split() == [
            "Excluded", "labels", "1", "1", "0"], log
        assert csv_path("excluded").read_bytes() == original
        assert all(digest(path) == sha for path, sha in input_digests.items())

        predict("absent", "--element-model-file", root / "absent.json", success=False)
        predict("empty_model", "--element-model-file", "", success=False)
        invalid = root / "invalid.json"
        invalid_priors = json.loads(model.read_text())
        invalid_priors["states"]["integrated"]["priors"][0] = "3ff0000000000000"
        invalid.write_text(json.dumps(invalid_priors))
        log = predict("invalid", "--element-model-file", invalid, success=False)
        assert "invalid empirical class prior" in log, log
        assert all(not csv_path(folder).exists() for folder in ("absent", "empty_model", "invalid"))

        def deactivate(state, index):
            zero = "0000000000000000"
            one = "3ff0000000000000"
            state["columns"][index].update(active=False, exponent=0, lower=zero, upper=zero, half_gap=zero,
                                           mad_denominator=one, multiplier=one, zero_mad_fallback=False)
            for row in state["references"]:
                row[index] = zero

        tampered = root / "tampered.json"
        tampered.write_text(json.dumps({**artifact, "model_version": "changed"}))
        assert "artifact payload SHA-256 mismatch" in predict("tampered", "--element-model-file", tampered, success=False)
        missing = root / "missing_rejection.json"
        missing.write_text(json.dumps({key: value for key, value in artifact.items() if key != "rejection"}))
        assert "missing rejection calibration" in predict("missing", "--element-model-file", missing, success=False)
        for name, field, value in (
            ("method", "method", "unsupported"),
            ("calibration_method", "calibration_method", "leave-one-atom-out"),
            ("alpha", "alpha", "3ff0000000000000"),
            ("nonfinite_cutoff", "cutoffs", ["7ff0000000000000"] * 3),
            ("support", "support", [0, 10, 10]),
            ("missing_cutoff", "cutoffs", None),
        ):
            payload = json.loads(model.read_text())
            rejection = payload["rejection"]
            if field not in ("method", "calibration_method"):
                rejection = rejection["integrated"]
            if value is None:
                del rejection[field]
            else:
                rejection[field] = value
            invalid.write_text(json.dumps(payload))
            predict(name, "--element-model-file", invalid, success=False)
            assert not csv_path(name).exists()
        for field, value, message in (
            ("class_support", [9, 10, 10], "invalid source class support"),
            ("weight_denominator", 1, "obsolete calibration source weight"),
            ("joint_run_id", sources[1]["joint_run_id"], "duplicate training reconstruction"),
            ("map_sha256", sources[1]["map_sha256"], "duplicate training reconstruction"),
        ):
            payload = json.loads(model.read_text())
            payload["provenance"]["training_sources"][0][field] = value
            invalid.write_text(json.dumps(payload))
            assert message in predict(field, "--element-model-file", invalid, success=False)
        invalid.write_text(json.dumps({**artifact, "configuration": artifact["configuration"] | {"voting_policy": "unsupported"}}))
        assert "unsupported voting policy" in predict("unsupported_voting", "--element-model-file", invalid, success=False)
        for version in (4, 5, 6, 7, 8, 9, 10, 11, 12, 14):
            name = f"unsupported_v{version}"
            invalid.write_text(json.dumps({"format_version": version}))
            log = predict(name, "--element-model-file", invalid, success=False)
            assert "Expected format 13" in log and "element_model_training" in log, log
            assert not csv_path(name).exists()

        for key, value in (("geometry_candidates", 30), ("candidate_pool", "signal-qualified-geometry"),
                           ("dimensions", 2), ("neighbors", 16)):
            invalid.write_text(json.dumps({**artifact, "configuration": artifact["configuration"] | {key: value}}))
            log = predict("invalid_" + key, "--element-model-file", invalid, success=False)
            assert "invalid inference configuration" in log, log
            assert not csv_path("invalid_" + key).exists()

        for state in artifact["states"].values():
            for index in (0, 1, 2, 3, 8):
                deactivate(state, index)
        inactive = root / "inactive_geometry.json"
        inactive.write_text(json.dumps(artifact))
        log = predict("inactive_geometry", "--element-model-file", inactive, success=False)
        assert "all local geometry features are inactive" in log, log
        assert not csv_path("inactive_geometry").exists()

        log = predict("bundled", verbosity=4)
        bundled = json.loads((root / "bundled" / "query_element_prediction_metadata.json").read_text())
        assert bundled["model_source"] == "bundled" and bundled["reference_count"] == 94045
        source_root = Path(__file__).resolve().parents[2]
        evidence = json.loads((source_root / "docs/developer/element-prediction-acceptance.json").read_text())
        assert evidence["formal_model"]["version"] == bundled["model_version"] == "atom-cno-open-set-v14"
        assert evidence["formal_model"]["sha256"] == bundled["artifact_sha256"]
        formal = evidence["formal_model"]
        assert formal["format"] == bundled["model_format_version"] == 13
        assert formal["feature_contract"] == bundled["feature_contract"]
        classifier = bundled["classifier"]
        assert formal["dimensions"] == classifier["dimensions"] == len(classifier["feature_names"]) == 9
        assert formal["voting_neighbors"] == classifier["voting_neighbors"] == 15
        assert evidence["scientific_state"]["feature_names"] == classifier["feature_names"]
        assert f'Global {classifier["dimensions"]}D KNN: {classifier["voting_neighbors"]} neighbors' in log, log
        sidecar = evidence["calibration"]["score_distributions"]
        assert digest(source_root / sidecar["file"]) == sidecar["sha256"]
        check_calibration(source_root / formal["file"], source_root / sidecar["file"])
        official = source_root / formal["training_manifest"]
        assert digest(official) == formal["training_manifest_sha256"]
        manifest_data = json.loads(official.read_text())
        assert manifest_data["calibration"] == calibrated
        inventory = {s["source_id"]: s for s in manifest_data["datasets"]}
        assert len(manifest_data["datasets"]) == len(inventory) == 34
        assert not inventory.keys() & set(evidence["pooled_members"])
        assert sum(s["reference_count"] for s in inventory.values()) == 94045
        assert bundled["rejection"]["calibration_method"] == calibrated["method"]
        for source in bundled["rejection"]["provenance"]["integrated"]:
            entry = inventory[source["source_id"]]
            assert all(entry[key] == source[key] for key in ("model_key", "family", "joint_run_id", "map_processing"))
            assert set(entry["selected_chains"]) == set(source["selected_chains"])
            assert entry["reference_count"] == source["qualified_count"]
            assert "weight_denominator" not in source
        assert evidence["status"]["model_adoption"] == "ADOPTED"
        assert set(evidence["pooled_members"]) == {"8DQV", "7UUR", "9EVX"}
        passed = failed = 0
        for name, limits in evidence["reference_results"].items():
            actual = evidence["validation"][name]["metrics"]
            for metric, gate in limits.items():
                observed = actual[metric]
                if observed is None:
                    assert gate["status"] == "N/A"
                    continue
                assert observed == gate["actual"]
                requirement = evidence["acceptance_policy"][gate["direction"]][metric]
                assert gate["requirement"] == requirement
                margin = observed - requirement
                if gate["direction"] == "maximum":
                    margin = -margin
                assert gate["status"] == ("PASS" if margin >= -1e-12 else "FAIL")
                passed += gate["status"] == "PASS"
                failed += gate["status"] == "FAIL"
        assert passed == evidence["status"]["applicable_reference_gates_passed"]
        assert failed == evidence["status"]["applicable_reference_gates_failed"]
        assert evidence["status"]["performance_acceptance"] == ("PARTIAL" if failed else "PASS")


if __name__ == "__main__":
    main()

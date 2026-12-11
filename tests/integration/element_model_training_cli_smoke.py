"""Train on two saved Joint runs and validate on a separate reconstruction."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import shutil
import sqlite3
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


def main():
    executable = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory(prefix="rhbm_element_cli_") as directory:
        root = Path(directory)
        train_a = make_snapshot(executable, root, "train_a", 1)
        train_b = make_snapshot(executable, root, "train_b", 2)
        query = make_snapshot(executable, root, "query", 3)
        calibration = make_snapshot(executable, root, "calibration", 4)
        input_digests = {path: digest(path) for path in (train_a, train_b, query, calibration)}
        ids = root / "training_ids.txt"
        ids.write_text("".join(f"{i}\n" for i in range(38, 0, -1)))
        manifest = root / "training.json"
        datasets = [
            {"database": train_b.name, "model_key": "train_b", "source_id": "B"},
            {"database": train_a.name, "model_key": "train_a", "source_id": "A", "atom_ids": ids.name,
             "map_processing": "unsharpened"},
        ]

        reference = {"database": calibration.name, "model_key": "calibration", "family": "A"}
        calibrated = {"alpha": 0.05, "weighting": "protein-family-balanced", "integrated": [reference]}

        def train(folder, jobs, inputs, success=True, calibration_inputs=calibrated):
            payload = {"model_version": "smoke-v1", "datasets": inputs}
            if calibration_inputs is not None:
                payload["calibration"] = calibration_inputs
            manifest.write_text(json.dumps(payload))
            return run(executable, "element_model_training", "--training-manifest", manifest,
                       "-o", root / folder, "-j", jobs, "-v", 3, success=success)

        assert "requires Integrated calibration" in train(
            "missing_calibration", 1, datasets, success=False, calibration_inputs=None)
        assert "overlaps reference reconstruction" in train("overlapping_calibration", 1, datasets,
            success=False, calibration_inputs={**calibrated, "integrated": [{**datasets[0], "family": "A"}]})
        for extra, error in (
            ({"snapshot_sha256": "0" * 64}, "snapshot SHA-256"),
            ({"joint_run_id": "different-run"}, "Joint run ID"),
            ({"reference_count": 1}, "Qualified CNO support"),
        ):
            assert error in train("incorrect_manifest_provenance", 1, [datasets[0] | extra], success=False)
        for extra in ({"alpha": 0.035}, {"weighting": "unsupported"}, {"geometry": [reference]},
                      {"integrated": [{**reference, "family": ""}]}):
            train("invalid_calibration", 1, datasets, success=False, calibration_inputs=calibrated | extra)
        train("missing_weighting", 1, datasets, success=False,
              calibration_inputs={"alpha": 0.05, "integrated": [reference]})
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
        assert "Duplicate training atom" in train("duplicate_copy", 1, [datasets[0], duplicate], success=False)
        assert not (root / "duplicate_copy" / model.name).exists()
        rerun = root / "rerun.sqlite"
        run(executable, "potential_analysis", "--select-chain", "A", "-a", root / "train_b.cif",
            "-m", next((root / "train_b").glob("*.map")), "-d", rerun, "-k", "rerun", "-j", 1, "-v", 0)
        duplicate = {**duplicate, "database": rerun.name, "model_key": "rerun"}
        assert "Duplicate training atom" in train("duplicate_rerun", 1, [datasets[0], duplicate], success=False)
        disjoint_ids = root / "disjoint.txt"
        disjoint_ids.write_text("39\n")
        disjoint = {**datasets[1], "source_id": "A-disjoint", "atom_ids": disjoint_ids.name}
        assert "Qualified references: 60" in train("disjoint", 1, [*datasets, disjoint])
        ids.write_text("".join(f"{i}\n" for i in range(1, 40) if i % 4 in (1, 2)))
        missing_oxygen = [{**dataset, "atom_ids": ids.name} for dataset in datasets]
        assert "insufficient support in a CNO class" in train("missing_class", 1, missing_oxygen, success=False)
        assert not (root / "missing_class" / model.name).exists()
        minimum_ids = root / "minimum_ids.txt"
        minimum = [datasets[0], {**datasets[1], "atom_ids": minimum_ids.name}]
        minimum_ids.write_text("".join(f"{i}\n" for i in range(1, 21)))
        assert "Qualified references: 45" in train("minimum_population", 1, minimum)
        minimum_ids.write_text("".join(f"{i}\n" for i in range(1, 21) if i != 19))
        assert "Qualified references: 44" in train("smaller_population", 1, minimum)
        minimum_ids.write_text("1\n2\n3\n")
        limited = [dict(dataset, atom_ids=minimum_ids.name) for dataset in datasets]
        assert "must contain at least 30 references" in train("below_minimum", 1, limited, success=False)
        artifact = json.loads(model.read_text())
        assert artifact["format_version"] == 6
        assert artifact["configuration"]["voting_policy"] == "uniform"
        assert artifact["rejection"]["weighting"] == calibrated["weighting"]
        assert set(artifact["rejection"]["provenance"]) == {"integrated"}
        single_source, = artifact["rejection"]["provenance"]["integrated"]
        assert single_source["weight_denominator"] == 1
        assert single_source["class_support"] == [10, 10, 10]
        assert (model.parent / "calibration_scores.json").read_bytes() == (
            root / "fit_parallel" / "calibration_scores.json").read_bytes()
        assert artifact["configuration"]["geometry_candidates"] == 30
        assert artifact["configuration"]["neighbors"] == 15
        assert artifact["feature_contract"] == "local-geometry-integrated-own-signal-mad-v1"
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

        weighted = {**calibrated, "integrated": [
            reference,
            {"database": query.name, "model_key": "query", "family": "B"},
        ]}
        ids.write_text("".join(f"{i}\n" for i in range(38, 0, -1)))
        train("weighted", 1, datasets, calibration_inputs=weighted)
        train("weighted_parallel", 4, datasets[::-1],
              calibration_inputs={**weighted, "integrated": weighted["integrated"][::-1]})
        weighted_model = root / "weighted" / model.name
        distributions = root / "weighted" / "calibration_scores.json"
        for path in (weighted_model, distributions):
            assert path.read_bytes() == (root / "weighted_parallel" / path.name).read_bytes()
        weighted_artifact = json.loads(weighted_model.read_text())
        assert weighted_artifact["format_version"] == 6
        for key in ("configuration", "provenance", "identities", "states"):
            assert weighted_artifact[key] == artifact[key]
        assert weighted_artifact["rejection"]["weighting"] == weighted["weighting"]
        weighted_sources = weighted_artifact["rejection"]["provenance"]["integrated"]
        assert [source["weight_denominator"] for source in weighted_sources] == [2, 2]
        assert [source["class_support"] for source in weighted_sources] == [[10, 10, 10]] * 2
        saved_scores = json.loads(distributions.read_text())
        assert saved_scores["model_payload_sha256"] == weighted_artifact["payload_sha256"]
        assert list(saved_scores["sources"]) == ["calibration", "query"]
        for source in saved_scores["sources"].values():
            assert all(len(scores) == 10 and scores == sorted(scores) for scores in source.values())
        assert "duplicates reconstruction" in train("duplicate_calibration", 1, datasets, success=False,
            calibration_inputs={**weighted, "integrated": [weighted["integrated"][0],
                {**weighted["integrated"][0], "source_id": "duplicate"}]})
        train("weighted", 1, datasets, success=False, calibration_inputs=weighted)
        assert weighted_model.read_bytes() == (root / "weighted_parallel" / model.name).read_bytes()
        assert distributions.read_bytes() == (root / "weighted_parallel" / distributions.name).read_bytes()

        def predict(folder, *options, database=query, key="query", success=True):
            return run(executable, "element_prediction", "-d", database, "-k", key,
                       "-o", root / folder, "-v", 3, *options, success=success)

        def csv_path(folder):
            return root / folder / "query_element_prediction.csv"

        custom = ("--element-model-file", model)
        log = predict("prediction", *custom, "-j", 1)
        assert "Evaluation shares" not in log
        assert "bundled model's historical" not in log
        original = csv_path("prediction").read_bytes()
        for jobs in (1, 4):
            predict(f"weighted_{jobs}", "--element-model-file", weighted_model, "-j", jobs)
        assert csv_path("weighted_1").read_bytes() == csv_path("weighted_4").read_bytes()
        for old, new in zip(csv.DictReader(original.decode().splitlines()),
                            csv.DictReader(csv_path("weighted_1").read_text().splitlines()), strict=True):
            assert old["candidate_element"] == new["candidate_element"]
        metadata = json.loads((root / "prediction" / "query_element_prediction_metadata.json").read_text())
        assert metadata["model_source"] == "custom"
        assert metadata["model_version"] == "smoke-v1"
        assert metadata["reference_count"] == 59
        assert metadata["artifact_sha256"] == model_digest
        assert metadata["integrated_count"] == 40
        assert metadata["classifier"]["geometry_candidates"] == 30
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
            ("alpha", "alpha", "3ff0000000000000"),
            ("nonfinite_cutoff", "cutoffs", ["7ff0000000000000"] * 3),
            ("support", "support", [0, 10, 10]),
            ("missing_cutoff", "cutoffs", None),
        ):
            payload = json.loads(model.read_text())
            rejection = payload["rejection"]
            if field != "method":
                rejection = rejection["integrated"]
            if value is None:
                del rejection[field]
            else:
                rejection[field] = value
            invalid.write_text(json.dumps(payload))
            predict(name, "--element-model-file", invalid, success=False)
            assert not csv_path(name).exists()
        invalid.write_text(json.dumps({**artifact, "configuration": artifact["configuration"] | {"voting_policy": "unsupported"}}))
        assert "unsupported voting policy" in predict("unsupported_voting", "--element-model-file", invalid, success=False)
        for version in (4, 5, 7):
            name = f"unsupported_v{version}"
            invalid.write_text(json.dumps({"format_version": version}))
            log = predict(name, "--element-model-file", invalid, success=False)
            assert "Expected format 6" in log and "element_model_training" in log, log
            assert not csv_path(name).exists()

        stale = root / "stale_geometry_candidates.json"
        stale.write_text(json.dumps({**artifact, "configuration": {**artifact["configuration"], "geometry_candidates": 51}}))
        log = predict("stale_geometry_candidates", "--element-model-file", stale, success=False)
        assert "incompatible geometry_candidates (found 51, requires 30)" in log and "element_model_training" in log, log
        assert not csv_path("stale_geometry_candidates").exists()

        for state in artifact["states"].values():
            deactivate(state, 1)
        inactive = root / "inactive_geometry.json"
        inactive.write_text(json.dumps(artifact))
        log = predict("inactive_geometry", "--element-model-file", inactive, success=False)
        assert "both local geometry features are inactive" in log, log
        assert not csv_path("inactive_geometry").exists()

        predict("bundled")
        bundled = json.loads((root / "bundled" / "query_element_prediction_metadata.json").read_text())
        assert bundled["model_source"] == "bundled" and bundled["reference_count"] == 41798
        source_root = Path(__file__).resolve().parents[2]
        evidence = json.loads((source_root / "docs/developer/element-prediction-acceptance.json").read_text())
        assert evidence["formal_model"]["version"] == bundled["model_version"] == "atom-cno-open-set-v7"
        assert evidence["formal_model"]["sha256"] == bundled["artifact_sha256"]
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

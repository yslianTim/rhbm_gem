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
    for index in range(28):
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
        input_digests = {path: digest(path) for path in (train_a, train_b, query)}
        ids = root / "training_ids.txt"
        ids.write_text("".join(f"{i}\n" for i in range(27, 0, -1)))
        manifest = root / "training.json"
        datasets = [
            {"database": train_b.name, "model_key": "train_b", "source_id": "B"},
            {"database": train_a.name, "model_key": "train_a", "source_id": "A", "atom_ids": ids.name},
        ]

        def train(folder, jobs, inputs, success=True):
            manifest.write_text(json.dumps({"model_version": "smoke-v1", "datasets": inputs}))
            return run(executable, "element_model_training", "--training-manifest", manifest,
                       "-o", root / folder, "-j", jobs, "-v", 3, success=success)

        log = train("fit", 1, datasets)
        model = root / "fit" / "custom_element_model.json"
        model_digest = digest(model)
        assert model_digest in log and "Qualified references: 55" in log, log
        train("fit_parallel", 4, datasets[::-1])
        assert (root / "fit_parallel" / model.name).read_bytes() == model.read_bytes()
        train("fit", 2, datasets, success=False)
        assert digest(model) == model_digest
        train("duplicate", 1, [datasets[0], datasets[0]], success=False)
        ids.write_text("".join(f"{i}\n" for i in range(1, 28) if i % 4))
        only_cno = [{**dataset, "atom_ids": ids.name} for dataset in datasets]
        assert "missing a CNOS class" in train("missing_class", 1, only_cno, success=False)
        assert not (root / "missing_class" / model.name).exists()
        artifact = json.loads(model.read_text())
        assert artifact["identities"][0] == ["A", 1, 0]
        assert artifact["identities"][-1] == ["B", 28, 3]
        assert artifact["provenance"]["class_counts"] == [14, 14, 14, 13]
        assert artifact["provenance"]["training_sources"][0]["target_serials"] == list(range(1, 28))
        assert len({s["map_sha256"] for s in artifact["provenance"]["training_sources"]}) == 2
        assert len({s["joint_run_id"] for s in artifact["provenance"]["training_sources"]}) == 2
        assert artifact["states"]["integrated"]["columns"][0]["active"] is False

        def predict(folder, *options, database=query, success=True):
            return run(executable, "element_prediction", "-d", database, "-k", "query", "--assume-cnos",
                       "-o", root / folder, "-v", 3, *options, success=success)

        def csv_path(folder):
            return root / folder / "query_element_prediction.csv"

        custom = ("--element-model-file", model)
        predict("prediction", *custom, "-j", 1)
        original = csv_path("prediction").read_bytes()
        metadata = json.loads((root / "prediction" / "query_element_prediction_metadata.json").read_text())
        assert metadata["model_source"] == "custom"
        assert metadata["model_version"] == "smoke-v1"
        assert metadata["reference_count"] == 55
        assert metadata["artifact_sha256"] == model_digest
        assert metadata["integrated_count"] == 28
        for jobs in (1, 2, 4):
            log = predict("evaluated", *custom, "--evaluate-labels", "-j", jobs)
            assert "Element Prediction Performance" in log and "28 / 28" in log, log
            assert csv_path("evaluated").read_bytes() == original

        ids.write_text("5\n2\n")
        log = predict("subset", *custom, "--atom-ids", ids, "--evaluate-labels")
        assert "2 / 2" in log, log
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
            database.execute("UPDATE model_atom SET element=15 WHERE serial_id=1")
        log = predict("excluded", *custom, "--evaluate-labels", database=relabeled)
        assert "27 / 27" in log and "Excluded labels            : 1" in log, log
        assert csv_path("excluded").read_bytes() == original
        assert all(digest(path) == sha for path, sha in input_digests.items())

        predict("absent", "--element-model-file", root / "absent.json", success=False)
        predict("empty_model", "--element-model-file", "", success=False)
        invalid = root / "invalid.json"
        artifact["states"]["integrated"]["priors"][0] = "3ff0000000000000"
        invalid.write_text(json.dumps(artifact))
        log = predict("invalid", "--element-model-file", invalid, success=False)
        assert "invalid empirical class prior" in log, log
        assert all(not csv_path(folder).exists() for folder in ("absent", "empty_model", "invalid"))

        predict("bundled")
        bundled = json.loads((root / "bundled" / "query_element_prediction_metadata.json").read_text())
        assert bundled["model_source"] == "bundled" and bundled["reference_count"] == 12426


if __name__ == "__main__":
    main()

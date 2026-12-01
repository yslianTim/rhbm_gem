"""Exercise the fail-closed certification contract with a small persisted pair."""
import contextlib
import csv
import io
import json
from pathlib import Path
import sqlite3
import tempfile
from types import SimpleNamespace
import unittest

from qualification_label_invariance import (
    ATOMIC_NUMBERS, ELIGIBILITY, KEY, RAW_FEATURES, STAGE_FIELDS, SUPPORT_FLAGS,
    SUPPORT_MAPS, permute, run_certification, sha256,
)


class CertificationTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.work = Path(directory.name)
        model, em_map = self.work / "model.cif", self.work / "map.mrc"
        model.write_bytes(b"_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n" +
                          b"".join(b"ATOM %d %s\n" % (i, label) for i, label in
                                   enumerate([b"C", b"N", b"O", b"S"] * 2, 1)))
        em_map.write_bytes(b"fixed sampled map")
        altered = self.work / "permuted.cif"
        self.original, self.expected = permute(model, altered)
        for name, cif, labels in (("original", model, self.original), ("permuted", altered, self.expected)):
            folder = self.work / name
            folder.mkdir()
            database = folder / "fitting.sqlite"
            with contextlib.closing(sqlite3.connect(database)) as db, db:
                db.executescript("""
                    CREATE TABLE model_atom (serial_id, sequence_id, component_id, atom_id, chain_id,
                        indicator, occupancy, temperature, position_x, position_y, position_z,
                        is_selected, element, key_tag);
                    CREATE TABLE model_joint_result (key_tag, result_json);
                    CREATE TABLE model_stage_result (key_tag, result_json);
                """)
                db.executemany("INSERT INTO model_atom VALUES (?,1,'ALA','CA','A','',1,2,?,0,0,1,?,?)",
                               [(i, i, ATOMIC_NUMBERS[label], KEY) for i, label in labels.items()])
                checks = [{"name": field, "status": "passed"} for field in
                          ("global-width-calibration", "global-width-lower-bound", "independent-kkt-consistency",
                           "numerical-qualification", "endpoint-verification")]
                joint = {
                    "metadata": {"model_path": str(cif), "map_path": str(em_map), "model_sha256": sha256(cif),
                                 "map_sha256": sha256(em_map), "map_normalization": {"requested": True}},
                    "schema_version": 28, "estimator": "joint-components", "estimator_contract": "fixture",
                    "objective_contract": "fixture", "support_contract": "fixture",
                    "parameterization_contract": "fixture", "row_ids": [0], "atom_ids": list(labels),
                    "observation_scale": 1, "selection_domain": {"output_indices": list(range(len(labels))),
                                                                 "buffer_expansion": {"original_rows": 1}},
                    "fitting_row_ids": [0], "fitting_to_original_contributors": [0], "fitting_to_original_rows": [0],
                    "initialization": {"atoms": [0]}, "evidence": checks, "components": [{"id": 0}],
                    "assembled_state": {"ac": [1, 0], "tau": [1]}, "objective": 0, "available_row_mask": [True],
                    "search_completed": True, "target_evidence": {"point_atoms": [0], "checks": checks},
                    "runtime_convergence": "passed", "target_runtime_convergence": "passed",
                    "contributor_reconstruction": {"contract": "fixture", "qualified_donor_count": 1,
                                                   "replacements": []},
                }
                db.execute("INSERT INTO model_joint_result VALUES (?,?)", (KEY, json.dumps(joint)))
                atoms = [dict.fromkeys(STAGE_FIELDS, True) | {"id": str(i)} for i in labels]
                db.execute("INSERT INTO model_stage_result VALUES (?,?)", (KEY, json.dumps({"atoms": atoms})))
            with (folder / "classification_dataset.csv").open("w", newline="") as file:
                writer = csv.DictWriter(file, fieldnames=(*ELIGIBILITY, *RAW_FEATURES, "true_element"))
                writer.writeheader()
                for i, label in labels.items():
                    writer.writerow(dict.fromkeys((*ELIGIBILITY, *RAW_FEATURES), "1") |
                                    {"serial": i, "true_element": label.decode()})
        domain = dict.fromkeys(SUPPORT_FLAGS, True) | dict(rows=1, contributors=8, incidences=8)
        support = dict.fromkeys(SUPPORT_MAPS, True) | dict(original_domain=domain, fitting_domain=domain)
        (self.work / "support.json").write_text(json.dumps(support))
        evaluator = self.work / "evaluator"
        evaluator.write_text('#!/bin/sh\ncp "$(dirname "$0")/support.json" "$5"\n')
        evaluator.chmod(0o755)
        manifest = self.work / "manifest.json"
        manifest.write_text(json.dumps({"sources": [{"model_key": KEY, "database": "original/fitting.sqlite",
                                                    "model_sha256": sha256(model), "map_sha256": sha256(em_map)}]}))
        self.args = SimpleNamespace(work=self.work, manifest=manifest, evaluator=evaluator,
                                    compare_only=True, revision="fixture")

    def certify(self, code, overall, check=None):
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(run_certification(self.args), code)
        data = json.loads((self.work / "label_invariance.json").read_text())
        self.assertEqual(data["overall"], overall)
        if check:
            self.assertEqual(data["checks"][check]["status"], overall)

    def test_complete_pair(self):
        self.certify(0, "Passed")

    def test_modified_feature(self):
        path = self.work / "permuted/classification_dataset.csv"
        with path.open(newline="") as file:
            reader = csv.DictReader(file)
            rows, fields = list(reader), reader.fieldnames
        rows[0][RAW_FEATURES[0]] = "2"
        with path.open("w", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        self.certify(1, "Failed", "ten_raw_features")

    def test_missing_inventory(self):
        (self.work / "permuted/classification_dataset.csv").unlink()
        self.certify(2, "Unavailable", "inventory")

    def test_missing_evaluator(self):
        self.args.evaluator.unlink()
        self.certify(2, "Unavailable", "evaluator")

    def restore_labels(self, serials):
        with contextlib.closing(sqlite3.connect(self.work / "permuted/fitting.sqlite")) as db, db:
            db.executemany("UPDATE model_atom SET element=? WHERE serial_id=?",
                           [(ATOMIC_NUMBERS[self.original[i]], i) for i in serials])

    def test_no_actual_label_change(self):
        self.restore_labels(self.original)
        self.certify(1, "Failed", "changed_nonhydrogen_labels")

    def test_parser_did_not_adopt_expected_field(self):
        self.restore_labels([next(i for i, label in self.original.items() if label != self.expected[i])])
        self.certify(1, "Failed", "parser_matches_permutation")

    def test_missing_support_comparison(self):
        (self.work / "support.json").unlink()
        self.certify(2, "Unavailable", "original_and_fitting_support")

    def test_evaluator_produced_no_support(self):
        self.args.evaluator.write_text("#!/bin/sh\nexit 0\n")
        self.certify(2, "Unavailable", "original_and_fitting_support")


if __name__ == "__main__":
    unittest.main()

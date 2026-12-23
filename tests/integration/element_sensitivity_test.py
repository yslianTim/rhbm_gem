"""Optional tests of the coordinate helper's numerical and plot contracts."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

if any(importlib.util.find_spec(name) is None for name in ("numpy", "gemmi", "matplotlib")):
    if __name__ != "__main__":
        raise unittest.SkipTest("Coordinate sensitivity requires numpy, gemmi and matplotlib")
    print("Coordinate sensitivity requires numpy, gemmi and matplotlib")
    sys.exit(77)

import gemmi
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "resources/tools"))
import element_sensitivity as helper


class SensitivityTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def test_paired_vectors_for_original_9kay_fingerprint(self):
        fixture = Path(__file__).resolve().parents[1] / "fixtures/element_prediction/9kay_v14.json"
        expected = json.loads(fixture.read_text())
        for seed in range(188, 193):
            eps = helper.standard_normals(30168, seed, expected["model_sha256"])
            actual = hashlib.sha256(eps.astype("<f8").tobytes()).hexdigest()
            self.assertEqual(actual, expected["vectors_sha256"][str(seed)])

    def test_cif_row_order_and_non_coordinate_fields(self):
        source = self.root / "original model.mcif"
        source.write_bytes(b"""data_test
_entry.id keep
loop_
_atom_site.type_symbol
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.label_alt_id
_atom_site.label_asym_id
C 1.3 2 3 A A
C 4 5 6 B A
H 1 2 3 . A
D 1 2 3 . A
T 1 2 3 . A
N ? 2 3 . A
O 1 2 3 . B
""")
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            helper.prepare(self.root, source, "0" * 64, 188)
        helper.prepare(self.root, source, digest, 188)
        self.assertEqual(json.loads((self.root / "seed.json").read_text())["eligible"], 3)
        original = gemmi.cif.read_file(str(source))
        eps = [
            (-0.16563588937120713, 1.7664618458949095, 0.35603120121921356),
            (-0.19002499098387018, 1.1115338313436638, -0.36291776937909803),
            (1.3141428325669497, 1.3000605577963236, 1.6867479454879282),
        ]
        for step in range(1, 11):
            result = gemmi.cif.read_file(str(self.root / f"{step}.cif"))
            for j, axis in enumerate("xyz"):
                field = f"_atom_site.Cartn_{axis}"
                before = original.sole_block().find_values(field)
                after = result.sole_block().find_values(field)
                for i, vector in zip([0, 1, 6], eps):
                    self.assertEqual(float(after[i]), float(before[i]) + step / 100 * vector[j])
                    after[i] = before[i]
            self.assertEqual(result.as_string(), original.as_string())

    def test_pdb_import_order_without_rounding(self):
        source = self.root / "original.pdb"
        source.write_bytes(b"ATOM      2  CA  ALA A   2      17.443  20.335   1.213  1.00 10.00           C\n"
                           b"ATOM      1  H   ALA A   2      17.500  21.000   1.213  1.00 10.00           H\n"
                           b"HETATM    4  O   HOH B   9      14.000  10.000   1.213  1.00 10.00           O\n")
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
        helper.prepare(self.root, source, digest, 192)
        vectors = np.loadtxt(self.root / "vectors.txt")
        np.testing.assert_array_equal(vectors, [
            [-0.37656025914222707, -1.4872865270403788, -0.26020224111555407],
            [0, 0, 0],
            [-0.950807378250827, -0.7009425028718902, 0.3072128584639459],
        ])

    def test_plot_uses_percentage_points_and_preserves_missing_runs(self):
        helper.main("check", self.root)
        summary = self.root / "summary.csv"
        with summary.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["scope", "chain", "sigma", "planned", "available", "kea_mean", "kea_sd",
                             "known_false_rejection_mean", "known_false_rejection_sd",
                             "other_unknown_recall_mean", "other_unknown_recall_sd",
                             "kea_loss_pp_mean", "kea_loss_pp_sd"])
            for scope in ("conditional", "end_to_end"):
                for i in range(11):
                    gap = i == 5 and scope == "conditional"
                    value = None if gap else 0 if i == 5 else .90 if i else .95
                    writer.writerow([scope, "All", i / 100, 5 if i else 1, 0 if i == 5 else 5 if i else 1,
                                     value, "", None if gap else .03, "", "", "",
                                     None if gap else 95 - 100 * value, ""])
        config = self.root / "plot.json"
        config.write_text(json.dumps(dict(key="key", selection="A", classifier="v14",
                                          source="builtin", k=15, warnings=[])))
        output = self.root / "figure.png"
        with patch("matplotlib.pyplot.close") as close:
            helper.main("plot", summary, config, output)
        self.assertTrue(output.read_bytes().startswith(b"\x89PNG"))
        kea, rejection, recall, loss = close.call_args.args[0].axes
        self.assertTrue(np.isnan(kea.lines[0].get_ydata()[5]))
        self.assertEqual(kea.lines[1].get_ydata()[5], 0)
        self.assertEqual(rejection.get_title(loc="left"), "Known False Rejection Rate (%)")
        self.assertEqual(rejection.lines[0].get_ydata()[1], 3)
        self.assertEqual(recall.get_title(loc="left"), "Unknown Recall (%)")
        self.assertIn("N/A · no Other labels", recall.texts[0].get_text())
        self.assertEqual(loss.lines[0].get_ydata()[1], 5)

        with summary.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["scope", "chain", "sigma", "planned", "available", "kea_mean", "kea_sd",
                             "known_false_rejection_mean", "known_false_rejection_sd", "other_unknown_recall_mean",
                             "other_unknown_recall_sd", "false_acceptance_mean", "false_acceptance_sd"])
            for scope in ("conditional", "end_to_end"):
                for i in range(11):
                    count = 5 if i else 1
                    writer.writerow([scope, "All", i / 100, count, count, "", "", "", "", .8, "", .2, ""])
        with patch("matplotlib.pyplot.close") as close:
            helper.main("plot", summary, config, output)
        kea, _, recall, acceptance = close.call_args.args[0].axes
        self.assertIn("N/A", kea.texts[0].get_text())
        self.assertEqual(len(recall.lines), 1)
        self.assertEqual(recall.lines[0].get_ydata()[0], 80)
        self.assertEqual(acceptance.lines[0].get_ydata()[0], 20)


if __name__ == "__main__":
    unittest.main()

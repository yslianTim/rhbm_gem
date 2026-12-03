from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from classification_fixed_metrics import IncompleteEvidence, REQUIRED, SUCCESS_BRANCH, fixed_evidence, gate, metrics


class FixedMetricsTest(unittest.TestCase):
    def test_full_targets_include_unavailable(self):
        value = metrics(Counter({("C", "C"): 90, ("N", "N"): 3, ("N", ""): 7}), "CNOS")
        self.assertEqual(value["accuracy"], Fraction(93, 100))
        self.assertEqual(value["ba"], Fraction(65, 100))
        self.assertEqual(value["coverage"], Fraction(93, 100))
        self.assertIsNone(value["elements"]["S"]["recall"])
        self.assertEqual(value["elements"]["N"]["precision"], 1)
        self.assertEqual(value["elements"]["N"]["f1"], Fraction(6, 13))
        scores = {source: value for source in REQUIRED}
        self.assertTrue(gate(scores)["accuracy_gate"])
        self.assertFalse(gate(scores)["joint_gate"])
        missing = metrics(Counter({("C", "C"): 80, ("C", ""): 20}), "CNOS")
        self.assertEqual(missing["accuracy"], Fraction(4, 5))

    def test_joint_gate_is_exact_per_source_and_rejects_missing(self):
        values = {pdb: {"ba": Fraction(99, 100), "accuracy": Fraction(99, 100)} for pdb in REQUIRED}
        self.assertTrue(gate(values)["joint_gate"])
        values["9EVX"]["ba"] = Fraction(84996, 100000)
        self.assertGreater(sum(v["ba"] for v in values.values()) / 3, Fraction(85, 100))
        self.assertEqual(f"{float(values['9EVX']['ba']):.2%}", "85.00%")
        self.assertFalse(gate(values)["joint_gate"])
        self.assertEqual(gate(values, integrity=True)["status"], "Incomplete")
        del values["6CVM"]
        self.assertEqual(gate(values)["status"], "Incomplete")

    def test_strict_fixed_evidence_accounting(self):
        with TemporaryDirectory() as folder:
            inventory, predictions = (Path(folder) / name for name in ("inventory.csv", "predictions.jsonl"))
            inventory.write_text("source,serial,element\n" + "".join(
                f"{source},{serial},{element}\n" for source in REQUIRED for serial, element in enumerate("CNOS")))
            rows = [dict(fold="VD-U3", task=task, source=source, policy=policy, serial=serial,
                         truth=element, prediction=element, branch=branches[0], failure="", integrated_failure="")
                    for task in ("CNO", "CNOS") for source in REQUIRED for policy, branches in SUCCESS_BRANCH.items()
                    for serial, element in enumerate(task)]

            def evaluate(records):
                predictions.write_text("".join(json.dumps(row) + "\n" for row in records))
                return list(fixed_evidence(predictions, inventory))

            self.assertEqual(len(evaluate(rows)), 60)
            unavailable = dict(rows[0], prediction="", branch="unavailable", failure="query-geometry-unavailable")
            result = evaluate([unavailable, *rows[1:]])[0]
            self.assertEqual(result[-1]["accuracy"], Fraction(2, 3))
            self.assertEqual(result[-2]["unavailable"], 1)
            with self.assertRaises(IncompleteEvidence):
                evaluate(rows[1:])
            for changed in (dict(truth="N"), dict(prediction="Fe"), dict(branch="future"),
                            dict(prediction="", failure="missing"), dict(branch="unavailable"), dict(fold="other")):
                with self.subTest(changed=changed), self.assertRaises(ValueError):
                    evaluate([rows[0] | changed, *rows[1:]])
            with self.assertRaisesRegex(ValueError, "Duplicate prediction"):
                evaluate([*rows, rows[0]])

            index = next(i for i, row in enumerate(rows) if row["policy"] == "B4")
            rows[index] |= dict(branch="geometry-fallback", integrated_failure="query-signal-unavailable")
            self.assertEqual(sum(branches["geometry-fallback"] for _, _, _, _, branches, _ in evaluate(rows)), 1)
            rows[index]["integrated_failure"] = "invalid-frozen-model"
            with self.assertRaisesRegex(ValueError, "Invalid Geometry fallback reason"):
                evaluate(rows)

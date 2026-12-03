from collections import Counter
from fractions import Fraction
import unittest

from classification_fixed_metrics import gate, metrics, REQUIRED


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

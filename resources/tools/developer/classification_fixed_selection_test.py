from fractions import Fraction
import unittest

from classification_fixed_evidence import BRANCHES
from classification_fixed_metrics import REQUIRED, IncompleteEvidence
from classification_fixed_selection import REGISTRY, select_policy


class FixedSelectionTest(unittest.TestCase):
    def setUp(self):
        self.evidence = {}
        for policy, (_, representation, _, branch) in REGISTRY.items():
            for source in REQUIRED:
                branches = dict.fromkeys(BRANCHES, 0)
                branches[branch or "geometry"] = 100
                self.evidence["CNOS", source, policy] = dict(
                    signal_representation=representation, ba=Fraction(4, 5), accuracy=Fraction(9, 10),
                    coverage=Fraction(1), predicted=100, targets=100, branches=branches,
                    signal_weight=1 if branch else 0, signal_active_columns=[0] if branch else [],
                    joint_run=source, joint_estimation_qualification="Passed")

    def policy(self, name, ba="0.9", accuracy="0.9", **kwargs):
        by_source = ba if isinstance(ba, tuple) else (ba,) * len(REQUIRED)
        for source, value in zip(REQUIRED, by_source):
            self.evidence["CNOS", source, name].update(ba=Fraction(value), accuracy=Fraction(accuracy), **kwargs)

    def choose(self):
        return select_policy(self.evidence)

    def test_jce_priority_and_control_exclusion(self):
        self.policy("B0", "1", "1")
        self.policy("B1")
        self.policy("B4", "0.88")
        self.policy("B5", "0.89")
        self.policy("B5-I", "1", "1")
        result = self.choose()
        self.assertEqual(result["qualified_policies"], ["B0", "B1", "B4", "B5"])
        self.assertEqual(result["ranking_order"], ["B5", "B4"])
        self.assertEqual(result["secondary_jce_policy"], "B4")
        self.policy("B4", "0.90")
        self.assertEqual(self.choose()["selected_policy"], "B4")

    def test_lexicographic_ties(self):
        self.policy("B4", ("0.85", "0.9", "0.9"), "0.99")
        self.policy("B5", ("0.85", "0.9", "0.91"), "0.9")
        self.assertEqual(self.choose()["selected_policy"], "B5")
        self.policy("B5", ("0.85", "0.9", "0.9"), "0.9")
        self.assertEqual(self.choose()["selected_policy"], "B4")
        self.policy("B5", ("0.85", "0.9", "0.9"), "0.99", targets=101, coverage=Fraction(100, 101))
        self.assertEqual(self.choose()["selected_policy"], "B4")
        self.policy("B5", ("0.85", "0.9", "0.9"), "0.99", targets=100, coverage=Fraction(1))
        self.evidence = dict(reversed(list(self.evidence.items())))
        self.assertEqual(self.choose()["selected_policy"], "B4")
        self.policy("B3", ("0.85", "0.9", "0.9"), "0.99")
        self.assertEqual(self.choose()["selected_policy"], "B3")

    def test_exact_ranking_and_threshold(self):
        lower = Fraction(9, 10)
        higher = lower + Fraction(1, 10**30)
        self.assertEqual(float(lower), float(higher))
        self.policy("B4", lower)
        self.policy("B5", higher)
        self.assertEqual(self.choose()["selected_policy"], "B5")
        self.policy("B5", "0.84996")
        self.policy("B4", "0.85", "0.85")
        self.assertEqual(self.choose()["qualified_policies"], ["B4"])
        self.policy("B4", "0.85", "0.84996")
        self.assertEqual(self.choose()["status"], "No qualified policy")

    def test_no_effective_signal(self):
        self.policy("B0")
        self.policy("B2", signal_active_columns=[])
        self.policy("B4", signal_weight=0)
        self.policy("B5", branches=dict(dict.fromkeys(BRANCHES, 0), **{"geometry-fallback": 100}))
        result = self.choose()
        self.assertEqual(result["qualified_jce_inclusive_policies"], [])
        self.assertEqual(result["selected_policy"], "B0")
        self.assertEqual(result["fixed_domain_classification_objective"], "Achieved")
        self.assertEqual(result["jce_inclusive_classification_objective"], "Not Achieved")
        self.policy("B2", signal_active_columns=[0])
        self.assertEqual(self.choose()["selected_policy"], "B2")

    def test_incomplete_or_invalid_evidence_blocks_selection(self):
        self.policy("B4")
        self.evidence["CNOS", "8DQV", "B0"]["branches"]["integrity-failure"] = 1
        result = self.choose()
        self.assertIsNone(result["selected_policy"])
        self.assertEqual(result["status"], "Integrity Failed")
        for key in (("CNOS", "8DQV", "B5"), ("CNOS", "9EVX", "B0")):
            row = self.evidence.pop(key)
            with self.subTest(key=key), self.assertRaises(IncompleteEvidence):
                self.choose()
            self.evidence[key] = row

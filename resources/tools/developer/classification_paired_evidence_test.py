from unittest import TestCase, main

from classification_paired_evidence import compare


class PairedEvidenceTest(TestCase):
    def test_intersection_uses_fixed_identities_and_policy_specific_availability(self):
        def row(g, s, strict="1"):
            return dict(element="C", G2=g, GS_common_training=s,
                        geometry_eligible="1", signal_eligible=strict)
        clean = {1: row("C", "C"), 2: row("N", "C"), 3: row("C", "C", "0")}
        stress = {1: row("N", "C"), 2: row("C", "", "0"), 3: row("C", "N", "0")}
        result = compare(clean, stress, "G2", "GS_common_training")
        self.assertEqual(result["full_targets"], 3)
        self.assertEqual(result["cross_condition_common_targets"], 2)
        self.assertEqual(result["paired_clean_gain"], 0)
        self.assertEqual(result["paired_stress_gain"], 0)
        self.assertEqual(result["historical_common_compensation"], .5)
        self.assertEqual(result["paired_minus_historical"], -.5)

    def test_changed_truth_is_an_integrity_error(self):
        with self.assertRaisesRegex(ValueError, "identities or truth changed"):
            compare({1: {"element": "C"}}, {1: {"element": "N"}}, "G1", "GS")


if __name__ == "__main__":
    main()

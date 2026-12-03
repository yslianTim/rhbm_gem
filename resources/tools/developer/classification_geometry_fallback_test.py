from unittest import TestCase, main

from classification_geometry_fallback import attribution, decide


class GeometryFallbackTest(TestCase):
    def setUp(self):
        self.row = {"G1":"N", "G1_failure":"", "MT-M0":"", "MT-M0_failure":"missing-geometry-candidate",
                    "query_signal_available":"1", "geometry_feature_available":"1"}

    def test_predicts_from_the_original_geometry_only_for_availability(self):
        self.assertEqual(decide(self.row,"MT-M0",""),("N","geometry-fallback","missing-geometry-candidate"))
        self.row.update({"MT-M0_failure":"feature-or-source-ineligible", "query_signal_available":"0"})
        self.assertEqual(decide(self.row,"MT-M0",""),("N","geometry-fallback","query-signal-unavailable"))
        self.row["MT-M0_failure"] = "conditional-preprocessing-unavailable"
        self.assertEqual(decide(self.row,"MT-M0","missing-training-class"),("N","geometry-fallback","missing-training-class"))
        self.assertEqual(decide(self.row,"MT-M0","numeric-overflow"),("","integrity-failure","conditional-preprocessing-unavailable"))

    def test_integrity_failures_are_not_masked(self):
        for failure in ("model-fingerprint-mismatch","squared-distance-bound-overflow","invalid-joint-provenance",""):
            self.row["MT-M0_failure"] = failure
            self.assertEqual(decide(self.row,"MT-M0",""),("","integrity-failure",failure))
        self.row.update({"G1":"", "G1_failure":"feature-or-source-ineligible", "geometry_feature_available":"0",
                         "MT-M0_failure":"feature-or-source-ineligible"})
        self.assertEqual(decide(self.row,"MT-M0",""),("","unavailable","query-geometry-unavailable"))

    def test_no_missing_and_zero_weight_endpoints(self):
        self.row.update({"MT-M0":"O","MT-M0_failure":""})
        self.assertEqual(decide(self.row,"MT-M0",""),("O","integrated",""))
        self.assertEqual(decide(self.row,"MT-M0","",0),("N","geometry-only",""))

    def test_exact_supported_class_attribution(self):
        rows = [dict(element="C",G1="C",Final="N",branch="integrated"),
                dict(element="C",G1="",Final="C",branch="geometry-fallback"),
                dict(element="N",G1="C",Final="N",branch="integrated"),
                dict(element="N",G1="C",Final="C",branch="geometry-fallback"),
                dict(element="N",G1="N",Final="",branch="unavailable")]
        result = attribution(rows,"G1","Final")
        self.assertAlmostEqual(sum(r["ba_contribution"] for r in result),0)
        self.assertEqual(sum(r["count"] for r in result),5)
        self.assertEqual({(r["before"],r["after"]) for r in result},
                         {("correct","wrong"),("missing","correct"),("wrong","correct"),
                          ("wrong","wrong"),("correct","missing")})


if __name__ == "__main__":
    main()

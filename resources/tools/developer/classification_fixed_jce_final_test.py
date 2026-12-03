from copy import deepcopy
from fractions import Fraction
import json
import unittest

from classification_fixed_evidence import exact_json
from classification_fixed_jce_final import build_frozen_policy, verify_frozen_state


class FixedJceFreezeTest(unittest.TestCase):
    def test_complete_integrated_state_and_tampering(self):
        def state(packed):
            return dict(scaler={"columns": [{"packed": packed}]}, identities={"8RQB": [[1, 4]]},
                        pooled_class_priors=[0.25] * 4)

        definition = dict(name="B4", representation="Y2", k=15, kg=51, alpha=0.5, signal_weight=0.1,
                          state=state(4), matched_geometry=state(2))
        fitted = dict(fitted_states=[dict(task="CNOS", full_geometry=state(0), standalone=[],
                                          integrated=[definition])], B1=dict(k=15, alpha=0.5),
                      scaler_contract="S0", ordering="canonical", fallback="natural failures",
                      acceptance="BA and Accuracy", benchmark_exposure="fixed benchmark")
        selection = dict(status="Selected", selected_policy="B4", qualified_policies=["B4", "B5"],
                         selection_contract="fixed-unsharpened-jce-priority", selection_contract_version=1,
                         selection_origin="Fixed benchmark", ranking_order=["B4", "B5"], secondary_jce_policy="B5",
                         policy_evidence={"B4": {"qualification_status": "Qualified JCE-inclusive"}},
                         policy_ranking_metrics={"B4": {"worst_ba": Fraction(9, 10)}})
        selection |= dict.fromkeys(("dataset_manifest_sha256", "target_inventory_sha256",
                                    "baseline_manifest_sha256", "joint_inventory_sha256", "prediction_sha256"), "hash")
        source = dict(source_id="8RQB", source_role="training", model_sha256="m", map_sha256="v",
                      selected_chains=["A"], target_inventory={"CNOS": 4})
        dataset = dict(sources=[source], training_domain="TD-U8", validation_domain="VD-U3")
        ledger = dict(sources=[dict(joint_run="run", features_sha256="features", qualification="Passed")],
                      joint_plan_sha256="plan", feature_contract="F1/Y2/Y5-fixed-v1")
        expected = build_frozen_policy(selection, dataset, ledger, fitted, "selection", "commit", "stats")
        canonical = json.loads(json.dumps(expected, default=exact_json))
        verify_frozen_state(canonical, expected)
        frozen = canonical["fitted_states"]["CNOS"]
        self.assertEqual(frozen["integrated"], definition["state"])
        self.assertEqual(frozen["qualified_geometry"], definition["matched_geometry"])
        self.assertEqual(frozen["full_geometry_fallback"], fitted["fitted_states"][0]["full_geometry"])
        self.assertEqual(frozen["fallback_definition"], fitted["B1"])
        task = ("fitted_states", "CNOS")
        for path in (
            ("policy",), ("contract",), ("representation",), ("ranking_order", 0), ("selection_evidence_sha256",),
            ("selection_contract_version",), ("target_inventory_sha256",), ("sources", 0, "joint_run"),
            ("sources", 0, "features_sha256"), (*task, "definition", "signal_weight"),
            (*task, "definition", "k"), (*task, "definition", "kg"), (*task, "definition", "alpha"),
            (*task, "integrated", "scaler", "columns", 0, "packed"), (*task, "qualified_geometry", "scaler"),
            (*task, "full_geometry_fallback", "pooled_class_priors", 0), (*task, "integrated", "identities"),
        ):
            tampered = deepcopy(canonical)
            item = tampered
            for key in path[:-1]:
                item = item[key]
            item[path[-1]] = "tampered"
            with self.subTest(path=path), self.assertRaises(ValueError):
                verify_frozen_state(tampered, expected)
        fitted["B1"]["k"] = 3
        with self.assertRaisesRegex(ValueError, "must share k and alpha"):
            build_frozen_policy(selection, dataset, ledger, fitted, "selection", "commit", "stats")

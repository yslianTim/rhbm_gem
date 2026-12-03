import copy
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from classification_fixed_sources import catalog, inventory, NORMALIZATION, verify_registry


class FixedSourcesTest(unittest.TestCase):
    def setUp(self):
        self.data = Path("/fixed")
        self.sources = []
        for entry, role, family, group, parent, directory, evidence in catalog(self.data):
            self.sources.append(dict(
                source_id=entry["pdb"], pdb_accession=entry["pdb"], emdb_accession=entry["emdb"],
                source_role=role, biological_family_id=family, reconstruction_group_id=group,
                experimental_parent_id=parent, model_path=str(directory / entry["model"]),
                map_path=str(directory / entry["map"]), selected_chains=entry["chains"],
                resolution_angstrom=entry["resolution_angstrom"], resolution_method="FSC 0.143 CUT-OFF",
                map_processing="user-designated unsharpened", map_processing_provenance=evidence,
                model_sha256=entry["pdb"], map_sha256=entry["emdb"], admission_status="in-scope",
                map_normalization_contract=NORMALIZATION))
        self.manifest = dict(contract="fixed-unsharpened-v1", training_domain="TD-U8",
                             validation_domain="VD-U3", sources=self.sources)

    @patch.object(Path, "is_file", return_value=True)
    def test_allowlists_and_contract(self, _):
        verify_registry(self.manifest, self.data, verify_bytes=False)
        self.assertEqual([s["source_id"] for s in self.sources[8:]], ["8DQV", "9EVX", "6CVM"])
        self.assertEqual(len([s for s in self.sources if s["source_role"] == "training"]), 8)
        for index, field, value in [
            (0, "source_id", "7A5V"), (8, "source_id", "8F7K"),
            (8, "source_role", "training"), (0, "source_role", "validation"),
            (0, "map_processing", "sharpened"), (0, "map_processing", "unknown"),
            (8, "map_path", "/other/unsharpened.map"), (9, "selected_chains", ["A"]),
            (0, "resolution_angstrom", 2.0), (0, "resolution_method", "voxel spacing"),
            (0, "source_id", "7A6A"), (0, "admission_status", "unavailable"),
        ]:
            with self.subTest(field=field, value=value):
                changed = copy.deepcopy(self.manifest)
                changed["sources"][index][field] = value
                with self.assertRaises(ValueError):
                    verify_registry(changed, self.data, verify_bytes=False)
        changed = copy.deepcopy(self.manifest)
        for key in ("model_sha256", "map_sha256"):
            changed["sources"][1][key] = changed["sources"][0][key]
        with self.assertRaisesRegex(ValueError, "Duplicate Model/Map"):
            verify_registry(changed, self.data, verify_bytes=False)

    @patch.object(Path, "is_file", return_value=False)
    def test_missing_files_are_rejected(self, _):
        with self.assertRaisesRegex(ValueError, "unavailable"):
            verify_registry(self.manifest, self.data, verify_bytes=False)

    @patch.object(Path, "is_file", return_value=True)
    def test_fingerprints(self, _):
        hashes = {row[key + "_path"]: row[key + "_sha256"] for row in self.sources for key in ("model", "map")}
        with patch("classification_fixed_sources.digest", side_effect=lambda path: hashes[str(path)]):
            verify_registry(self.manifest, self.data)
            for field in ("model_sha256", "map_sha256"):
                with self.subTest(field=field):
                    changed = copy.deepcopy(self.manifest)
                    changed["sources"][0][field] = "changed"
                    with self.assertRaisesRegex(ValueError, "fingerprint mismatch"):
                        verify_registry(changed, self.data)

    def test_inventory_retains_out_of_scope_elements_and_rejects_duplicate(self):
        source = dict(source_id="8DQV", admission_status="in-scope")
        manifest = dict(sources=[source])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "atoms.csv"
            atoms = "source,serial,element,stratum\n8DQV,1,C,polymer\n8DQV,2,Fe,ligand-or-other\n"
            path.write_text(atoms)
            inventory(manifest, path)
            self.assertEqual(source["target_inventory"]["elements"], {"C": 1, "Fe": 1})
            self.assertEqual(source["target_inventory"]["CNOS"], 1)
            path.write_text(atoms + "8DQV,2,C,polymer\n")
            with self.assertRaisesRegex(ValueError, "Duplicate canonical atom"):
                inventory(manifest, path)

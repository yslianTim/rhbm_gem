import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase, main
from unittest.mock import patch

from classification_apoferritin_cohort import digest
from classification_apoferritin_external import prepare


class ExternalCoordinateReplayTest(TestCase):
    def test_replay_preserves_requested_condition_and_model_only_inventory(self):
        with TemporaryDirectory() as temporary:
            directory = Path(temporary).resolve()
            (directory / "source.cif").write_text("original coordinates")
            (directory / "volume.map").write_bytes(b"fixed observations")
            source = dict(pdb="SOURCE", tier="V4", emdb="EMD-001", map="volume.map", chains=["A"],
                          family="held-out", model="source.cif", admission="in-scope",
                          model_sha256=digest(directory/"source.cif"), map_sha256=digest(directory/"volume.map"))
            inventory, mapping = directory/"inventory.json", directory/"mapping.json"
            inventory.write_text(json.dumps({"sources": [source]}))
            mapping.write_text("{}")
            output = directory/"result"
            args = SimpleNamespace(inventory=inventory, data_directory=directory, database_mapping=mapping,
                                   output=output, coordinate_sigma=.025, coordinate_seed=20261201, jobs=1,
                                   runner=directory/"runner")

            def run(command, stdout, **_):
                shifted = Path(command[6])
                self.assertEqual(shifted.name, "source-coordinates.cif")
                self.assertEqual(command[7:11], ["0.025", "20261201", "0", "1"])
                self.assertEqual(Path(command[2]), directory/"volume.map")
                shifted.write_text("shifted coordinates")
                stdout.write(json.dumps(dict(key="source", sigma=.025, seed=20261201, source_index=0,
                    selected_chains=["A"], original_model_sha256=source["model_sha256"],
                    map_sha256=source["map_sha256"], model_sha256=digest(shifted)))+"\n")
                return subprocess.CompletedProcess(command, 1)

            with patch("classification_apoferritin_external.inspect_inputs", return_value=dict(source)), \
                 patch("classification_apoferritin_external.subprocess.run", side_effect=run), \
                 patch("classification_apoferritin_external.inspect_run",
                       side_effect=ValueError("Missing persisted Model or Joint result")):
                prepare(args)
            ledger = json.loads((output/"non_apoferritin_validation_manifest.json").read_text())["sources"]
            self.assertEqual(len(ledger), 1)
            self.assertTrue(ledger[0]["model_only_geometry_allowed"])
            self.assertEqual(ledger[0]["model_sha256"], digest(Path(ledger[0]["model"])))
            self.assertEqual(ledger[0]["map_sha256"], source["map_sha256"])
            self.assertEqual(json.loads((output/"classification_dataset_manifest.json").read_text())["sources"], [])


if __name__ == "__main__":
    main()

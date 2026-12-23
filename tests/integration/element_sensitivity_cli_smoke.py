"""Exercise the installed-style CLI on a small, fully reproducible Joint fit."""
import csv
import importlib.util
import json
from pathlib import Path
import sys
import tempfile

from element_model_training_cli_smoke import digest, make_snapshot, run


def main(executable):
    with tempfile.TemporaryDirectory(prefix="sensitivity inputs ") as temporary:
        root = Path(temporary)
        database = make_snapshot(executable, root, "query", 3)
        model = root / "query.cif"
        density = next((root / "query").glob("*.map"))
        # Keep one non-hydrogen target with an unknown original label.
        model.write_text(model.read_text().replace("ATOM 1 C CA", "ATOM 1 X CA"))
        run(executable, "potential_joint", "-a", model, "-m", density, "-d", database, "-k", "query", "-v", 0)
        rhbm = root / "derived.sqlite"
        run(executable, "potential_rhbm", "-d", database, "-k", "query", "--output-database", rhbm)
        model = model.rename(root / "moved.mmcif")
        density = density.rename(root / "moved.map")
        ids = root / "ids.txt"
        result = root / "results"
        command = [executable, "element_prediction", "-d", database, "-k", "query", "-o", result, "--atom-ids", ids]
        sensitivity = [*command, "--coordinate-sensitivity", "-a", model, "-m", density]
        ids.write_text("1\n")
        assert "require --coordinate-sensitivity" in run(*command, "-m", density, success=False)
        assert "usable non-hydrogen labels" in run(*sensitivity, success=False)
        ids.write_text("4\n1\n3\n")
        assert "Supply --model" in run(*command, "--coordinate-sensitivity", success=False)
        wrong = root / "wrong.cif"
        wrong.write_bytes(model.read_bytes() + b"\n")
        assert "model SHA-256 mismatch" in run(*command, "--coordinate-sensitivity", "-a", wrong,
                                                "-m", density, success=False)
        assert not list(result.iterdir())

        paired = [executable, "element_prediction", "-d", rhbm, "--joint-database", database,
                  "-k", "query", "-o", result, "--atom-ids", ids, "--coordinate-sensitivity", "-a", model]
        assert "Supply --map" in run(*paired, success=False)
        inputs = {p: digest(p) for p in (model, density, ids, database, rhbm)}
        log = run(*paired, "-m", density, "--evaluate-labels", "-j", 2)
        assert log.count("Element Prediction Performance") == 1
        prefix = "query_element_prediction"
        meta = json.loads((result / f"{prefix}_sensitivity_metadata.json").read_text())
        base = json.loads((result / f"{prefix}_metadata.json").read_text())
        assert meta["map_bytes_reread"] and not base["provenance"]["map_bytes_reread"]
        assert (meta["output_count"], meta["target_count"], meta["labeled_count"]) == (40, 3, 2)
        assert meta["baseline_csv_sha256"] == base["csv_sha256"] == digest(result / f"{prefix}.csv")
        assert len(meta["vectors"]) == 5 and all(v["eligible"] == 40 for v in meta["vectors"])
        assert all(row["qualified"] == row["available"] == row["legacy_available"]
                   and not row["legacy_donor_unavailable"] for row in meta["availability"])
        with (result / f"{prefix}_sensitivity_runs.csv").open(newline="") as stream:
            runs = list(csv.DictReader(stream))
        assert len(runs) == 51 and runs[1]["available"] == "1" and runs[1]["csv_sha256"]
        assert all(r["known_support"] == r["other_support"] == r["excluded"] == "1"
                   and r["n_recall"] == "" for r in runs)
        assert len((result / f"{prefix}_sensitivity_summary.csv").read_text().splitlines()) == 67
        assert (result / f"{prefix}_sensitivity.png").read_bytes().startswith(b"\x89PNG")
        assert all(digest(path) == before for path, before in inputs.items())
        assert len(list(result.iterdir())) == 6


if __name__ == "__main__":
    if any(importlib.util.find_spec(name) is None for name in ("numpy", "gemmi", "matplotlib")):
        sys.exit(77)
    main(Path(sys.argv[1]).resolve())

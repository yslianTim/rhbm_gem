from __future__ import annotations

import json
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from contextlib import closing
from pathlib import Path

import rhbm_gem_module as rgm


PROJECT_ROOT = Path(__file__).resolve().parents[2]


def read_only(path: Path) -> closing[sqlite3.Connection]:
    return closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True))


def run_script(script_name: str, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(PROJECT_ROOT / "resources" / "examples" / "python" / script_name), *args],
        cwd=PROJECT_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )


def ensure_execute(result: rgm.CommandResult, step_name: str) -> None:
    details = "\n".join(
        f"{issue.option_name}: {issue.message}"
        for issue in result.issues
    )
    if result.succeeded:
        return
    raise AssertionError(
        f"{step_name} failed.\n{details}"
    )


def stage_quickstart_inputs(workdir: Path) -> None:
    data_dir = workdir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    model_path = data_dir / "6Z6U.cif"
    template = (PROJECT_ROOT / "tests" / "fixtures" / "test_model.cif").read_text()
    model_path.write_text(template.split("ATOM 1 C CA", 1)[0]
                          + "ATOM 2 C CA B ALA A 1 0.5 0.0 0.0 0.6 0.0 1\n"
                          + "ATOM 1 C CA A ALA A 1 0.0 0.0 0.0 0.4 0.0 1\n#\n")

    simulation_request = rgm.MapSimulationRequest()
    simulation_request.model_file_path = str(model_path)
    simulation_request.output_dir = str(data_dir)
    simulation_request.map_file_name = "emd_11103_additional"
    simulation_request.blurring_width_list = [1.50]
    ensure_execute(rgm.RunCommand(simulation_request), "RunCommand(MapSimulationRequest)")

    generated_maps = sorted(data_dir.glob("emd_11103_additional_*.map"))
    assert len(generated_maps) == 1, generated_maps
    generated_maps[0].replace(data_dir / "emd_11103_additional.map")


def assert_quickstart_smoke() -> None:
    with tempfile.TemporaryDirectory(prefix="rhbm_quickstart_smoke_") as temp_dir:
        workdir = Path(temp_dir) / "quickstart_output"
        stage_quickstart_inputs(workdir)

        result = run_script("00_quickstart.py", "--workdir", str(workdir), "--skip-download")
        output = f"{result.stdout}\n{result.stderr}"

        # One atom cannot supply the width calibration donors.
        assert result.returncode in (2, 3), output
        assert "Joint diagnostics saved for 6z6u" in result.stdout, output
        assert not list((workdir / "data").glob("*.geometry.json")), output
        with read_only(workdir / "data" / "joint.sqlite") as db:
            assert db.execute("SELECT serial_id FROM model_joint_geometry").fetchall() == [(1,)], output
            diagnostic, = db.execute("SELECT result_json FROM model_joint_result WHERE key_tag='6z6u'").fetchone()
        assert json.loads(diagnostic)["runtime_convergence"] != "passed", output
        assert not (workdir / "data" / "qscore.sqlite").exists(), output
        assert not (workdir / "data" / "rhbm.sqlite").exists(), output


def assert_end_to_end_smoke() -> None:
    with tempfile.TemporaryDirectory(prefix="rhbm_examples_smoke_") as temp_dir:
        workdir = Path(temp_dir) / "pipeline_output"
        data_dir = workdir / "data"
        data_dir.mkdir(parents=True, exist_ok=True)

        staged_examples = (
            ("6Z6U.cif", "emd_11103_additional.map"),
            ("6DRV.cif", "emd_8908_additional.map"),
            ("9GXM.cif", "emd_51667_additional_1.map"),
        )

        for model_name, map_name in staged_examples:
            model_path = data_dir / model_name
            shutil.copyfile(PROJECT_ROOT / "tests" / "fixtures" / "test_model.cif", model_path)

            simulation_request = rgm.MapSimulationRequest()
            simulation_request.model_file_path = str(model_path)
            simulation_request.output_dir = str(data_dir)
            simulation_request.map_file_name = Path(map_name).stem
            simulation_request.blurring_width_list = [1.50]
            if model_name == "6DRV.cif":
                header = model_path.read_text().split("ATOM 1 C CA", 1)[0]
                atoms = [f"ATOM {i+1} C CA . ALA A {i+1} {3+7*(i%5)} {3+7*(i//5)} 3.0 1.0 0.0 1"
                         for i in range(25)]
                model_path.write_text(header + "\n".join(atoms) + "\n#\n")
                simulation_request.potential_model_choice = rgm.PotentialModel.SINGLE_GAUS
                simulation_request.blurring_width_list = [.5]
            ensure_execute(rgm.RunCommand(simulation_request), "RunCommand(MapSimulationRequest)")

            generated_maps = sorted(data_dir.glob(f"{Path(map_name).stem}_*.map"))
            assert len(generated_maps) == 1, generated_maps
            generated_maps[0].replace(data_dir / map_name)

        result = run_script("01_end_to_end_from_three_examples.py", "--workdir", str(workdir), "--skip-download")

        output = f"{result.stdout}\n{result.stderr}"
        assert result.returncode in (2, 3), output
        assert "QScore analysis for 6drv" in result.stdout, output
        assert "QScore analysis for 6z6u" not in result.stdout, output
        assert "QScore analysis for 9gxm" not in result.stdout, output
        assert "RHBM analysis for 6drv" in result.stdout, output
        assert "RHBM analysis for 6z6u" not in result.stdout, output
        assert "RHBM analysis for 9gxm" not in result.stdout, output
        with read_only(data_dir / "joint.sqlite") as db:
            runs = {
                key: json.loads(doc)["joint_run_id"]
                for key, doc in db.execute("SELECT key_tag, result_json FROM model_joint_result")
            }
        assert runs.keys() == {"6z6u", "6drv", "9gxm"}, output
        expected = [("6drv", runs["6drv"])]
        with read_only(data_dir / "qscore.sqlite") as db:
            assert db.execute("SELECT key_tag, parent_joint_run_id FROM qscore_run").fetchall() == expected, output
        with read_only(data_dir / "rhbm.sqlite") as db:
            assert db.execute("SELECT key_tag, parent_joint_run_id FROM model_rhbm_run").fetchall() == expected, output
            stage, = db.execute("SELECT result_json FROM model_stage_result WHERE key_tag='6drv'").fetchone()
        assert json.loads(stage)["groups"], output


def main() -> int:
    assert_quickstart_smoke()
    assert_end_to_end_smoke()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

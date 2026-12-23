from __future__ import annotations

import hashlib
import json
import os
import shutil
import sqlite3
import struct
import tempfile
from pathlib import Path

import rhbm_gem_module as m


PROJECT_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTAL_FEATURE_ENABLED = (
    os.environ.get("RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE", "OFF").upper() == "ON"
)

EXPECTED_COMMON_FIELDS = {
    "job_count",
    "verbosity",
    "output_dir",
}

DATABASE_REQUEST_TYPES = {
    "ElementPredictionRequest",
    "PotentialJointRequest",
    "PotentialRhbmRequest",
    "QScoreRequest",
    "PotentialDisplayRequest",
    "ResultDumpRequest",
}


def assert_module_surface() -> None:
    assert hasattr(m, "CommandDiagnostic")
    assert hasattr(m, "CommandResult")
    assert hasattr(m, "CommandOutcome")
    assert hasattr(m.CommandOutcome, "JOINT_NOT_CONVERGED")
    for name in ("QSCORE_COMPLETED", "QSCORE_PARTIAL", "QSCORE_UNAVAILABLE"):
        assert hasattr(m.CommandOutcome, name)
    assert hasattr(m, "RunCommand")
    assert not hasattr(m, "PotentialAnalysisRequest")
    assert hasattr(m, "write_joint_geometry_manifest")
    assert hasattr(m, "ElementPredictionRequest")
    assert hasattr(m, "ElementModelTrainingRequest")
    assert not hasattr(m, "AtomClassificationRequest")
    assert not hasattr(m, "UmapEmbeddingRequest")
    assert not hasattr(m, "AtomFeatureEmbeddingRequest")
    assert hasattr(m, "PainterType")
    assert not hasattr(m.PainterType, "QSCORE")
    assert hasattr(m, "PrinterType")
    assert hasattr(m.PrinterType, "JOINT_ESTIMATES")
    assert hasattr(m.PrinterType, "ATOM_OUTLIER")
    assert hasattr(m, "TesterType")
    assert hasattr(m.TesterType, "BENCHMARK")
    assert hasattr(m, "SphereSamplingMethod")
    assert int(m.SphereSamplingMethod.FIBONACCI_DETERMINISTIC) == 2
    assert int(m.SphereSamplingMethod.SPIRAL_DETERMINISTIC) == 3

    if EXPERIMENTAL_FEATURE_ENABLED:
        assert hasattr(m, "MapVisualizationRequest")
        assert hasattr(m, "PositionEstimationRequest")
    else:
        assert not hasattr(m, "MapVisualizationRequest")
        assert not hasattr(m, "PositionEstimationRequest")

    for old_run_name in (
        "RunPotentialAnalysis",
        "RunPotentialDisplay",
        "RunResultDump",
        "RunMapSimulation",
        "RunRHBMTest",
        "RunMapVisualization",
        "RunPositionEstimation",
    ):
        assert not hasattr(m, old_run_name)


def assert_request_objects_are_usable() -> None:
    request_types = [
        m.ElementPredictionRequest,
        m.ElementModelTrainingRequest,
        m.PotentialJointRequest,
        m.PotentialRhbmRequest,
        m.QScoreRequest,
        m.PotentialDisplayRequest,
        m.ResultDumpRequest,
        m.MapSimulationRequest,
        m.RHBMTestRequest,
    ]
    if EXPERIMENTAL_FEATURE_ENABLED:
        request_types.extend(
            [
                m.MapVisualizationRequest,
                m.PositionEstimationRequest,
            ]
        )

    for request_type in request_types:
        request = request_type()
        missing = [field for field in EXPECTED_COMMON_FIELDS if not hasattr(request, field)]
        assert not missing, f"{request_type.__name__} missing fields: {missing}"
        has_database_path = hasattr(request, "database_path")
        assert has_database_path == (request_type.__name__ in DATABASE_REQUEST_TYPES), (
            f"{request_type.__name__} database_path presence mismatch"
        )

    prediction = m.ElementPredictionRequest()
    prediction.joint_database = "parent.sqlite"
    assert Path(prediction.joint_database).name == "parent.sqlite"
    assert not hasattr(prediction, "assume_cnos")
    assert prediction.evaluate_labels is False
    assert prediction.coordinate_sensitivity is False
    prediction.coordinate_sensitivity = True
    prediction.model_file_path = "original.cif"
    prediction.map_file_path = "original.map"
    assert prediction.coordinate_sensitivity and Path(prediction.model_file_path).name == "original.cif"
    assert Path(prediction.map_file_path).name == "original.map"
    prediction.evaluate_labels = True
    prediction.element_model_file = "model.json"
    assert prediction.evaluate_labels is True
    assert Path(prediction.element_model_file).name == "model.json"
    training = m.ElementModelTrainingRequest()
    training.training_manifest = "training.json"
    assert Path(training.training_manifest).name == "training.json"
    assert not m.RunCommand(training).succeeded

    simulation = m.MapSimulationRequest()
    simulation.model_file_path = str(PROJECT_ROOT / "tests" / "fixtures" / "test_model.cif")
    simulation.output_dir = "runtime_smoke_output"
    simulation.blurring_width_list = [1.50]

    assert Path(simulation.model_file_path).name == "test_model.cif"
    assert Path(simulation.output_dir) == Path("runtime_smoke_output")
    assert simulation.blurring_width_list == [1.50]
    assert simulation.exclude_hydrogen is False
    assert simulation.only_backbone is False
    simulation.exclude_hydrogen = True
    simulation.only_backbone = True
    assert simulation.exclude_hydrogen is True
    assert simulation.only_backbone is True

    analysis = m.PotentialJointRequest()
    assert analysis.simulation_flag is False
    assert not hasattr(analysis, "estimator")
    assert not hasattr(m, "PotentialEstimator")
    assert analysis.selected_chain_ids == []
    analysis.selected_chain_ids = ["A", "B", "C"]
    assert analysis.selected_chain_ids == ["A", "B", "C"]
    analysis.selected_chain_ids = []
    assert analysis.selected_chain_ids == []
    for removed_field_name in (
        "simulated_map_resolution",
        "map_normalization_flag",
        "exclude_hydrogen",
        "only_backbone",
        "asymmetry_flag",
        "sampling_method",
        "enable_second_stage_failed_only_refinement",
    ):
        assert not hasattr(analysis, removed_field_name), (
            f"PotentialJointRequest still exposes {removed_field_name}"
        )
    for removed_field_name in (
        "sampling_profile_choice",
        "sampling_size",
        "sampling_range_min",
        "sampling_range_max",
        "sampling_height",
        "training_alpha_min",
        "training_alpha_max",
        "training_alpha_step",
        "training_report_dir",
        "training_alpha_flag",
        "alpha_r",
        "alpha_g",
    ):
        assert not hasattr(analysis, removed_field_name), (
            f"PotentialJointRequest still exposes {removed_field_name}"
        )
    assert not hasattr(m.PotentialRhbmRequest(), "map_file_path")
    assert not hasattr(m.QScoreRequest(), "model_file_path")
    display = m.PotentialDisplayRequest()
    for request in (display, m.ResultDumpRequest()):
        request.joint_database = "parent.sqlite"
        assert Path(request.joint_database).name == "parent.sqlite"
        request.joint_databases = {"a": "a.sqlite", "b": Path("b.sqlite")}
        assert request.joint_databases == {"a": Path("a.sqlite"), "b": Path("b.sqlite")}
    display.qscore_database = "qscore.sqlite"
    assert Path(display.qscore_database).name == "qscore.sqlite"
    assert not hasattr(display, "map_file_path")
    assert display.painter_choice == m.PainterType.GAUS
    assert int(m.PainterType.SIGNAL) == 5
    display.painter_choice = m.PainterType.SIGNAL
    assert display.painter_choice == m.PainterType.SIGNAL
    assert int(m.PainterType.COLLECTIVE) == 6
    display.painter_choice = m.PainterType.COLLECTIVE
    assert display.painter_choice == m.PainterType.COLLECTIVE


def has_issue(report, option_name: str) -> bool:
    return any(
        issue.option_name == option_name
        for issue in report.issues
    )


def assert_command_result_runtime_behavior() -> None:
    report = m.RunCommand(m.MapSimulationRequest())
    assert isinstance(report, m.CommandResult)
    assert not report.succeeded
    assert has_issue(report, "-a,--model")

    analysis = m.PotentialJointRequest()
    analysis.saved_key_tag = ""
    report = m.RunCommand(analysis)
    assert isinstance(report, m.CommandResult)
    assert not report.succeeded
    assert has_issue(report, "-k,--save-key")


def assert_legacy_import(source: Path, downstream: Path, key: str) -> None:
    # Recreate v28's combined document from this small full-workflow fixture.
    archive = shutil.copyfile(downstream, source.with_name("legacy.sqlite"))
    with sqlite3.connect(source) as db:
        joint = json.loads(db.execute("SELECT result_json FROM model_joint_result").fetchone()[0])
        stage = json.loads(db.execute("SELECT result_json FROM model_stage_result").fetchone()[0])
        raw = b"".join(row[0] for row in db.execute(
            "SELECT values_f64le FROM model_joint_observation ORDER BY first_row"))
    with sqlite3.connect(archive) as db:
        derived = json.loads(db.execute("SELECT result_json FROM model_stage_result").fetchone()[0])
        stage.update(version=12, groups=derived["groups"])
        atoms = {atom["id"]: atom for atom in stage["atoms"]}
        geometry = joint["metadata"]
        for atom in derived["atoms"]:
            atoms[atom["id"]].update(atom)
            for sample in atom["peeling"]["samples"]:
                row = sample["original_row"]
                grid = int(joint["row_ids"][row])
                sample.update(grid=grid, raw_response=struct.unpack_from("<d", raw, row * 8)[0], position=[])
                for size, spacing, origin in zip(geometry["grid_size"], geometry["grid_spacing"],
                                                 geometry["origin"], strict=True):
                    grid, index = divmod(grid, size)
                    sample["position"].append(index * spacing + origin)
        db.execute("UPDATE model_stage_result SET result_json=?", (json.dumps(stage),))
        parent = joint.pop("joint_run_id")
        joint["schema_version"] = 28
        for field in ("geometry_sha256", "selection_sha256", "support_sha256"):
            del joint["metadata"][field]
        joint["contributor_reconstruction"] = json.loads(
            db.execute("SELECT reconstruction_json FROM model_rhbm_run").fetchone()[0])
        db.execute("CREATE TABLE model_joint_result (key_tag TEXT PRIMARY KEY, result_json TEXT NOT NULL, "
                   "FOREIGN KEY(key_tag) REFERENCES model_object(key_tag) ON DELETE CASCADE)")
        db.execute("INSERT INTO model_joint_result VALUES (?,?)", (key, json.dumps(joint)))
        db.executescript("""
            ALTER TABLE model_object DROP COLUMN record_kind;
            ALTER TABLE model_object DROP COLUMN rhbm_run_id;
            ALTER TABLE model_object DROP COLUMN payload_sha256;
            ALTER TABLE model_atom DROP COLUMN source_ordinal;
            ALTER TABLE model_atom DROP COLUMN residue;
            DROP TABLE model_rhbm_run;
            PRAGMA user_version=28;
        """)
    digest = hashlib.sha256(archive.read_bytes()).digest()
    target = archive.with_name("import.sqlite")
    m.import_legacy_joint(archive, key, target)
    assert hashlib.sha256(archive.read_bytes()).digest() == digest
    with sqlite3.connect(target) as db:
        saved = json.loads(db.execute("SELECT result_json FROM model_joint_result").fetchone()[0])
        assert saved["joint_run_id"] == parent and saved["contributor_reconstruction"] is None
        assert saved["components"] == joint["components"]
        assert db.execute("SELECT count(*) FROM model_atom").fetchone()[0] == 0
        assert db.execute("SELECT sum(length(values_f64le)) FROM model_joint_observation").fetchone()[0] == 8 * len(joint["row_ids"])


def assert_joint_workflow() -> None:
    with tempfile.TemporaryDirectory(prefix="rhbm_joint_python_") as directory:
        root = Path(directory)
        simulation = m.MapSimulationRequest()
        local_model = root / "input.cif"
        template_text = (PROJECT_ROOT / "tests" / "fixtures" / "test_model.cif").read_text()
        atom_marker = template_text.find("ATOM 1 C CA . ALA A 1")
        assert atom_marker >= 0
        atoms = []
        for index in range(25):
            serial = index + 1
            x, y = 3 + 7 * (index % 5), 3 + 7 * (index // 5)
            atoms.append(f"ATOM {serial} C CA . ALA A {serial} {x} {y} 3.0 1.0 0.0 1")
        local_model.write_text(template_text[:atom_marker] + "\n".join(atoms) + "\n#\n")
        simulation.model_file_path = local_model
        simulation.output_dir = root
        simulation.potential_model_choice = m.PotentialModel.SINGLE_GAUS
        simulation.blurring_width_list = [.5]
        simulation.grid_spacing = .5
        simulation.verbosity = 0
        simulation_result = m.RunCommand(simulation)
        assert simulation_result.succeeded
        assert simulation_result.outcome == m.CommandOutcome.COMPLETED
        analysis = m.PotentialJointRequest()
        analysis.selected_chain_ids = ["A"]
        analysis.model_file_path = simulation.model_file_path
        analysis.map_file_path = next(root.glob("*.map"))
        analysis.database_path = root / "joint.sqlite"
        analysis.verbosity = 0
        analysis_result = m.RunCommand(analysis)
        assert analysis_result.succeeded
        assert analysis_result.outcome == m.CommandOutcome.JOINT_QUALIFIED
        model_hash = hashlib.sha256(local_model.read_bytes()).hexdigest()
        map_path = Path(analysis.map_file_path)
        map_hash = hashlib.sha256(map_path.read_bytes()).hexdigest()
        rhbm = m.PotentialRhbmRequest()
        rhbm.database_path = analysis.database_path
        rhbm.model_key_tag = analysis.saved_key_tag
        rhbm.output_database = root / "rhbm.sqlite"
        rhbm.verbosity = 0
        assert not hasattr(rhbm, "selected_chain_ids")
        downstream = m.RunCommand(rhbm)
        assert downstream.succeeded and downstream.outcome == m.CommandOutcome.RHBM_COMPLETED
        assert_legacy_import(Path(analysis.database_path), Path(rhbm.output_database), analysis.saved_key_tag)
        local_model.unlink()
        scores = m.QScoreRequest()
        scores.database_path = analysis.database_path
        scores.model_key_tag = analysis.saved_key_tag
        scores.output_database = root / "qscore.sqlite"
        scores.map_file_path = map_path.rename(root / "moved.map")
        scores.verbosity = 0
        scoring = m.RunCommand(scores)
        assert scoring.succeeded and scoring.outcome == m.CommandOutcome.QSCORE_COMPLETED
        assert Path(scores.output_database).is_file()
        Path(scores.map_file_path).unlink()
        export = m.ResultDumpRequest()
        export.database_path = analysis.database_path
        export.model_key_tag_list = [analysis.saved_key_tag]
        export.printer_choice = m.PrinterType.JOINT_ESTIMATES
        export.output_dir = root
        assert m.RunCommand(export).succeeded
        saved = json.loads((root / "joint_result_model.json").read_text())
        assert saved["schema_version"] == 29
        assert saved["selection_domain"]["output_indices"] == list(range(25))
        assert saved["selection_domain"]["buffer_indices"] == []
        assert saved["atom_ids"] == [str(index) for index in range(1, 26)]
        assert saved["metadata"]["model_sha256"] == model_hash
        assert saved["metadata"]["map_sha256"] == map_hash
        normalization = saved["metadata"]["map_normalization"]
        assert normalization["requested"] is True
        assert normalization["applied"] is True
        assert normalization["divisor"] > 0
        assert len(saved["metadata"]["software"]["build_sha256"]) == 64
        assert "regular_certificate" not in saved
        assert all("regular_certificate" not in component for component in saved["components"])
        assert saved["parameterization_contract"] == "fixed-output-domain-buffer-expansion-v1"
        assert saved["assembled_state"] is not None
        assert "fixed_halos" not in saved
        assert saved["contributor_reconstruction"] is None and saved["joint_run_id"]
        assert saved["components"]
        assert saved["components"][0]["state"] is not None
        assert saved["components"][0]["stop_reason"] == "block-stationary"
        assert saved["components"][0]["candidate_diagnostic"]["convergence_criteria_id"] == "practical-v2"
        assert saved["runtime_convergence"] == "passed"
        assert saved["metadata"]["solver"]["bcd_local_search"] == "active-set-lm"
        calibration = next(item for item in saved["evidence"] if item["name"] == "global-width-calibration")
        assert calibration["status"] == "passed"
        assert "global-initial-stage-q50-k4" in calibration["reason"]
        export.database_path = rhbm.output_database
        assert not m.RunCommand(export).succeeded
        export.joint_databases = {analysis.saved_key_tag: analysis.database_path}
        assert m.RunCommand(export).succeeded
        combined = json.loads((root / "joint_result_model.json").read_text())
        assert combined["contributor_reconstruction"] is not None
        assert combined | {"contributor_reconstruction": None} == saved

        prediction = m.ElementPredictionRequest()
        prediction.database_path = analysis.database_path
        prediction.model_key_tag = analysis.saved_key_tag
        prediction.output_dir = root
        prediction.verbosity = 0
        assert m.RunCommand(prediction).succeeded
        metadata = json.loads((root / "model_element_prediction_metadata.json").read_text())
        assert metadata["output_format_version"] == 4
        assert metadata["model_format_version"] == 13
        assert metadata["classifier"]["geometry"] == "normalized-distance-sum-neighbor-means-and-weighted-angular-cosine-dispersion"
        assert metadata["classifier"]["signal"] == "integrated-jce-own-signal"
        assert metadata["classifier"]["feature_names"] == [
            "normalized_neighbor_distance_sum",
            "mean_4nn_distance",
            "mean_3nn_distance",
            "mean_2nn_distance",
            "relative_integrated_magnitude",
            "relative_width",
            "signed_integrated_charge_fraction",
            "robust_shell_contrast_1_2a",
            "weighted_angular_cosine_dispersion",
        ]
        prediction.database_path = rhbm.output_database
        prediction.joint_database = analysis.database_path
        prediction.output_dir = root / "paired"
        prediction.evaluate_labels = True
        assert m.RunCommand(prediction).succeeded


def main() -> int:
    assert_module_surface()
    assert_request_objects_are_usable()
    assert_command_result_runtime_behavior()
    assert_joint_workflow()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

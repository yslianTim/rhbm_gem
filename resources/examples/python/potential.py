"""Publish the example Joint runs before reading them for QScore and RHBM."""

from pathlib import Path

import rhbm_gem_module as rgm


def execute(command) -> rgm.CommandOutcome:
    result = rgm.RunCommand(command)
    if not result.succeeded:
        details = "\n".join(f"{issue.option_name}: {issue.message}" for issue in result.issues)
        raise RuntimeError(f"{type(command).__name__} failed.\n{details}")
    return result.outcome


def run_examples(workdir: Path, inputs: list[tuple[str, Path, Path]]) -> int:
    joint_db = workdir / "data" / "joint.sqlite"
    score_db = workdir / "data" / "qscore.sqlite"
    rhbm_db = workdir / "data" / "rhbm.sqlite"
    qualified = []
    status = 0

    print(f"Joint analysis and result dump in {joint_db}")
    for key, model, grid in inputs:
        if key in ("6z6u", "9gxm"):
            # Resolve ambiguous alternate conformers before the numerical command.
            manifest = model.with_suffix(".geometry.json")
            rgm.write_joint_geometry_manifest(model, manifest)
            model = manifest

        joint = rgm.PotentialJointRequest()
        joint.database_path = joint_db
        joint.model_file_path = model
        joint.map_file_path = grid
        joint.saved_key_tag = key
        joint.job_count = 4
        outcome = execute(joint)
        if outcome == rgm.CommandOutcome.JOINT_QUALIFIED:
            qualified.append(key)
        else:
            print(f"Joint diagnostics saved for {key} ({outcome.name}). Skipping QScore and RHBM.")
            status = 2 if outcome == rgm.CommandOutcome.JOINT_INITIALIZATION_FAILED else 3

        dump = rgm.ResultDumpRequest()
        dump.database_path = joint_db
        dump.output_dir = workdir
        dump.model_key_tag_list = [key]
        dump.printer_choice = rgm.PrinterType.JOINT_ESTIMATES
        execute(dump)

    for key in qualified:
        scores = rgm.QScoreRequest()
        scores.database_path = joint_db
        scores.model_key_tag = key
        scores.output_database = score_db
        outcome = execute(scores)
        print(f"QScore analysis for {key} in {score_db} ({outcome.name})")

        print(f"RHBM analysis for {key} in {rhbm_db}")
        rhbm = rgm.PotentialRhbmRequest()
        rhbm.database_path = joint_db
        rhbm.model_key_tag = key
        rhbm.output_database = rhbm_db
        if execute(rhbm) == rgm.CommandOutcome.RHBM_RECONSTRUCTION_UNAVAILABLE:
            print(f"Reconstruction unavailable for {key}. Skipping Gaussian export.")
            status = 4
            continue

        dump = rgm.ResultDumpRequest()
        dump.database_path = rhbm_db
        dump.joint_database = joint_db
        dump.output_dir = workdir
        dump.model_key_tag_list = [key]
        dump.printer_choice = rgm.PrinterType.GAUS_ESTIMATES
        execute(dump)

    print(f"Result dumps in {workdir}")
    return status

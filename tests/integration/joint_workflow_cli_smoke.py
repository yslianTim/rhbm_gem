"""Exercise the real CLI's joint analysis, persistence and export contract."""
from __future__ import annotations

import hashlib
import csv
import json
from pathlib import Path
import sqlite3
import struct
import shutil
import subprocess
import sys
import tempfile


def check_pdb(run, root: Path, map_path: Path, positions: list[tuple]) -> None:
    model, unknown = root / "input.pdb", root / "unknown.pdb"
    joint, rhbm = root / "pdb.sqlite", root / "pdb-rhbm.sqlite"
    rows = []
    for serial, x, y in reversed(positions):
        name, element = (" CA  ALA", "C") if serial % 2 else (" O   GLY", "O")
        row = f"ATOM  {serial:5d} {name} A{serial:4d}    {x:8.3f}{y:8.3f}{3.:8.3f}  1.00  0.00"
        rows.append(row if serial == 1 else row + f"          {element:>2}  ")
    model.write_text("\n".join(rows) + "\nEND\n")
    # Omit the element columns entirely. An atom named H still belongs to the non-H population.
    unknown.write_text("".join(f"HETATM{row[6:11]}  H   UNK {row[21:54]}  0.25 80.00\n" for row in rows) + "END\n")
    args = ("potential_joint", "-m", map_path, "-d", joint, "-v", 0)
    run(*args, "-a", model)
    run(*args, "-a", unknown, "-k", "unknown")
    with sqlite3.connect(joint) as db:
        fits = {key: json.loads(payload) for key, payload in db.execute("SELECT key_tag,result_json FROM model_joint_result")}
    a, b = fits["model"], fits["unknown"]
    assert a["metadata"]["model_sha256"] != b["metadata"]["model_sha256"]
    for field in ("geometry_sha256", "selection_sha256", "support_sha256"):
        assert a["metadata"][field] == b["metadata"][field]
    assert a["atom_ids"] == b["atom_ids"] == [str(i) for i, _, _ in positions]
    for left, right in zip(a["components"], b["components"], strict=True):
        assert (left["id"], left["atoms"]) == (right["id"], right["atoms"])
        for field in ("ac", "tau", "log_tau"):
            values = left["state"][field]
            fmt = f"<{len(values)}d"
            assert struct.pack(fmt, *values) == struct.pack(fmt, *right["state"][field])

    downstream = ("potential_rhbm", "-d", joint, "--output-database", rhbm, "-v", 0)
    run(*downstream)
    with sqlite3.connect(rhbm) as db:
        assert db.execute("SELECT DISTINCT component_key,atom_key FROM model_atom").fetchall() == [(0, 0)]
        groups = json.loads(db.execute("SELECT result_json FROM model_stage_result").fetchone()[0])["groups"]
        assert [(g["key"], g["members"]) for g in groups] == [(0, [i for i, _, _ in reversed(positions)])]
    run("result_dump", "-d", rhbm, "--joint-database", joint, "-k", "model", "--printer", "atom_pos", "-o", root)
    with next(root.glob("atom_position_list_*.csv")).open() as stream:
        residues = {int(row["SerialID"]): row["Residue"] for row in csv.DictReader(stream)}
    assert residues == {i: "ALA" if i % 2 else "GLY" for i, _, _ in positions}, residues
    for changed in (rows[0][:76] + " H  ", rows[0][:30] + "  31.125" + rows[0][38:]):
        model.write_text("\n".join([changed, *rows[1:]]) + "\nEND\n")
        run(*downstream, expected_exit=1)


def main() -> int:
    executable = str(Path(sys.argv[1]).resolve())
    model = Path(__file__).resolve().parents[1] / "fixtures" / "test_model.cif"
    with tempfile.TemporaryDirectory(prefix="rhbm_joint_cli_") as directory:
        root = Path(directory)
        local_model = root / "input.cif"
        template_text = model.read_text()
        atom_marker = template_text.find("ATOM 1 C CA . ALA A 1")
        assert atom_marker >= 0
        atoms = []
        positions = []
        for index in range(25):
            serial = index + 1
            x, y = 3 + 7 * (index % 5), 3 + 7 * (index // 5)
            if index == 0:
                x += 0.5  # Vary nearest-neighbor distance while keeping Joint supports disjoint.
            positions.append((serial, x, y))
            atoms.append(f"ATOM {serial} C CA . ALA A {serial} {x} {y} 3.0 1.0 0.0 1")
        local_model.write_text(template_text[:atom_marker] + "\n".join(atoms) + "\n#\n")
        model = local_model

        def run(*args: object, expected_exit: int | None = 0) -> str:
            result = subprocess.run([executable, *map(str, args)], capture_output=True, text=True)
            if expected_exit is None:
                assert result.returncode != 0, result.stdout + result.stderr
            else:
                assert result.returncode == expected_exit, result.stdout + result.stderr
            return result.stdout + result.stderr

        width = 0.5012345678901234  # The map filename rounds this to 0.50.
        run("map_simulation", "-a", model, "-o", root, "--potential-model", "single",
            "--blurring-width", width, "-g", ".5", "-v", "0")
        map_path = next(root.glob("*.map"))
        check_pdb(run, root, map_path, positions)
        # Keep the fitted centers, but trim the last Z planes through their outer QScore shells.
        cropped, boundary, unavailable = root / "edge.map", root / "edge.sqlite", root / "edge-scores.sqlite"
        content = bytearray(map_path.read_bytes())
        nx, ny, nz, mode = struct.unpack_from("<4i", content)
        assert mode == 2 and nz > 13
        struct.pack_into("<i", content, 8, 13)
        cropped.write_bytes(content[:1024 + nx * ny * 13 * 4])
        run("potential_joint", "-d", boundary, "-a", model, "-m", cropped, "-v", 0)
        assert "status=unavailable" in run("qscore", "-d", boundary, "--output-database", unavailable)
        with sqlite3.connect(unavailable) as db:
            assert db.execute("SELECT output_count,standard_available_count,paired_available_count,"
                              "standard_average_qscore FROM qscore_run").fetchone() == (25, 0, 0, None)
            assert all(value is None and json.loads(pair)["reason"] == "sample-outside-map"
                       for value, pair in db.execute("SELECT standard_qscore,post_joint_qscore_json FROM qscore_atom"))
        manifest = Path(str(map_path) + ".simulation.json")
        original_manifest = manifest.read_bytes()
        generator = json.loads(original_manifest)["generator"]
        simulated = root / "simulated.sqlite"
        args = ("potential_joint", "-a", model, "-m", map_path, "-d", simulated, "--simulation", "true", "-v", 0)
        run(*args)
        with sqlite3.connect(simulated) as db:
            assert db.execute("SELECT map_resolution FROM model_object").fetchone() == (width,)
        simulated_hash = hashlib.sha256(simulated.read_bytes()).digest()
        for section, field, value in (
            ("output", "map_sha256", "0" * 64),
            ("source", "model_sha256", "0" * 64),
            ("settings", "blurring_width", None),
            ("settings", "blurring_width", .9),
            ("settings", "coordinate_unit", "nm"),
            ("settings", "normalization_applied", True),
        ):
            record = json.loads(original_manifest)
            record[section][field] = value
            manifest.write_text(json.dumps(record))
            run(*args, expected_exit=1)
        invalid_width = json.loads(original_manifest)
        invalid_width["settings"].update(blurring_width=0, blurring_width_list=[0])
        legacy = dict(json.loads(original_manifest), schema_version=1)
        for invalid in ('{broken', '{"schema_version":2}', json.dumps(legacy), json.dumps(invalid_width)):
            manifest.write_text(invalid)
            run(*args, expected_exit=1)
        assert hashlib.sha256(simulated.read_bytes()).digest() == simulated_hash
        # An experimental fit ignores the adjacent simulation record.
        database = root / "joint.sqlite"
        run("potential_joint", "--select-chain", "A", "-a", model,
            "-m", map_path, "-d", database, "-k", "example", "-v", "0", expected_exit=0)
        manifest.write_bytes(original_manifest)
        model_hash = hashlib.sha256(model.read_bytes()).hexdigest()
        map_hash = hashlib.sha256(map_path.read_bytes()).hexdigest()
        source_hash = hashlib.sha256(database.read_bytes()).hexdigest()
        destination = root / "rhbm.sqlite"
        scores = root / "qscore.sqlite"
        rhbm = ("potential_rhbm", "-d", database, "-k", "example", "-v", "0")
        qscore = ("qscore", "-d", database, "-k", "example", "-v", "0")
        for alias in (database, root / "link.sqlite", root / "hardlink.sqlite"):
            if alias.name == "link.sqlite":
                alias.symlink_to(database)
            if alias.name == "hardlink.sqlite":
                alias.hardlink_to(database)
            run(*rhbm, "--output-database", alias, expected_exit=1)
            run(*qscore, "--output-database", alias, expected_exit=1)
        run(*rhbm, expected_exit=1)
        run(*qscore, expected_exit=1)
        run(*qscore, "--output-database", scores, "--map", "", expected_exit=1)
        run("potential_display", "-d", database, "-k", "example", "--painter", "signal",
            "--qscore-database", "", expected_exit=None)
        run("potential_joint", "-j", "xyz", expected_exit=1)
        run(*rhbm, "--output-database", destination, "--select-chain", "A", expected_exit=1)
        run(*qscore, "--output-database", scores, "--select-chain", "A", expected_exit=1)
        for option in ("-m", "--map"):
            assert "qscore" in run(*rhbm, "--output-database", destination, option, map_path, expected_exit=1)
        assert "--map" not in run("potential_rhbm", "--help")
        assert "--map" in run("qscore", "--help")
        removed = subprocess.run([executable, "potential_analysis"], capture_output=True, text=True)
        assert removed.returncode == 1 and "potential_joint" in removed.stderr and "potential_rhbm" in removed.stderr

        # Score the saved geometry before RHBM, without the original annotations.
        moved_model = model.rename(root / "relocated.cif")
        run(*qscore, "--output-database", scores)
        with sqlite3.connect(scores) as db:
            run_id, parent, snapshot_hash, source, digest, outputs, standard, paired = db.execute(
                "SELECT qscore_run_id,parent_joint_run_id,parent_sha256,source_sha256,map_sha256,output_count,"
                "standard_available_count,paired_available_count FROM qscore_run WHERE key_tag='example'"
            ).fetchone()
            assert run_id != parent and source == source_hash and digest == map_hash
            assert outputs == standard == paired == 25
            atom_query = "SELECT serial_id,standard_qscore,post_joint_qscore_json FROM qscore_atom ORDER BY serial_id"
            score_rows = db.execute(atom_query).fetchall()
            assert [row[0] for row in score_rows] == list(range(1, 26))
            assert all(value is not None and len(json.loads(pair)["scores"]) == 2 for _, value, pair in score_rows)
        moved_model.rename(model)
        # A v29 file containing a standalone RHBM run is unsupported, even for another valid Joint key.
        mixed = shutil.copyfile(database, root / "standalone-rhbm.sqlite")
        with sqlite3.connect(mixed) as db:
            db.execute("INSERT INTO model_rhbm_run VALUES ('old-run','old',?,?,1,'completed','','{}')",
                       (parent, source_hash))
            db.execute("INSERT INTO model_object(key_tag,record_kind,rhbm_run_id,payload_sha256) "
                       "VALUES ('old','rhbm','old-run',?)", (source_hash,))
        mixed_hash = hashlib.sha256(mixed.read_bytes()).digest()
        run("result_dump", "-d", mixed, "-k", "example", "--printer", "joint", "-o", root, expected_exit=1)
        run("potential_joint", "-a", model, "-m", map_path, "-d", mixed, "-k", "new", expected_exit=1)
        run(*rhbm, "--output-database", mixed, expected_exit=1)
        assert hashlib.sha256(mixed.read_bytes()).digest() == mixed_hash

        run(*rhbm, "--output-database", destination)
        run(*qscore, "--output-database", destination, expected_exit=1)
        run(*rhbm, "--output-database", scores, expected_exit=1)
        run("qscore", "-d", destination, "-k", "example", "--output-database", scores, expected_exit=1)
        original = model.read_bytes()
        model.write_bytes(original + b"\n")
        previous = hashlib.sha256(destination.read_bytes()).digest()
        run(*rhbm, "--output-database", destination, expected_exit=1)
        assert hashlib.sha256(destination.read_bytes()).digest() == previous
        model.write_bytes(original)
        moved_model = model.rename(root / "relocated.cif")
        moved_map = map_path.rename(root / "relocated.map")
        manifest.unlink()
        run(*rhbm, "--output-database", destination, expected_exit=1)
        run(*rhbm, "--output-database", destination, "-a", moved_model)
        moved_model.rename(model)
        previous = hashlib.sha256(scores.read_bytes()).digest()
        run(*qscore, "--output-database", scores, expected_exit=1)
        map_path.write_bytes(moved_map.read_bytes() + b"x")
        run(*qscore, "--output-database", scores, expected_exit=1)
        assert hashlib.sha256(scores.read_bytes()).digest() == previous
        sim_rhbm = ("potential_rhbm", "-d", simulated, "--output-database", root / "sim-rhbm.sqlite", "-v", 0)
        run(*sim_rhbm)
        map_path.chmod(0)
        try:
            run(*sim_rhbm)
        finally:
            map_path.chmod(0o600)
        map_path.unlink()
        run(*sim_rhbm)
        run(*qscore, "--output-database", scores, "-m", moved_map)
        with sqlite3.connect(scores) as db:
            rerun, = db.execute("SELECT qscore_run_id FROM qscore_run").fetchone()
            assert rerun != run_id and db.execute(atom_query).fetchall() == score_rows
            db.execute("CREATE TRIGGER interrupt BEFORE INSERT ON qscore_atom BEGIN SELECT RAISE(ABORT,'interrupt'); END")
        moved_map.rename(map_path)
        run(*qscore, "--output-database", scores, expected_exit=1)
        with sqlite3.connect(scores) as db:
            assert db.execute("SELECT qscore_run_id FROM qscore_run").fetchall() == [(rerun,)]
            assert db.execute(atom_query).fetchall() == score_rows
            db.execute("DROP TRIGGER interrupt")
        run("qscore", "-d", simulated, "--output-database", scores, "-v", 0)
        with sqlite3.connect(scores) as db:
            assert db.execute("SELECT key_tag FROM qscore_run ORDER BY key_tag").fetchall() == [("example",), ("model",)]
        assert hashlib.sha256(simulated.read_bytes()).digest() == simulated_hash
        with sqlite3.connect(database) as db:
            parent_payload, = db.execute("SELECT payload_sha256 FROM model_object").fetchone()
        with sqlite3.connect(destination) as db:
            assert db.execute("PRAGMA user_version").fetchone() == (30,)
            assert not db.execute("SELECT name FROM sqlite_master WHERE name GLOB 'model_joint_*'").fetchall()
            runs = db.execute("SELECT rhbm_run_id,parent_joint_run_id,parent_payload_sha256,"
                              "source_sha256,version,status FROM model_rhbm_run").fetchall()
            assert len(runs) == 2 and runs[0][0] != runs[1][0]
            assert all(row[1:] == (parent, parent_payload, source_hash, 2, "completed") for row in runs)
            derived = json.loads(db.execute("SELECT result_json FROM model_stage_result").fetchone()[0])
            assert derived["version"] == 1 and derived["groups"]
            assert [atom["id"] for atom in derived["atoms"]] == list(range(1, 26))
            assert db.execute("SELECT standard_average_qscore,reference_height,reference_offset "
                              "FROM model_object").fetchone() == (None, None, None)
            assert db.execute("SELECT count(standard_qscore) FROM model_atom").fetchone() == (0,)
            for atom in derived["atoms"]:
                assert set(atom) == {"id", "peeling", "post_joint_local", "posterior"}
                assert atom["peeling"]["mode"] == "original-grid-v3" and atom["post_joint_local"]
                samples = atom["peeling"]["samples"]
                assert samples and all(set(s) == {"original_row", "squared_distance", "response", "reason"}
                                       for s in samples)
                rows = [s["original_row"] for s in samples]
                assert rows == sorted(set(rows))
            db.execute("CREATE TRIGGER interrupt BEFORE INSERT ON model_stage_result BEGIN SELECT RAISE(ABORT,'interrupt'); END")
        run(*rhbm, "--output-database", destination, expected_exit=1)
        with sqlite3.connect(destination) as db:
            assert db.execute("SELECT COUNT(*) FROM model_rhbm_run").fetchone()[0] == 2
            assert json.loads(db.execute("SELECT result_json FROM model_stage_result").fetchone()[0]) == derived
            db.execute("DROP TRIGGER interrupt")
        assert hashlib.sha256(database.read_bytes()).hexdigest() == source_hash
        dump = ("result_dump", "-k", "example", "--printer", "joint", "-o", root / "invalid")
        run(*dump, "-d", destination, expected_exit=1)
        run(*dump, "-d", database, "--joint-database", database, expected_exit=1)
        run(*dump, "-d", destination, "--joint-database", simulated, expected_exit=1)
        for update in ("UPDATE model_atom SET occupancy=0.75",
                       "UPDATE model_rhbm_run SET parent_payload_sha256=lower(hex(zeroblob(32)))",
                       "UPDATE model_stage_result SET result_json=result_json || ' '"):
            corrupt = shutil.copyfile(destination, root / "corrupt-rhbm.sqlite")
            with sqlite3.connect(corrupt) as db:
                db.execute(update)
            run(*dump, "-d", corrupt, "--joint-database", database, expected_exit=1)
        for update in ("UPDATE model_joint_geometry SET position_x=position_x+0.01",
                       "UPDATE model_joint_geometry SET ordinal=ordinal+0.5",
                       "UPDATE model_joint_geometry SET serial_id=serial_id+0.5",
                       "UPDATE model_joint_geometry SET serial_id=serial_id+4294967296",
                       "UPDATE model_joint_geometry SET is_hydrogen=1",
                       "UPDATE model_joint_geometry SET is_selected=0",
                       "UPDATE model_stage_result SET result_json=result_json || ' '",
                       "UPDATE model_joint_observation SET first_row=first_row+0.5",
                       "UPDATE model_joint_observation SET values_f64le=zeroblob(length(values_f64le))",
                       "DELETE FROM model_joint_observation"):
            corrupt = root / "corrupt.sqlite"
            shutil.copyfile(database, corrupt)
            with sqlite3.connect(corrupt) as db:
                db.execute(update)
            run("potential_rhbm", "-d", corrupt, "-k", "example", "--output-database", destination, expected_exit=1)
            run("qscore", "-d", corrupt, "-k", "example", "--output-database", scores, expected_exit=1)
            run(*dump, "-d", destination, "--joint-database", corrupt, expected_exit=1)

        # Repeating Joint with identical inputs and key creates a distinct parent run.
        replacement = shutil.copyfile(database, root / "replacement.sqlite")
        run("potential_joint", "--select-chain", "A", "-a", model, "-m", map_path,
            "-d", replacement, "-k", "example", "-v", 0)
        run(*dump, "-d", destination, "--joint-database", replacement, expected_exit=1)
        assert not list((root / "invalid").glob("joint_*"))
        run("potential_rhbm", "-d", simulated, "--output-database", destination, "-v", 0)

        # The same path with different bytes must produce a different fingerprint.
        model.write_text(model.read_text() + "\n# provenance test\n")
        run("potential_joint", "--select-chain", "A", "-a", model,
            "-m", map_path, "-d", database, "-k", "changed", "-v", "0", expected_exit=0)
        changed_hash = hashlib.sha256(model.read_bytes()).hexdigest()
        run("potential_joint", "--select-chain", "A", "-a", model,
            "-m", map_path, "-d", database, "-k", "example.contributions", "-v", "0", expected_exit=0)
        plots = root / "signal"
        show = ("potential_display", "-d", database, "-k", "changed", "example.contributions",
                "--painter", "signal", "--qscore-database", scores, "-o", plots)
        run("qscore", "-d", database, "-k", "changed", "--output-database", scores)
        run(*show, expected_exit=1)
        assert not list(plots.glob("*.pdf"))
        run("qscore", "-d", database, "-k", "example.contributions", "--output-database", scores)
        run(*show)
        if list(plots.glob("*.pdf")):
            assert len(list(plots.glob("average_qscore_to_sequence_summary_*.pdf"))) == 2
        map_path.unlink()
        model.unlink()
        run("result_dump", "--printer", "joint", "-d", database, "-k", "example", "-o", root)
        collision = root / "collision"
        collision.mkdir()
        run("result_dump", "--printer", "joint", "-d", database, "-k", "example", "example.contributions",
            "-o", collision, expected_exit=None)
        assert not list(collision.glob("joint_*")), "Collision must fail before writing any result"
        saved = json.loads((root / "joint_result_example.json").read_text())
        # An unrelated key changes the whole file fingerprint. The original key is still valid.
        relocated = shutil.copyfile(database, root / "moved joint=example.sqlite")
        assert hashlib.sha256(relocated.read_bytes()).hexdigest() != source_hash
        paired = root / "paired"
        export = ("result_dump", "-d", destination, "-k", "example,model", "--printer", "joint", "-o", paired)
        first = ("--joint-database-for", f"example={relocated}")
        parents = (*first, "--joint-database-for", f"model={simulated}")
        for options in (first, (*parents, *first), (*parents, "--joint-database", relocated),
                        (*parents, "--joint-database-for", f"unused={database}"), ("--joint-database", relocated)):
            run(*export, *options, expected_exit=None)
            assert not list(paired.glob("joint_*"))
        run(*export, *parents)
        assert (paired / "joint_result_model.json").is_file()
        combined = json.loads((paired / "joint_result_example.json").read_text())
        assert combined["contributor_reconstruction"] is not None
        assert combined | {"contributor_reconstruction": None} == saved
        run("result_dump", "-d", destination, "--joint-database", relocated, "-k", "example",
            "--printer", "gaus", "-o", paired)
        assert len(next(paired.glob("local_gaus_list_*.csv")).read_text().splitlines()) == 26
        assert list(paired.glob("group_gaus_list_*.csv"))
        run("result_dump", "-d", destination, "--joint-database", relocated, "-k", "example",
            "--printer", "atom_out", "-o", paired)
        assert list(paired.glob("atom_outlier_list_*.csv"))
        run("potential_display", "-d", destination, "-k", "example", "model", *parents,
            "--painter", "signal", "--qscore-database", scores, "-o", paired)
        with sqlite3.connect(database) as connection:
            assert connection.execute("PRAGMA user_version").fetchone()[0] == 29
            payload = connection.execute("SELECT result_json FROM model_joint_result WHERE key_tag='example'").fetchone()[0]
            changed = json.loads(connection.execute("SELECT result_json FROM model_joint_result WHERE key_tag='changed'").fetchone()[0])
            stages = json.loads(connection.execute("SELECT result_json FROM model_stage_result WHERE key_tag='example'").fetchone()[0])
            assert stages["version"] == 13
            assert len(stages["atoms"]) == 25
            assert all(set(atom) == {"id", "initial", "joint", "initial_native", "raw",
                                     "geometry", "peeling", "post_joint_local", "post_joint_qscore", "posterior"}
                       for atom in stages["atoms"])
            assert connection.execute("SELECT payload_sha256 FROM model_object WHERE key_tag='example'").fetchone() == (parent_payload,)
            assert all(row[1] == saved["joint_run_id"] and row[0] != row[1] for row in runs)
            assert not stages["groups"] and saved["contributor_reconstruction"] is None
            for atom in stages["atoms"]:
                assert atom["joint"]["source"]["method"] == 3
                assert atom["joint"]["source"]["run"] == saved["joint_run_id"]
                assert all(atom[field] is None for field in ("peeling", "post_joint_local", "post_joint_qscore", "posterior"))
            for table in ("model_atom", "model_bond", "model_component", "model_rhbm_run"):
                assert connection.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0] == 0
            raw = b"".join(row[0] for row in connection.execute(
                "SELECT values_f64le FROM model_joint_observation WHERE key_tag='example' ORDER BY first_row"))
            assert len(raw) == len(saved["row_ids"]) * 8
            assert hashlib.sha256(raw + payload.encode()).hexdigest() == snapshot_hash
            assert all(0 <= sample["original_row"] < len(saved["row_ids"])
                       for atom in derived["atoms"] for sample in atom["peeling"]["samples"])
            assert connection.execute("SELECT COUNT(*) FROM sqlite_master WHERE name IN ('model_atom_local_potential','model_atom_posterior','model_atom_group_potential')").fetchone()[0] == 0
        assert saved == json.loads(payload)
        assert saved["schema_version"] == 29
        assert saved["metadata"]["units"]["contract"] == "joint-kernel-map-units-v2"
        assert saved["metadata"]["units"]["tau"] == "angstrom"
        assert "B" not in saved["metadata"]["units"]
        assert "tau" in saved["initialization"] and "b" not in saved["initialization"]
        for component in saved["components"]:
            if component["state"] is not None:
                assert set(component["state"]) == {"ac", "tau", "log_tau", "eta_gradient", "objective"}
        assert saved["parameterization_contract"] == "fixed-output-domain-buffer-expansion-v1"
        assert saved["metadata"]["solver"]["search_method"] == "gauss-seidel-bcd"
        default_solver = saved["metadata"]["solver"]
        assert {key: default_solver[key] for key in (
            "search_method", "contract_version", "sparse_backend", "bcd_core_atoms",
            "bcd_policy_version", "bcd_maximum_sweeps",
            "bcd_order", "bcd_local_search",
        )} == {
            "search_method": "gauss-seidel-bcd",
            "contract_version": "joint-solver-provenance-v6",
            "sparse_backend": "EIGEN",
            "bcd_core_atoms": 12,
            "bcd_policy_version": "gauss-seidel-bcd-production-v3",
            "bcd_maximum_sweeps": 1000,
            "bcd_order": "forward",
            "bcd_local_search": "active-set-lm",
        }
        assert saved["selection_domain"]["output_indices"] == list(range(25))
        assert saved["selection_domain"]["buffer_indices"] == []
        assert saved["selection_domain"]["contributor_policy"] == "buffer-expansion-external-halo-exclusion-v1"
        assert saved["atom_ids"] == [str(index) for index in range(1, 26)]
        assert "fixed_halos" not in saved
        assert saved["initialization"]["data_scope"] == "contributor-local-sampling-may-read-outside-target-domain"
        csv_lines = (root / "joint_atoms_example.csv").read_text().splitlines()
        assert not (root / "joint_atoms_example.contributions.csv").exists()
        assert csv_lines[0].endswith(",SelectionRole,Parameterization,ContributionGroupID,TargetRuntimeConvergence,PointQuality,ReconstructionSource,ReconstructionA,ReconstructionTau,ReconstructionC")
        csv_rows = {row["SelectionRole"]: row for row in csv.DictReader(csv_lines)}
        assert csv_rows["output-target"]["Parameterization"] == "JointEstimated"
        assert csv_rows["output-target"]["StateAvailable"] == "1"
        assert csv_rows["output-target"]["TargetRuntimeConvergence"] == "passed"
        calibration = next(item for item in saved["evidence"] if item["name"] == "global-width-calibration")
        assert calibration["status"] == "passed"
        assert "global-initial-stage-q50-k4" in calibration["reason"]
        assert abs(calibration["threshold"] - 4.0 * calibration["value"]) <= 1e-12
        assert 'target_runtime_convergence' in saved
        metadata = saved["metadata"]
        assert metadata["model_sha256"] == model_hash
        assert metadata["map_sha256"] == map_hash
        assert changed["metadata"]["model_sha256"] == changed_hash != model_hash
        assert metadata["map_normalization"]["requested"] is True
        assert metadata["map_normalization"]["applied"] is True
        assert metadata["map_normalization"]["divisor"] > 0
        assert metadata["units"]["A"] == "fit-map-unit*angstrom^3"
        assert metadata["units"]["C"] == "fit-map-unit*angstrom"
        for key in ("source_sha256", "configuration_sha256", "build_sha256"):
            assert len(metadata["software"][key]) == 64
        assert metadata["software"] == generator
        assert "regular_certificate" not in saved
        assert all("regular_certificate" not in component for component in saved["components"])
        assert saved["components"] and saved["assembled_state"] is not None
        for component in saved["components"]:
            assert component["search_completed"]
            assert component["state"] is not None
            assert component["stop_reason"] == "block-stationary"
            assert 0 < component["search_sweeps"] <= 1000
            diagnostic = component["candidate_diagnostic"]
            assert diagnostic["convergence_criteria_id"] == "practical-v2"
            assert diagnostic["global_ac_kkt_threshold"] == 1e-7
            assert diagnostic["global_eta_gradient_threshold"] == 1e-9
            assert "confirmed_log_width_change_threshold" not in diagnostic
            assert "candidate_log_width_change_inf_norm" not in diagnostic
            point = component["target_evidence"]
            assert point["contract"] == "target-point-validation-v2"
            assert all(key not in point for key in ("ranks", "atoms", "column_scales"))
            assert point["point_atoms"]
        assert "prediction" not in saved and "observations" not in saved
        assert (root / "joint_atoms_example.csv").read_text().startswith("AtomID,ComponentID,A,tau,C,")
        run("result_dump", "--printer", "gaus", "-d", database, "-k", "example", "-o", root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

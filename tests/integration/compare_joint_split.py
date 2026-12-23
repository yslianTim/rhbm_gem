"""Compare a frozen v28 full run with v29 Joint and RHBM runs on identical inputs."""
import argparse
import json
from pathlib import Path
import sqlite3
import struct


def read(db, table, key):
    row = db.execute(f"SELECT result_json FROM {table} WHERE key_tag=?", (key,)).fetchone()
    assert row, (table, key)
    return row[0]


def without_timings(record):
    for key in ("endpoint_refinement_seconds", "seconds"):
        record.pop(key, None)
    return record


def points(fit):
    roles = fit["selection_domain"]
    output = set(roles["output_indices"])
    buffer = set(roles["buffer_indices"])
    result = {}
    for component in fit["components"]:
        state = component["state"]
        if state is None:
            continue
        for i, index in enumerate(component["atoms"]):
            assert index in output or index in buffer
            identity = (fit["atom_ids"][index], 1 if index in output else 2, component["id"], i)
            assert identity not in result
            result[identity] = struct.pack("=4d", state["ac"][2*i], state["tau"][i],
                                           state["ac"][2*i+1], state["log_tau"][i])
    return result


def numerical(fit):
    for field in ("costs", "contributor_reconstruction", "joint_run_id", "schema_version"):
        fit.pop(field, None)
    for field in ("model_path", "map_path", "software", "support_sha256", "selection_sha256", "geometry_sha256"):
        fit["metadata"].pop(field, None)
    for component in fit["components"]:
        component.pop("local_conditioning_seconds")
    return fit


def compare(old, joint, rhbm, key, captures):
    legacy = json.loads(read(old, "model_joint_result", key), object_hook=without_timings)
    payload = read(joint, "model_joint_result", key)
    current = json.loads(payload, object_hook=without_timings)
    parent = current["joint_run_id"]
    assert parent and current["contributor_reconstruction"] is None
    before, after = points(legacy), points(current)
    assert before, "Missing certified points"
    if captures:
        # The pre-publication hook writes an ASCII identity followed by four native doubles.
        for path, saved in zip(captures, (before, after), strict=True):
            with path.open("rb") as stream:
                for identity, values in saved.items():
                    prefix = ("%s %d %s %d " % identity).encode()
                    assert stream.read(len(prefix)) == prefix, (path, identity)
                    assert stream.read(32) == values and stream.read(1) == b"\n", (path, identity)
                assert not stream.read(1), path
    assert before.keys() == after.keys()
    for identity in before:
        assert before[identity] == after[identity], identity

    # Read one atom at a time. Expanding every voxel into Python objects can
    # otherwise dominate memory for large real-map regression cases.
    decoder = json.JSONDecoder(parse_float=lambda x: float(x).hex(), object_hook=without_timings)

    def stages(db, run):
        document = read(db, "model_stage_result", key).replace(run, "<run>")
        start = document.index('"atoms":[') + len('"atoms":[')
        while document[start] != "]":
            atom, start = decoder.raw_decode(document, start)
            yield atom
            if document[start] == ",":
                start += 1
        groups, _ = decoder.raw_decode(document, document.index('"groups":', start) + len('"groups":'))
        yield {"groups": groups}

    reconstruction = legacy["contributor_reconstruction"]
    old_run = reconstruction["joint_run_id"] if reconstruction else "no-run"
    streams = [stages(old, old_run), stages(joint, parent)]
    if rhbm:
        assert payload == read(rhbm, "model_joint_result", key)
        streams.append(stages(rhbm, parent))
    for a, b, *derived in zip(*streams, strict=True):
        if "groups" in a:
            assert b == {"groups": []}
            group_count = len(a["groups"])
        else:
            for field in ("id", "raw", "geometry", "initial", "initial_native", "joint"):
                assert a[field] == b[field], (a["id"], field)
        if derived:
            for field in a:
                assert a[field] == derived[0][field], (a.get("id"), field)
    if rhbm:
        row = rhbm.execute("SELECT parent_joint_run_id,reconstruction_json FROM model_rhbm_run "
                           "JOIN model_object USING (rhbm_run_id,key_tag) WHERE key_tag=?", (key,)).fetchone()
        assert row[0] == parent and json.loads(row[1].replace(parent, old_run)) == reconstruction
        for fields, table, order in (("standard_average_qscore,reference_height,reference_offset", "model_object", "key_tag"),
                                     ("serial_id,standard_qscore", "model_atom", "serial_id")):
            sql = f"SELECT {fields} FROM {table} WHERE key_tag=? ORDER BY {order}"
            assert old.execute(sql, (key,)).fetchall() == rhbm.execute(sql, (key,)).fetchall(), fields
    a, b = numerical(legacy), numerical(current)
    assert a.keys() == b.keys()
    for field in a:
        assert a[field] == b[field], field
    print(f"{key} matched {len(before)} component points, {len(a['row_ids'])} original rows, "
          f"{len(a['fitting_row_ids'])} fitting rows" + (f" and {group_count} groups" if rhbm else ""))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key")
    parser.add_argument("legacy", type=Path)
    parser.add_argument("joint", type=Path)
    parser.add_argument("rhbm", nargs="?", type=Path)
    parser.add_argument("--captures", nargs=2, type=Path, metavar=("OLD", "NEW"))
    args = parser.parse_args()

    def open_db(path):
        return sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True) if path else None

    compare(open_db(args.legacy), open_db(args.joint), open_db(args.rhbm), args.key, args.captures)

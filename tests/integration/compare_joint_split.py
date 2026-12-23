"""Compare a v28 full run or v29 RHBM with split results on identical inputs."""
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


def reconstruction_run(db, key):
    return db.execute("SELECT parent_joint_run_id,reconstruction_json FROM model_rhbm_run "
                      "JOIN model_object USING (rhbm_run_id,key_tag) WHERE key_tag=?", (key,)).fetchone()


def summary(db, table, key):
    row = db.execute(f"SELECT standard_average_qscore,reference_height,reference_offset "
                     f"FROM {table} WHERE key_tag=?", (key,)).fetchone()
    return tuple(value.hex() if value is not None else None for value in row)


def standards(db, key):
    return {serial: value.hex() for serial, value in db.execute(
        "SELECT serial_id,standard_qscore FROM model_atom WHERE key_tag=? AND standard_qscore IS NOT NULL", (key,))}


def stage_records(document, decoder):
    # Keep large real-map regressions bounded to one decoded atom at a time.
    start = document.index('"atoms":[') + len('"atoms":[')
    while document[start] != "]":
        atom, end = decoder.raw_decode(document, start)
        yield start, atom
        start = end + (document[end] == ",")
    groups, _ = decoder.raw_decode(document, document.index('"groups":', start) + len('"groups":'))
    yield start, {"groups": groups}


def compact_reader(old, joint, rhbm, key, fit, same_parent, decoder):
    parent = fit["joint_run_id"]
    digest, = joint.execute("SELECT payload_sha256 FROM model_object WHERE key_tag=? AND record_kind='joint'",
                            (key,)).fetchone()
    link, version, status, reason = rhbm.execute(
        "SELECT parent_payload_sha256,version,status,reason FROM model_rhbm_run "
        "JOIN model_object USING (rhbm_run_id,key_tag) WHERE key_tag=? AND record_kind='rhbm'", (key,)).fetchone()
    assert version == 2 and len(digest) == 64 and link == digest
    assert not rhbm.execute("SELECT name FROM sqlite_master WHERE name IN "
                            "('model_joint_result','model_joint_observation','model_joint_geometry')").fetchall()
    if same_parent:
        assert (status, reason) == old.execute(
            "SELECT status,reason FROM model_rhbm_run JOIN model_object USING (rhbm_run_id,key_tag) "
            "WHERE key_tag=?", (key,)).fetchone()

    def observations(db):
        data = bytearray()
        for first, blob in db.execute("SELECT first_row,values_f64le FROM model_joint_observation "
                                      "WHERE key_tag=? ORDER BY first_row", (key,)):
            assert 8 * first == len(data) and blob and len(blob) % 8 == 0
            data.extend(blob)
        assert len(data) == 8 * len(fit["row_ids"])
        return data

    original = observations(joint)
    if same_parent:
        assert original == observations(old), "Original observation BLOBs differ"

    # Index by serial instead of retaining every decoded Peeling sample.
    document = read(rhbm, "model_stage_result", key).replace(parent, "<run>")
    assert document.startswith('{"version":1,')
    offsets = {}
    for offset, record in stage_records(document, decoder):
        if "groups" in record:
            groups = record
            break
        assert set(record) == {"id", "peeling", "post_joint_local", "posterior"}
        assert record["id"] not in offsets
        offsets[record["id"]] = offset
    expected = {int(fit["atom_ids"][i]) for i in fit["selection_domain"]["output_indices"]}
    assert offsets.keys() == (expected if status == "completed" else set())
    grid = fit["metadata"]
    width, height, depth = grid["grid_size"]

    def restore(base):
        if "groups" in base:
            assert not offsets
            return groups
        if base["id"] not in offsets:
            return base
        atom, _ = decoder.raw_decode(document, offsets.pop(base["id"]))
        for sample in atom["peeling"]["samples"]:
            assert set(sample) == {"response", "reason", "original_row", "squared_distance"}
            row = sample["original_row"]
            assert 0 <= row < len(fit["row_ids"])
            index = int(fit["row_ids"][row])
            assert 0 <= index < width * height * depth
            xyz = (index % width, index // width % height, index // (width * height))
            sample["grid"] = index
            sample["raw_response"] = struct.unpack_from("<d", original, 8 * row)[0].hex()
            sample["position"] = [(i * step + origin).hex() for i, step, origin in
                                  zip(xyz, grid["grid_spacing"], grid["origin"], strict=True)]
        return base | atom

    return restore


def compare(old, joint, rhbm, key, captures, qscore):
    compact = rhbm and rhbm.execute("PRAGMA user_version").fetchone() == (30,)
    legacy_payload = read(old, "model_joint_result", key)
    legacy = json.loads(legacy_payload, object_hook=without_timings)
    payload = read(joint, "model_joint_result", key)
    same_parent = compact and legacy["schema_version"] == 29
    if same_parent:
        assert legacy_payload == payload, "Embedded Joint document differs from fixed parent"
    del legacy_payload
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

    decoder = json.JSONDecoder(parse_float=lambda x: float(x).hex(), object_hook=without_timings)

    def stages(db, run):
        document = read(db, "model_stage_result", key).replace(run, "<run>")
        for _, atom in stage_records(document, decoder):
            yield atom

    reconstruction = legacy["contributor_reconstruction"]
    if reconstruction is None and legacy["schema_version"] == 29:
        old_run, encoded = reconstruction_run(old, key)
        reconstruction = decoder.decode(encoded)
        assert old_run == legacy["joint_run_id"] == reconstruction["joint_run_id"]
    else:
        old_run = reconstruction["joint_run_id"] if reconstruction else "no-run"
        reconstruction = decoder.decode(json.dumps(reconstruction))
    comparisons = {}
    if qscore:
        run, saved_parent, encoded = qscore.execute(
            "SELECT qscore_run_id,parent_joint_run_id,reconstruction_json FROM qscore_run WHERE key_tag=?",
            (key,)).fetchone()
        assert saved_parent == parent and decoder.decode(encoded.replace(parent, old_run)) == reconstruction
        assert summary(old, "model_object", key) == summary(qscore, "qscore_run", key)
        standard = {}
        for serial, value, paired in qscore.execute(
                "SELECT serial_id,standard_qscore,post_joint_qscore_json FROM qscore_atom WHERE qscore_run_id=?", (run,)):
            if value is not None:
                standard[serial] = value.hex()
            comparisons[serial] = decoder.decode(paired.replace(parent, "<run>"))
        assert standard == standards(old, key)
        assert set(comparisons) == {int(current["atom_ids"][i]) for i in current["selection_domain"]["output_indices"]}
    scores = len(comparisons)
    samples = 0
    streams = [stages(old, old_run), stages(joint, parent)]
    if compact:
        restore = compact_reader(old, joint, rhbm, key, current, same_parent, decoder)
    elif rhbm:
        assert payload == read(rhbm, "model_joint_result", key)
        streams.append(stages(rhbm, parent))
    for a, b, *derived in zip(*streams, strict=True):
        if "groups" in a:
            assert b == {"groups": []}
            group_count = len(a["groups"])
        else:
            for field in ("id", "raw", "geometry", "initial", "initial_native", "joint"):
                assert a[field] == b[field], (a["id"], field)
            if a["peeling"]:
                samples += len(a["peeling"]["samples"])
            if qscore:
                assert a["post_joint_qscore"] == comparisons.pop(a["id"], None), a["id"]
                assert b["post_joint_qscore"] is None
                a["post_joint_qscore"] = None
        if compact:
            derived = [restore(b)]
        if derived:
            assert a.keys() == derived[0].keys(), a.get("id")
            for field in a:
                assert a[field] == derived[0][field], (a.get("id"), field)
    assert not comparisons
    if rhbm:
        run, encoded = reconstruction_run(rhbm, key)
        assert run == parent and decoder.decode(encoded.replace(parent, old_run)) == reconstruction
        if qscore:
            assert summary(rhbm, "model_object", key) == (None, None, None)
            assert not standards(rhbm, key)
        else:
            assert summary(rhbm, "model_object", key) == summary(old, "model_object", key)
            assert standards(rhbm, key) == standards(old, key)
    a, b = numerical(legacy), numerical(current)
    assert a.keys() == b.keys()
    for field in a:
        assert a[field] == b[field], field
    print(f"{key} matched {len(before)} component points, {len(a['row_ids'])} original rows, "
          f"{len(a['fitting_row_ids'])} fitting rows" + (f", {samples} peeling samples, {group_count} groups" if rhbm else "")
          + (f", {scores} QScore records" if qscore else ""))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key")
    parser.add_argument("legacy", type=Path)
    parser.add_argument("joint", type=Path)
    parser.add_argument("rhbm", nargs="?", type=Path)
    parser.add_argument("--qscore", type=Path)
    parser.add_argument("--captures", nargs=2, type=Path, metavar=("OLD", "NEW"))
    args = parser.parse_args()

    def open_db(path):
        return sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True) if path else None

    compare(open_db(args.legacy), open_db(args.joint), open_db(args.rhbm), args.key, args.captures, open_db(args.qscore))

"""Compare current Joint publications and optional paired RHBM and QScore results."""
import argparse
import hashlib
import json
from pathlib import Path
import sqlite3
import struct
from typing import NamedTuple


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


def open_db(path, version):
    db = sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
    assert db.execute("PRAGMA user_version").fetchone() == (version,), path
    if version == 29:
        assert not db.execute("SELECT 1 FROM model_rhbm_run LIMIT 1").fetchone(), path
        assert not db.execute("SELECT 1 FROM model_object WHERE record_kind='rhbm' OR rhbm_run_id IS NOT NULL").fetchone(), path
    if version == 30:
        assert not db.execute("SELECT 1 FROM model_rhbm_run WHERE version IS NOT 2").fetchone(), path
    return db


decoder = json.JSONDecoder(parse_float=lambda x: float(x).hex(), object_hook=without_timings)


def stages(db, key, parent, version):
    # Bound memory use by decoding one atom at a time.
    document = read(db, "model_stage_result", key).replace(parent, "<run>")
    prefix = '{"version":%d,"atoms":[' % version
    assert document.startswith(prefix)
    start = len(prefix)
    while document[start] != "]":
        atom, end = decoder.raw_decode(document, start)
        yield atom
        start = end + (document[end] == ",")
    groups, _ = decoder.raw_decode(document, document.index('"groups":', start) + len('"groups":'))
    yield {"groups": groups}


class Joint(NamedTuple):
    run_id: str
    payload: str
    observations: bytes
    qscore_parent: str
    fit: dict
    points: dict


def joint(db, key, capture):
    payload, = db.execute("SELECT payload_sha256 FROM model_object WHERE key_tag=? AND record_kind='joint'",
                          (key,)).fetchone()
    document = read(db, "model_joint_result", key)
    fit = json.loads(document, object_hook=without_timings)
    assert fit["schema_version"] == 29 and fit["contributor_reconstruction"] is None
    parent = fit.pop("joint_run_id")
    assert parent and len(payload) == 64
    saved = points(fit)
    assert saved, "Missing certified points"
    if capture:
        with capture.open("rb") as stream:
            for identity, values in saved.items():
                prefix = ("%s %d %s %d " % identity).encode()
                assert stream.read(len(prefix)) == prefix, (capture, identity)
                assert stream.read(32) == values and stream.read(1) == b"\n", (capture, identity)
            assert not stream.read(1), capture

    digest = hashlib.sha256()
    rows = 0
    for first, blob in db.execute("SELECT first_row,values_f64le FROM model_joint_observation "
                                  "WHERE key_tag=? ORDER BY first_row", (key,)):
        assert first == rows and blob and len(blob) % 8 == 0
        rows += len(blob) // 8
        digest.update(blob)
    assert rows == len(fit["row_ids"])
    observations = digest.digest()
    digest.update(document.encode())
    fit.pop("costs")
    for field in ("model_path", "map_path", "software"):
        fit["metadata"].pop(field, None)
    for component in fit["components"]:
        component.pop("local_conditioning_seconds")
    return Joint(parent, payload, observations, digest.hexdigest(), fit, saved)


def rhbm(path, key, parent):
    db = open_db(path, 30)
    run, link, status, reason, reconstruction = db.execute(
        "SELECT parent_joint_run_id,parent_payload_sha256,status,reason,reconstruction_json "
        "FROM model_rhbm_run JOIN model_object USING (rhbm_run_id,key_tag) "
        "WHERE key_tag=? AND record_kind='rhbm'", (key,)).fetchone()
    assert (run, link) == (parent.run_id, parent.payload)
    yield status, reason, decoder.decode(reconstruction.replace(parent.run_id, "<run>"))
    yield from stages(db, key, parent.run_id, 1)


def scores(path, key, parent):
    db = open_db(path, 1)
    run, saved, link, reconstruction, *values = db.execute(
        "SELECT qscore_run_id,parent_joint_run_id,parent_sha256,reconstruction_json,contract,"
        "reference_height,reference_offset,standard_average_qscore,output_count,standard_available_count,"
        "paired_available_count FROM qscore_run WHERE key_tag=?", (key,)).fetchone()
    assert (saved, link) == (parent.run_id, parent.qscore_parent)
    yield values, decoder.decode(reconstruction.replace(parent.run_id, "<run>"))
    for serial, value, paired in db.execute(
            "SELECT serial_id,standard_qscore,post_joint_qscore_json FROM qscore_atom "
            "WHERE qscore_run_id=? ORDER BY serial_id", (run,)):
        yield serial, value.hex() if value is not None else None, decoder.decode(paired.replace(parent.run_id, "<run>"))


def compare(args):
    inputs = [open_db(path, 29) for path in args.joint]
    runs = [joint(db, args.key, capture) for db, capture in zip(inputs, args.captures, strict=True)]
    before, after = runs
    assert before.points == after.points, "Certified points differ"
    assert before.observations == after.observations, "Original observations differ"
    assert before.fit.keys() == after.fit.keys()
    for field in before.fit:
        assert before.fit[field] == after.fit[field], field
    streams = [stages(db, args.key, run.run_id, 13) for db, run in zip(inputs, runs)]
    for a, b in zip(*streams, strict=True):
        assert a == b, ("Joint stage", a.get("id"))
    result = [f"{len(before.points)} component points", f"{len(before.fit['row_ids'])} Original rows"]
    if args.rhbm:
        streams = [rhbm(path, args.key, run) for path, run in zip(args.rhbm, runs)]
        samples = groups = 0
        assert next(streams[0]) == next(streams[1]), "RHBM reconstructions differ"
        for a, b in zip(*streams, strict=True):
            assert a == b, ("RHBM stage", a.get("id"))
            if "groups" in a:
                groups = len(a["groups"])
            else:
                samples += len(a["peeling"]["samples"])
        result.extend((f"{samples} Peeling samples", f"{groups} groups"))
    if args.qscore:
        streams = [scores(path, args.key, run) for path, run in zip(args.qscore, runs)]
        assert next(streams[0]) == next(streams[1]), "QScore summaries differ"
        count = 0
        for a, b in zip(*streams, strict=True):
            assert a == b, ("QScore", a[0])
            count += 1
        result.append(f"{count} QScore records")
    print(args.key, "matched", ", ".join(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key")
    parser.add_argument("joint", nargs=2, type=Path)
    parser.add_argument("--rhbm", nargs=2, type=Path)
    parser.add_argument("--qscore", nargs=2, type=Path)
    parser.add_argument("--captures", nargs=2, type=Path, default=(None, None))
    compare(parser.parse_args())

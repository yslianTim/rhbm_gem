#!/usr/bin/env python3
"""Run the existing potential_analysis workflow on fixed-Map coordinate pairs."""

import argparse
import hashlib
import json
import os
import sqlite3
import subprocess
from pathlib import Path


def fingerprint(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def metadata(database, key):
    with sqlite3.connect(f"{database.as_uri()}?mode=ro", uri=True) as connection:
        record = connection.execute("SELECT result_json FROM model_joint_result WHERE key_tag=?", (key,)).fetchone()
    if record is None:
        raise RuntimeError(f"No Joint snapshot for {key}")
    return json.loads(record[0])


def replay(args):
    with args.plan.open() as stream:
        plan = json.load(stream)
    sources = plan["sources"]
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    results_path = out / "geometry_degraded_run_evidence.jsonl"
    database = out / "geometry_replay.sqlite"
    metadata_doc = dict(plan, jobs=args.jobs, revision=args.revision, generator="std::mt19937_64 and normal_distribution",
                        seed_derivation=["seed", "source_index", 0], fixed_map=True)
    manifest_path = out / "geometry_degraded_manifest.json"
    preserved = {}
    if results_path.exists():
        if not args.resume or json.loads(manifest_path.read_text()) != metadata_doc:
            raise FileExistsError(f"Resume requires the same plan, revision and thread settings in {manifest_path}")
        with results_path.open() as existing:
            for line in existing:
                record = json.loads(line)
                if not record.get("failed"):
                    preserved[record["key"]] = record
    else:
        manifest_path.write_text(json.dumps(metadata_doc, indent=2) + "\n")
    environment = dict(os.environ, OMP_THREAD_LIMIT=str(args.jobs), OMP_NUM_THREADS="1",
                       OMP_MAX_ACTIVE_LEVELS="1", OMP_DYNAMIC="FALSE", VECLIB_MAXIMUM_THREADS="1",
                       OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    inputs = {}
    for source in sources:
        model, map_path = Path(source["model"]).resolve(), Path(source["map"]).resolve()
        fingerprints = fingerprint(model), fingerprint(map_path)
        if fingerprints != (source["model_sha256"], source["map_sha256"]):
            raise RuntimeError(f"Pinned input fingerprint changed: {source['key']}")
        inputs[source["key"]] = model, map_path
    with results_path.open("a") as evidence:
        for realization in plan["realizations"]:
            sigma, seed = realization["sigma"], realization["seed"]
            cohort_dir = out / f"s{seed}-sigma{sigma:g}"
            cohort_dir.mkdir(exist_ok=args.resume)
            manifest = []
            for source in sources:
                model, map_path = inputs[source["key"]]
                key = source["key"]
                saved = f"s{seed}-sigma{sigma:g}-{key}"
                if saved in preserved:
                    record = preserved[saved]
                    manifest.append(dict(database=str(database), model_key=saved, validation_group=source["group"],
                                         map_family=source["map_family"], model_sha256=record["model_sha256"],
                                         map_sha256=record["map_sha256"]))
                    continue
                cmd = [str(args.runner.resolve()), str(model), str(map_path), ",".join(source["chains"]),
                       str(database), saved, str(cohort_dir / (key + ".cif")), str(sigma), str(seed),
                       str(source["source_index"]), str(args.jobs), "1" if source.get("simulation", False) else "0"]
                log_path = cohort_dir / (key + ".log")
                if log_path.exists():
                    index = 1
                    while (cohort_dir / f"{key}-resume{index}.log").exists():
                        index += 1
                    log_path = cohort_dir / f"{key}-resume{index}.log"
                with log_path.open("x") as log:
                    process = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=environment, check=False)
                if process.returncode:
                    evidence.write(json.dumps(dict(key=key, sigma=sigma, seed=seed, failed=True,
                                                   returncode=process.returncode)) + "\n")
                    evidence.flush()
                    raise RuntimeError(f"Replay failed for {saved}; inspect its run log")
                record = json.loads(log_path.read_text().splitlines()[-1])
                joint = metadata(database, saved)
                if (record["map_sha256"] != source["map_sha256"] or
                    joint["metadata"]["map_sha256"] != record["map_sha256"] or
                    joint["metadata"]["model_sha256"] != record["model_sha256"]):
                    raise RuntimeError(f"Replay provenance does not match persisted results for {saved}")
                record.update(source=key, run=(joint.get("contributor_reconstruction") or {}).get("joint_run_id"),
                              original_rows=len(joint["row_ids"]), fitting_rows=len(joint["fitting_row_ids"]),
                              source_group=source["group"], joint_checks=joint["evidence"])
                evidence.write(json.dumps(record) + "\n")
                evidence.flush()
                manifest.append(dict(database=str(database), model_key=saved, validation_group=source["group"],
                                     map_family=source["map_family"], model_sha256=record["model_sha256"],
                                     map_sha256=record["map_sha256"]))
                print(saved, record["outcome"], record["fit_seconds"], flush=True)
            (cohort_dir / "classification_dataset_manifest.json").write_text(
                json.dumps({"dataset_version": 1, "sources": manifest}, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("runner", type=Path)
    parser.add_argument("plan", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("revision")
    parser.add_argument("--jobs", type=int, choices=(1, 2, 3, 4), default=4)
    parser.add_argument("--resume", action="store_true")
    replay(parser.parse_args())


if __name__ == "__main__":
    main()

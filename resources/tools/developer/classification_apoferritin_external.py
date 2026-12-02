#!/usr/bin/env python3
"""Prepare only the predeclared high-resolution external sources for frozen prediction."""

import argparse
import json
import os
from pathlib import Path
import sqlite3
import subprocess

from classification_apoferritin_cohort import digest, inspect_inputs, inspect_run, write_json


def prepare(args):
    plan = json.loads(args.inventory.read_text())
    plan["data_directory"] = str(args.data_directory.resolve())
    mapping = json.loads(args.database_mapping.read_text())
    if args.coordinate_sigma and mapping:
        raise ValueError("Coordinate replays must use their own input and Joint provenance")
    if args.coordinate_sigma not in (0.,.025,.05):
        raise ValueError("Frozen external replay supports 0.025 and 0.05 angstrom")
    environment = dict(os.environ, OMP_THREAD_LIMIT=str(args.jobs), OMP_NUM_THREADS="1",
                       OMP_MAX_ACTIVE_LEVELS="1", OMP_DYNAMIC="FALSE", VECLIB_MAXIMUM_THREADS="1",
                       OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    ledger, pairs = [], []
    args.output.mkdir(parents=True, exist_ok=True)
    sources = sorted(plan["sources"], key=lambda row: (row["pdb"] not in mapping, row["tier"] != "V2"))
    for index, row in enumerate(sources):
        model = row["pdb"].lower() + ".cif"
        source = inspect_inputs(args.data_directory, dict(row, model=model))
        ledger.append(source)
        for field in ("model_sha256", "map_sha256"):
            if field in row and source.get(field) != row[field]:
                source["admission"] = "provenance-conflict"
                source["input_identity_failure"] = f"Locked {field} differs from the verified input"
        if source["admission"] != "in-scope":
            print(source["pdb"], source["admission"], flush=True)
            continue
        if row["pdb"] in mapping:
            persisted = mapping[row["pdb"]]
            database, key = Path(persisted["database"]).resolve(), persisted["model_key"]
        else:
            database = (args.output / "external.sqlite").resolve()
            key = row["pdb"].lower()
            logfile = args.output / (key + ".log")
            if logfile.exists():
                raise FileExistsError(f"Reuse a verified database mapping or supply a fresh output directory: {logfile}")
            shifted = (args.output / (key + "-coordinates.cif")).resolve()
            cmd = [str(args.runner.resolve()), str((args.data_directory / model).resolve()),
                   str((args.data_directory / row["map"]).resolve()), ",".join(row["chains"]),
                   str(database), key, str(shifted), str(args.coordinate_sigma), str(args.coordinate_seed),
                   str(index), str(args.jobs), "0"]
            with logfile.open("x") as log:
                process = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=environment, check=False)
            source["command_exit_code"] = process.returncode
            lines = logfile.read_text().splitlines()
            source["fitting_diagnostics"] = [line for line in lines if line.startswith("[Error]")]
            try:
                source["fitting_evidence"] = json.loads(lines[-1])
            except (IndexError, json.JSONDecodeError):
                pass
            if args.coordinate_sigma:
                replay = source.get("fitting_evidence", {})
                if not shifted.is_file() or (replay.get("original_model_sha256") != source["model_sha256"]
                        or replay.get("map_sha256") != source["map_sha256"]
                        or replay.get("selected_chains") != source["chains"]
                        or replay.get("model_sha256") != digest(shifted)
                        or replay.get("key") != key or replay.get("source_index") != index
                        or replay.get("sigma") != args.coordinate_sigma or replay.get("seed") != args.coordinate_seed):
                    source.update(admission="unavailable", run_unavailable_reason="Unverified coordinate replay input")
                    print(source["pdb"],source["admission"],flush=True)
                    continue
                source.update(model=str(shifted), model_sha256=replay["model_sha256"], replay=replay)
        try:
            source["joint"] = inspect_run(database, key, source)
        except (ValueError, OSError, sqlite3.Error, KeyError) as error:
            source["run_unavailable_reason"] = str(error)
            source["model_only_geometry_allowed"] = (
                not database.is_file()
                or str(error).startswith(("Missing persisted Model or Joint result", "no such table"))
            )
        else:
            pairs.append(dict(database=str(database), model_key=key, validation_group=row["family"],
                              map_family=row["emdb"].lower(), model_sha256=source["model_sha256"],
                              map_sha256=source["map_sha256"]))
        write_json(args.output / "non_apoferritin_validation_manifest.json", dict(plan, sources=ledger))
        write_json(args.output / "classification_dataset_manifest.json", dict(dataset_version=1, sources=pairs))
        print(source["pdb"], source["admission"], (source.get("joint") or {}).get("joint_runtime_status", "unavailable"), flush=True)
    write_json(args.output / "non_apoferritin_validation_manifest.json", dict(plan, sources=ledger))
    write_json(args.output / "classification_dataset_manifest.json", dict(dataset_version=1, sources=pairs))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    parser.add_argument("data_directory", type=Path)
    parser.add_argument("inventory", type=Path)
    parser.add_argument("database_mapping", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, choices=range(1, 5), default=4)
    parser.add_argument("--coordinate-sigma",type=float,default=0.)
    parser.add_argument("--coordinate-seed",type=int,choices=(20261201,),default=20261201)
    prepare(parser.parse_args())


if __name__ == "__main__":
    main()

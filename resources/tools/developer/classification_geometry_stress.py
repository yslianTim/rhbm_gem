#!/usr/bin/env python3
"""Run the ordered four-parent stress design using the fixed production replay."""

import argparse
from collections import defaultdict
import json
import math
import os
from pathlib import Path
import sqlite3
import subprocess

from classification_apoferritin_cohort import digest, write_json
from classification_geometry_baseline import read, verify_replay


DESIGN = ((0.025, 20261201), (0.05, 20261201), (0.1, 20261201),
          (0.025, 20261202), (0.025, 20261203), (0.05, 20261202), (0.05, 20261203))
REPRESENTATIVES = {"8RQB": 0, "6Z6U": 1, "7KOD": 6, "7VD8": 7}
DATASET_FIELDS = ("database", "model_key", "validation_group", "map_family", "model_sha256", "map_sha256")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    parser.add_argument("data_directory", type=Path)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("revision")
    parser.add_argument("--conditions", type=int, choices=range(1, len(DESIGN) + 1), default=len(DESIGN))
    parser.add_argument("--jobs", type=int, choices=range(1, 5), default=4)
    args = parser.parse_args()

    apf = read(args.baseline / "apoferritin/apoferritin_training_manifest.json")["sources"]
    clean = {row["map_family"]: row for row in read(
        args.baseline / "apoferritin/classification_dataset_manifest.json")["sources"]}
    rows = defaultdict(dict)
    for row in read(args.baseline / "coordinate_replay_inventory.json")["sources"]:
        replay = row["replay"]
        rows[replay["sigma"], replay["seed"]][row["map_family"]] = row
    args.output.mkdir(parents=True, exist_ok=True)
    write_json(args.output / "geometry_stress_manifest.json", {
        "revision": args.revision, "training_domain": "TD0", "source_indices": REPRESENTATIVES,
        "conditions": [{"sigma_angstrom_per_axis": sigma, "displacement_rms_angstrom": math.sqrt(3)*sigma,
                        "seed": seed} for sigma, seed in DESIGN],
        "seed_derivation": ["seed", "permanent source index", 0], "map": "fixed original full grid",
        "training_design": {"GS-D1": "clean training, perturbed held-out parent",
                            "GS-D2": "same sigma and seed on training and held-out parents"},
        "k": 15, "kg": 51, "alpha": 0.5, "peeling_weight": 0, "signal_weight": 0.1,
        "features": "existing F1, Y2, Y5, Y6; S0; run-local medians",
        "jobs": args.jobs,
    })
    environment = dict(os.environ, OMP_THREAD_LIMIT=str(args.jobs), OMP_NUM_THREADS="1",
                       OMP_MAX_ACTIVE_LEVELS="1", OMP_DYNAMIC="FALSE", VECLIB_MAXIMUM_THREADS="1",
                       OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    for sigma, seed in DESIGN[:args.conditions]:
        folder = (args.output / f"s{seed}-sigma{sigma:g}").resolve()
        folder.mkdir(exist_ok=True)
        inventory = []
        for base in apf:
            pdb, family = base["pdb"], base["emdb"].lower()
            if pdb not in REPRESENTATIVES:
                continue
            saved = rows[sigma, seed].get(family)
            if saved is None:
                stem = pdb.lower()
                path = folder / (stem + ".json")
                model, volume = (args.data_directory / base[name] for name in ("model", "map"))
                cif, database, log = (folder / (stem + suffix) for suffix in (".cif", ".sqlite", ".log"))
                key = f"s{seed}-sigma{sigma:g}-{stem}"
                cached = read(path) if path.exists() else None
                if cached is None and not log.exists():
                    cmd = [args.runner.resolve(), model, volume, ",".join(base["chains"]), database, key, cif,
                           str(sigma), str(seed), str(REPRESENTATIVES[pdb]), str(args.jobs), "0"]
                    print("Running", key, flush=True)
                    with log.open("x") as stream:
                        process = subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT, env=environment, check=False)
                    (folder / (stem + ".exit")).write_text(str(process.returncode) + "\n")
                replay = None
                try:
                    replay = json.loads(log.read_text().splitlines()[-1])
                    if replay["sigma"] != sigma or replay["seed"] != seed or replay["source_index"] != REPRESENTATIVES[pdb]:
                        raise ValueError(f"Changed replay configuration for {key}")
                    entry = dict(database=str(database), model_key=key, validation_group=base["parent"],
                                 map_family=family, model_sha256=replay["model_sha256"], map_sha256=replay["map_sha256"])
                    if cached and cached.get("joint_run"):
                        replay["run"] = cached["joint_run"]
                    saved = verify_replay(entry, replay, base, cif, volume, clean[family])
                except (OSError, ValueError, KeyError, IndexError, sqlite3.Error) as error:
                    if cached and "database" in cached:
                        raise
                    exit_path = folder / (stem + ".exit")
                    saved = dict(model_key=key, validation_group=base["parent"], map_family=family,
                                 qualification="Unavailable", stage="production replay or inventory",
                                 status=str(error), returncode=int(exit_path.read_text()) if exit_path.exists() else None,
                                 model=str(cif), targets=base["joint"]["selected_elements"], sigma=sigma, seed=seed)
                    if (replay and cif.is_file()
                            and replay["original_model_sha256"] == base["model_sha256"]
                            and replay["map_sha256"] == base["map_sha256"]
                            and replay["selected_chains"] == base["chains"]
                            and digest(cif) == replay["model_sha256"] and digest(volume) == base["map_sha256"]):
                        saved.update(replay=replay, model_only=True, pdb=pdb, chains=base["chains"],
                                     resolution_angstrom=base["resolution_angstrom"])
                write_json(path, saved)
            inventory.append(saved)
            write_json(folder / "coordinate_replay_inventory.json", dict(sources=inventory))
            print(saved["model_key"], saved["qualification"], flush=True)
        available = [row for row in inventory if all(key in row for key in DATASET_FIELDS)]
        dataset = folder / "classification_dataset_manifest.json"
        write_json(dataset, {"dataset_version": 1,
            "sources": [{key: row[key] for key in DATASET_FIELDS} for row in available]})
        write_json(folder / "geometry_stress_cohort.json", {
            "dataset_sha256": digest(dataset), "sigma": sigma, "seed": seed,
            "perturbations": [row["replay"] for row in inventory if "replay" in row],
            "model_only": [row for row in inventory if row.get("model_only")],
        })



if __name__ == "__main__":
    main()

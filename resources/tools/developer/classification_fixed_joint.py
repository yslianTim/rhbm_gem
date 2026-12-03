#!/usr/bin/env python3
"""Bind previously audited Joint records and the production 9EVX A/B run to the source lock."""

import argparse
import csv
import json
from pathlib import Path

from classification_apoferritin_cohort import digest, write_json


def create_plan(manifest, training_dataset, training_audit, validation_dataset, validation_audit, recomputed):
    lock = json.loads(manifest.read_text())
    planned = {}
    for dataset, audit in [(training_dataset, training_audit), (validation_dataset, validation_audit)]:
        sources = {row["map_family"].upper(): row for row in json.loads(dataset.read_text())["sources"]}
        audited = {row["pdb"]: row for row in json.loads(audit.read_text())["sources"]}
        for row in lock["sources"]:
            pdb = row["source_id"]
            source = sources.get(row["emdb_accession"])
            reference = audited.get(pdb)
            if not source or not reference or pdb == "9EVX":
                continue
            if (reference["chains"] != row["selected_chains"] or
                    any(source[key] != row[key] for key in ("model_sha256", "map_sha256"))):
                raise ValueError(f"Historical Joint scope or fingerprints disagree for {pdb}")
            planned[pdb] = {
                "database": str((dataset.parent / source["database"]).resolve()),
                "key": source["model_key"], "joint_run": reference["joint"]["joint_run"],
                "disposition": "Reused",
            }
    planned["9EVX"] = {"database": str(recomputed.resolve()), "key": "9evx-ab",
                       "disposition": "Recomputed"}
    if set(planned) != {row["source_id"] for row in lock["sources"]}:
        raise ValueError("Unresolved Joint plan for the fixed cohort")
    return {"dataset_manifest_sha256": digest(manifest), "sources": planned}


def qualification_csv(ledger, output):
    fields = ["source", "role", "full_targets", "disposition", "qualification", "joint_run",
              "contributor_model_non_hydrogen", "accepted_output", "accepted_buffer",
              "fixed_halo", "width_bound", "geometry_available", "Y2_available", "Y5_available",
              "qualification_seconds", "total_seconds", "failed_checks"]
    with output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(json.loads(ledger.read_text())["sources"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("training_dataset", type=Path)
    parser.add_argument("training_audit", type=Path)
    parser.add_argument("validation_dataset", type=Path)
    parser.add_argument("validation_audit", type=Path)
    parser.add_argument("recomputed_9evx_database", type=Path)
    parser.add_argument("plan", type=Path)
    args = parser.parse_args()
    write_json(args.plan, create_plan(args.manifest, args.training_dataset, args.training_audit,
                                     args.validation_dataset, args.validation_audit, args.recomputed_9evx_database))


if __name__ == "__main__":
    main()

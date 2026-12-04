"""Verify snapshot provenance and export the classifier's input rows."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("probe", "data", "shared", "previous", "new", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("roles", nargs="+")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    fixed = json.loads(Path("resources/models/element_prediction_v1.json").read_text())
    official = {x["source_id"]: x for x in fixed["provenance"]["training_sources"]}
    with Path(__file__).with_name("split.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["role"] not in args.roles:
                continue
            pdb = row["pdb"]
            key = pdb.lower() + "_unsharpened"
            location = row["database"]
            if location == "shared":
                db = args.shared
            else:
                kind, name = location.split("/")
                db = getattr(args, kind) / name
            inventory = args.output / (pdb + ".json")
            subprocess.run([args.probe, db, key, args.output / (pdb + ".tsv"), inventory], check=True)
            observed = json.loads(inventory.read_text())
            if observed["pdb_id"].upper() != pdb or observed["emdb_id"] != "EMD-" + row["emdb"]:
                raise ValueError(f"{pdb}: accession mismatch")
            if observed["selected_chains"] != row["chains"].split(","):
                raise ValueError(f"{pdb}: selection mismatch")
            if observed["simulation"] or not 0 < observed["resolution_angstrom"] < 2:
                raise ValueError(f"{pdb}: ineligible resolution or simulated map")
            for kind in ("model", "map"):
                field = kind + "_sha256"
                if observed[field] != sha256(args.data / row[kind]):
                    raise ValueError(f"{pdb}: input bytes disagree with snapshot {field}")
                if pdb in official and observed[field] != official[pdb][field]:
                    raise ValueError(f"{pdb}: input bytes disagree with B0 {field}")
            observed.update(role=row["role"], map_processing="local unsharpened designation, fingerprint matched",
                            original_B0_joint_run=official[pdb]["joint_run"] if pdb in official else None)
            inventory.write_text(json.dumps(observed, indent=2) + "\n")
            print(pdb, row["role"], observed["target_count"], observed["own_signal_available"], flush=True)


if __name__ == "__main__":
    main()

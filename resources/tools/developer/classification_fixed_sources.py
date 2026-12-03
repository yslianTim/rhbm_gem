#!/usr/bin/env python3
"""Lock the specified unsharpened sources and their deposited target inventory."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import subprocess

from classification_apoferritin_cohort import digest, inspect_inputs, write_json


DOCS = Path(__file__).resolve().parents[3] / "docs/developer"
TRAINING = DOCS / "classification-apoferritin-transfer/apoferritin_training_manifest.json"
VALIDATION = (
    ("8DQV", "EMD-27661", 1.52, ["A", "B", "U", "V"], "huc-hydrogenase",
     "8dqv.cif", "emd_27661_unsharpened.map"),
    ("9EVX", "EMD-50019", 1.71, ["A", "B"], "photosystem-ii",
     "9evx.cif", "emd_50019_unsharpened.map"),
    ("6CVM", "EMD-7770", 1.90, ["A", "Y"], "beta-galactosidase",
     "6cvm.cif", "emd_7770_unsharpened.map"),
)
PROCESSING = {"user-designated unsharpened", "verified unsharpened"}
NORMALIZATION = "Existing production global multiplicative map normalization"


def catalog(data):
    training = json.loads(TRAINING.read_text())["sources"]
    for index, entry in enumerate(training, 1):
        yield (entry, "training", "apoferritin", f"APF-R{index:02}", entry["parent"],
               data, "User-specified historical apoferritin training manifest")
    for pdb, emdb, resolution, chains, family, model, volume in VALIDATION:
        yield (dict(pdb=pdb, emdb=emdb, resolution_angstrom=resolution, chains=chains,
                    model=model, map=volume), "validation", family, pdb, None,
               Path("/Users/yslian/data"), "User-specified VD-U3 Model/Map paths")


def lock_inputs(data, historical):
    claims = {}
    for path in historical:
        for entry in json.loads(path.read_text())["sources"]:
            if "model_sha256" in entry and "map_sha256" in entry:
                claims[(entry["pdb"], entry["map"])] = (entry["model_sha256"], entry["map_sha256"])
    sources = []
    for entry, role, family, group, parent, root, provenance in catalog(data):
        measured = inspect_inputs(root, entry)
        status = measured["admission"]
        known = claims.get((entry["pdb"], entry["map"]))
        if status == "in-scope":
            if known is not None and known != (measured["model_sha256"], measured["map_sha256"]):
                raise ValueError(f"Historical fingerprint conflict for {entry['pdb']}")
        sources.append({
            "source_id": entry["pdb"], "pdb_accession": entry["pdb"],
            "emdb_accession": entry["emdb"], "source_role": role,
            "biological_family_id": family, "reconstruction_group_id": group,
            "experimental_parent_id": parent, "model_path": str(root / entry["model"]),
            "map_path": str(root / entry["map"]), "selected_chains": entry["chains"],
            "resolution_angstrom": entry["resolution_angstrom"],
            "map_processing": "user-designated unsharpened", "map_processing_provenance": provenance,
            "map_normalization_contract": NORMALIZATION, "admission_status": status,
            "historical_fingerprint_match": status == "in-scope" and known is not None,
            **{key: measured.get(key) for key in (
                "model_sha256", "map_sha256", "resolution_method", "resolution_provenance",
                "grid_dimensions", "voxel_spacing_angstrom", "axis_order",
                "origin_header_angstrom", "start_indices_crs", "missing_inputs")},
        })
    return {"contract": "fixed-unsharpened-v1", "training_domain": "TD-U8",
            "validation_domain": "VD-U3", "training_data_directory": str(data),
            "sources": sources}


def verify_registry(manifest, data, verify_bytes=True):
    expected = list(catalog(data))
    sources = manifest["sources"]
    if manifest["contract"] != "fixed-unsharpened-v1" or (
            manifest["training_domain"], manifest["validation_domain"]) != ("TD-U8", "VD-U3"):
        raise ValueError("Unexpected dataset contract")
    if len(sources) != len(expected) or len({r["source_id"] for r in sources}) != len(expected):
        raise ValueError("Missing or duplicate fixed sources")
    fingerprints = set()
    for source, (entry, role, family, group, parent, root, provenance) in zip(sources, expected, strict=True):
        model, volume = root / entry["model"], root / entry["map"]
        fields = {
            "source_id": entry["pdb"], "pdb_accession": entry["pdb"], "emdb_accession": entry["emdb"],
            "source_role": role, "biological_family_id": family, "reconstruction_group_id": group,
            "experimental_parent_id": parent, "model_path": str(model), "map_path": str(volume),
            "selected_chains": entry["chains"], "resolution_angstrom": entry["resolution_angstrom"],
            "map_normalization_contract": NORMALIZATION,
        }
        if any(source[key] != value for key, value in fields.items()):
            raise ValueError(f"Fixed identity, path, grouping or scope changed for {entry['pdb']}")
        if (source["map_processing"] not in PROCESSING or not source["map_processing_provenance"] or
                (source["map_processing"] == "user-designated unsharpened" and
                 source["map_processing_provenance"] != provenance)):
            raise ValueError(f"Invalid processing provenance for {entry['pdb']}")
        if source["admission_status"] != "in-scope" or not model.is_file() or not volume.is_file():
            raise ValueError(f"Fixed source unavailable or out of scope: {entry['pdb']}")
        if not 0 < source["resolution_angstrom"] < 2 or source["resolution_method"] != "FSC 0.143 CUT-OFF":
            raise ValueError(f"Invalid resolution for {entry['pdb']}")
        pair = source["model_sha256"], source["map_sha256"]
        if pair in fingerprints:
            raise ValueError("Duplicate Model/Map reconstruction")
        fingerprints.add(pair)
        if verify_bytes and (digest(model), digest(volume)) != pair:
            raise ValueError(f"Model/Map fingerprint mismatch for {entry['pdb']}")


def inventory(manifest, targets):
    strata = {r["source_id"]: Counter() for r in manifest["sources"]}
    serials = set()
    with targets.open(newline="") as stream:
        for row in csv.DictReader(stream):
            source = row["source"]
            key = source, row["serial"]
            if key in serials:
                raise ValueError(f"Duplicate canonical atom {key}")
            serials.add(key)
            strata[source][row["element"], row["stratum"]] += 1
    for source in manifest["sources"]:
        counts = strata[source["source_id"]]
        elements = Counter()
        for (element, _), count in counts.items():
            elements[element] += count
        if source["admission_status"] == "in-scope" and not counts:
            raise ValueError(f"No selected atoms for {source['source_id']}")
        source["target_inventory"] = {
            "non_hydrogen": sum(counts.values()), "elements": dict(elements),
            "CNOS": sum(elements[e] for e in "CNOS"), "CNO": sum(elements[e] for e in "CNO"),
            "strata": {kind: {element: n for (element, k), n in sorted(counts.items()) if k == kind}
                       for kind in sorted({k for _, k in counts})},
        }
    manifest["target_inventory_sha256"] = digest(targets)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("runner", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--historical", type=Path, nargs="+", required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    manifest = lock_inputs(args.data, args.historical)
    inputs = args.output / "source_inputs.json"
    write_json(inputs, manifest)
    subprocess.run([str(args.runner), str(inputs), str(args.output), "1", "dataset-lock",
                    "--fixed-targets"], check=True)
    inventory(manifest, args.output / "fixed_unsharpened_target_inventory.csv")
    write_json(args.manifest, manifest)
    verify_registry(manifest, args.data, verify_bytes=False)
    print(digest(args.manifest))


if __name__ == "__main__":
    main()

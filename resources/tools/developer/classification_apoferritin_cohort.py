#!/usr/bin/env python3
"""Audit the fixed P5H training cohort and prepare the developer runner's input."""

import argparse
from collections import Counter
import csv
import hashlib
import json
import math
import re
import sqlite3
from pathlib import Path


CONTRACTS = {
    "schema_version": 28,
    "estimator_contract": "guarded-joint-ls-v1",
    "objective_contract": "parent-normalized-half-rss-v1",
    "support_contract": "sphere-fma-v1",
    "parameterization_contract": "fixed-output-domain-buffer-expansion-v1",
}


def admission(resolution, conflict=False):
    if conflict:
        return "provenance-conflict"
    if resolution is None or not math.isfinite(resolution) or resolution <= 0:
        return "unavailable"
    return "in-scope" if resolution < 2.0 else "out-of-scope"


def cif_field(model, key):
    matches = re.findall(r"^" + re.escape(key) + r"[ \t]+([^\n]+)$", model, re.MULTILINE)
    if len(matches) == 1:
        return matches[0].strip().strip("'\"")
    return None


def map_header(path):
    import struct

    with path.open("rb") as stream:
        header = stream.read(1024)
    if len(header) != 1024 or header[208:212] != b"MAP ":
        raise ValueError(f"Invalid MRC header in {path}")
    stamp = header[212:214]
    if stamp not in (b"DA", b"DD", b"\x11\x11"):
        raise ValueError(f"Unknown MRC byte order in {path}")
    endian = ">" if stamp == b"\x11\x11" else "<"
    dims = struct.unpack_from(endian + "3i", header)
    sampling = struct.unpack_from(endian + "3i", header, 28)
    cell = struct.unpack_from(endian + "3f", header, 40)
    return {
        "grid_dimensions": dims,
        "voxel_spacing_angstrom": [length / count for length, count in zip(cell, sampling)],
        "origin_header_angstrom": struct.unpack_from(endian + "3f", header, 196),
        "start_indices_crs": struct.unpack_from(endian + "3i", header, 16),
        "axis_order": struct.unpack_from(endian + "3i", header, 64),
    }


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def inspect_run(database, key, source):
    with sqlite3.connect(f"{database.resolve().as_uri()}?mode=ro", uri=True) as connection:
        record = connection.execute(
            "SELECT result_json FROM model_joint_result WHERE key_tag=?", (key,)
        ).fetchone()
        identity = connection.execute(
            "SELECT pdb_id, emd_id, map_resolution FROM model_object WHERE key_tag=?", (key,)
        ).fetchone()
        chains = connection.execute(
            "SELECT DISTINCT chain_id FROM model_atom WHERE key_tag=? AND is_selected=1", (key,)
        ).fetchall()
        atoms = connection.execute(
            """SELECT a.element, a.sequence_id, a.component_id, a.atom_id, c.type
               FROM model_atom a LEFT JOIN model_component c USING (key_tag, component_key)
               WHERE a.key_tag=? AND a.is_selected=1 AND a.element<>1""", (key,)
        ).fetchall()
    if not identity or not record:
        raise ValueError(f"Missing persisted Model or Joint result for {key}")
    joint = json.loads(record[0])
    metadata = joint["metadata"]
    expected = (source["pdb"], source["emdb"], source["resolution_angstrom"])
    if tuple(identity) != expected or {c[0] for c in chains} != set(source["chains"]):
        raise ValueError(f"Persisted pair, resolution or selected chains disagree for {key}: {identity}, {chains}")
    for field in ("model_sha256", "map_sha256"):
        if metadata.get(field) != source[field]:
            raise ValueError(f"Persisted {field} disagrees for {key}")
    if metadata["simulation"] or not metadata["map_normalization"]["applied"]:
        raise ValueError(f"Unexpected production fitting inputs for {key}")
    if any(joint.get(field) != value for field, value in CONTRACTS.items()):
        raise ValueError(f"Persisted Joint contract disagrees for {key}")
    reconstruction = joint.get("contributor_reconstruction")
    selected_metadata = {field: metadata[field] for field in
                         ("solver", "grid_size", "grid_spacing", "origin", "software", "map_normalization")}
    failed_checks = [check["name"] for check in joint["evidence"] if check["status"] == "failed"]
    counts = Counter(atom[0] for atom in atoms)
    categories = Counter()
    polymer_sites = Counter()
    for element, sequence, component, atom, component_type in atoms:
        if component == "HOH":
            categories["water"] += 1
        elif component_type and "peptide linking" in component_type.lower():
            categories["protein_polymer"] += 1
            polymer_sites[(sequence, component, atom, element)] += 1
        else:
            categories["other"] += 1
    return {"joint_run": reconstruction["joint_run_id"] if reconstruction else None,
            "joint_runtime_status": joint["target_runtime_convergence"],
            "reconstruction_contract": reconstruction["contract"] if reconstruction else None,
            "failed_checks": failed_checks, "metadata": selected_metadata,
            "selected_non_H": len(atoms), "selected_elements": {label: counts[number]
                for label, number in zip("CNOS", (6, 7, 8, 16))}, "target_categories": dict(categories),
            "polymer_sequence_atom_sites": len(polymer_sites),
            "polymer_sites_repeated_across_selected_chains": sum(n > 1 for n in polymer_sites.values())}


def inspect_inputs(data, entry):
    source = dict(entry)
    model, volume = data / source["model"], data / source["map"]
    if not model.is_file() or not volume.is_file():
        return dict(source, admission="unavailable", missing_inputs=[
            path.name for path in (model, volume) if not path.is_file()])
    cif = model.read_text()
    field = cif_field(cif, "_em_3d_reconstruction.resolution")
    try:
        measured = float(field) if field is not None else None
    except ValueError:
        measured = None
    if measured is not None and not math.isfinite(measured):
        measured = None
    method = cif_field(cif, "_em_3d_reconstruction.resolution_method")
    verified_pair = (cif_field(cif, "_entry.id") or "").upper() == source["pdb"] and bool(
        re.search(r"^EMDB\s+(?:\.\s+)?" + re.escape(source["emdb"]) + r"\b", cif, re.MULTILINE))
    conflict = not verified_pair or (measured is not None and measured != source["resolution_angstrom"])
    status = admission(measured if method == "FSC 0.143 CUT-OFF" else None, conflict)
    return dict(source, admission=status, local_fsc_angstrom=measured, resolution_method=method,
                resolution_provenance=[source["model"], f'https://www.ebi.ac.uk/emdb/{source["emdb"]}'],
                doi=cif_field(cif, "_citation.pdbx_database_id_DOI"),
                symmetry=cif_field(cif, "_em_single_particle_entity.point_symmetry"),
                particle_count=cif_field(cif, "_em_3d_reconstruction.num_particles"),
                model_sha256=digest(model), map_sha256=digest(volume), **map_header(volume))


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_directory", type=Path)
    parser.add_argument("database_mapping", type=Path, help="JSON mapping PDB IDs to database and model_key")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    catalog = Path(__file__).resolve().parents[3] / "docs/developer/classification-apoferritin-transfer"
    plan = json.loads((catalog / "apoferritin_training_manifest.json").read_text())
    audit = json.loads((catalog / "apoferritin_experimental_group_audit.json").read_text())
    mapping = json.loads(args.database_mapping.read_text())
    args.output.mkdir(parents=True, exist_ok=True)
    sources, dataset, settings = [], [], set()
    for entry in plan["sources"]:
        source = inspect_inputs(args.data_directory, entry)
        parent = audit["groups"][source["parent"]]
        if source["pdb"] not in parent["pdb"] or source.get("doi", parent["doi"]) != parent["doi"]:
            raise ValueError(f"Experimental-parent record disagrees for {source['pdb']}")
        source["empiar"] = parent["empiar"]
        source["joint"] = None
        sources.append(source)
        if source["admission"] != "in-scope" or source["pdb"] not in mapping:
            continue
        target = mapping[source["pdb"]]
        database = Path(target["database"])
        key = target["model_key"]
        source["joint"] = inspect_run(database, key, source)
        settings.add(json.dumps(source["joint"]["metadata"]["solver"], sort_keys=True))
        dataset.append({"database": str(database.resolve()), "model_key": key,
                        "validation_group": source["parent"], "map_family": source["emdb"].lower(),
                        "model_sha256": source["model_sha256"], "map_sha256": source["map_sha256"]})
    if len(settings) > 1:
        raise ValueError("Training runs disagree on the production solver settings")
    # The grouped evaluator also coalesces sources sharing either fingerprint.
    # Require the provenance ledger to agree before publishing any fold input.
    for field in ("model_sha256", "map_sha256"):
        parents = {}
        for source in sources:
            if field not in source:
                continue
            previous = parents.setdefault(source[field], source["parent"])
            if previous != source["parent"]:
                raise ValueError(f"Review shared {field} across {previous} and {source['parent']}")
    write_json(args.output / "apoferritin_training_manifest.json", dict(plan, sources=sources))
    write_json(args.output / "classification_dataset_manifest.json", {"dataset_version": 1, "sources": dataset})
    with (args.output / "apoferritin_source_qualification.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("pdb", "parent", "admission", "joint_runtime_status", "joint_run",
                         "selected_non_H", *"CNOS", "protein_polymer", "water", "other",
                         "polymer_sites", "repeated_polymer_sites", "failed_checks"))
        for source in sources:
            joint = source["joint"]
            prefix = (source["pdb"], source["parent"], source["admission"])
            if not joint:
                writer.writerow((*prefix, "unavailable"))
                continue
            writer.writerow((*prefix, joint["joint_runtime_status"], joint["joint_run"],
                joint["selected_non_H"], *(joint["selected_elements"][label] for label in "CNOS"),
                *(joint["target_categories"].get(category, 0) for category in ("protein_polymer", "water", "other")),
                joint["polymer_sequence_atom_sites"], joint["polymer_sites_repeated_across_selected_chains"],
                "|".join(joint["failed_checks"])))


if __name__ == "__main__":
    main()

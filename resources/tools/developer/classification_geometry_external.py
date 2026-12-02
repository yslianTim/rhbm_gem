#!/usr/bin/env python3
"""Prepare new independent sources and attribute frozen, matched external contrasts."""

import argparse
from collections import defaultdict
import gzip
import json
import math
from pathlib import Path
import shutil

from classification_apoferritin_cohort import inspect_inputs, inspect_run, write_json
from classification_geometry_baseline import read, verify_replay
from classification_geometry_reliability import contribution
from classification_geometry_stress_summary import paired, rows, scores, write
from classification_transfer_confirmation import aggregate, paired as external_paired


V4_SOURCES = (
    ("9T0K",55403,"human-erythrocyte-catalase",1.87,"A","Slowik et al. human erythrocyte catalase acquisition"),
    ("7MBX",23749,"cholecystokinin-1-receptor",1.95,"F","Mobbs et al. human CCK1 receptor Gs acquisition"),
    ("8PRW",17840,"yeast-type-i-fatty-acid-synthase",1.90,"A","Singh et al. yeast FAS acetyl-CoA/malonyl-CoA/NADP acquisition"),
)
STRESS_KNOWN = ("6CVM","8DQV","9EVX")


def preflight(inputs, output):
    sources = []
    for pdb, emdb, family, resolution, chain, parent in V4_SOURCES:
        output_map = inputs / f"emd_{emdb}.map"
        if not output_map.is_file():
            temporary = output_map.with_suffix(".part")
            with gzip.open(str(output_map)+".gz","rb") as src, temporary.open("wb") as dest:
                shutil.copyfileobj(src,dest)
            temporary.rename(output_map)
        record = inspect_inputs(inputs,dict(pdb=pdb,emdb=f"EMD-{emdb}",family=family,
            experimental_parent=parent, resolution_angstrom=resolution, chains=[chain], tier="V4",
            model=f"{pdb.lower()}.cif", map=output_map.name,
            model_download=f"https://files.rcsb.org/download/{pdb.lower()}.cif",
            map_download=f"https://files.rcsb.org/pub/emdb/structures/EMD-{emdb}/map/{output_map.name}.gz",
            volume=f"https://www.ebi.ac.uk/emdb/EMD-{emdb}", deposition=f"https://www.rcsb.org/experimental/{pdb}",
            map_processing="deposited primary EMDB volume; gzip decompression only"))
        if record["admission"] != "in-scope":
            raise ValueError(f"V4 source provenance could not be confirmed: {record}")
        sources.append(record)
    write_json(output,dict(cohort_version=1,status="V4 pre-prediction source lock",sources=sources,
        scope="Select one chain representing the new family; always use complete deposited contributor Model",
        design="Families selected by independent biological and experimental provenance without classification outcomes"))


def known_stress(transfer, prior, output):
    ledger = read(transfer / "non_apoferritin_validation_manifest.json")
    original = {row["pdb"]:row for row in ledger["sources"]}
    original_entries = {row["map_family"]:row for row in read(transfer/"classification_dataset_manifest.json")["sources"]}
    modes = {"clean":{"sources":[],"audited":[]}, "sigma-0.05":{"sources":[],"audited":[]}}
    for pdb in STRESS_KNOWN:
        base = dict(original[pdb])
        root = prior/pdb.lower()
        manifest = read(root/"geometry_degraded_manifest.json")
        plan, = manifest["sources"]
        base["chains"] = plan["chains"]
        for key in ("model_sha256","map_sha256"):
            if base[key] != plan[key]:
                raise ValueError(f"Known stress input changed for {pdb}")
        for name,sigma in (("clean",0.),("sigma-0.05",.05)):
            if not sigma and pdb != "9EVX":
                entry = original_entries[base["emdb"].lower()]
                modes[name]["sources"].append(entry)
                modes[name]["audited"].append(base)
                continue
            bundle = root/f"s20261201-sigma{sigma:g}"
            entry, = read(bundle/"classification_dataset_manifest.json")["sources"]
            replay, = [json.loads(line) for line in (root/"geometry_degraded_run_evidence.jsonl").read_text().splitlines()
                       if json.loads(line).get("sigma") == sigma]
            clean = original_entries[base["emdb"].lower()] if pdb != "9EVX" else read(
                root/"s20261201-sigma0/classification_dataset_manifest.json")["sources"][0]
            verified = verify_replay(entry,replay,dict(base,parent=base["family"]),
                bundle/(plan["key"]+".cif") if sigma else Path(plan["model"]),Path(plan["map"]),clean)
            modes[name]["sources"].append(entry)
            audited = dict(base,model_sha256=entry["model_sha256"], replay=verified["replay"])
            audited["joint"] = inspect_run(Path(entry["database"]),entry["model_key"],audited)
            modes[name]["audited"].append(audited)
    for mode, config in modes.items():
        folder = output/mode
        folder.mkdir(parents=True,exist_ok=True)
        write_json(folder/"classification_dataset_manifest.json",dict(dataset_version=1,sources=config["sources"]))
        write_json(folder/"non_apoferritin_validation_manifest.json",dict(ledger,sources=config["audited"]))


def summary(folder, frozen, cohort, condition, sigma, seed):
    aggregate(folder,cohort)
    external_paired(folder,cohort)
    manifest = read(frozen)
    matrix = manifest["policies"]
    if condition in ("GS-D1","GS-D2","clean-reference"):
        variant = next(row for row in manifest["geometry_reliability"]["stress_training"]
                       if row["sigma"] == (.025 if condition == "clean-reference" else sigma) and row["seed"] == seed)
        matrix = variant["GS-D1" if condition == "clean-reference" else condition]
    policies = {r["task"]:r for r in matrix if r["name"] == "V-GS-G1"}
    queries, signal = {}, defaultdict(dict)
    candidates = {(r["task"],r["policy"],r["family"],r["source"],r["serial"]):r["true_class_candidate"]
                  for r in rows(folder/"geometry_reliability_external_candidates.csv")}
    for row in rows(folder / "external_predictions.csv"):
        idx = tuple(row[field] for field in ("task","family","source","serial"))
        if row["policy"] == "V-GS-G1":
            queries[idx] = row
        elif row["policy"] in {"V-GS-Y2","V-GS-Y5"}:
            signal[row["policy"].removeprefix("V-GS-")][idx] = row
    table, strata, elements = [], [], []
    for rep, values in signal.items():
        if set(queries) != set(values):
            raise ValueError("External frozen policies have differing target populations")
        groups = defaultdict(list)
        for key, before in queries.items():
            task,family,source,serial = key
            row = values[key]
            if row["element"] != before["element"]:
                raise ValueError("External paired truth is inconsistent")
            frozen_row = policies[task]
            k = frozen_row["k"]
            raw = [float(before["p_"+e]) for e in task if before["p_"+e]]
            gap, margin = "", ""
            if raw:
                proportions = sorted(raw,reverse=True)
                gap = str(round(k*(proportions[0]-proportions[1])))
                priors = frozen_row["block_preprocessing"]["vote_measure"]["pooled_priors"]
                mass = sorted((p/q**frozen_row["alpha"] for p,q in zip(raw,priors,strict=True)),reverse=True)
                margin = str((mass[0]-mass[1])/math.fsum(mass))
            groups[task,family].append(dict(G1=before["prediction"],GS=row["prediction"],element=row["element"],
                raw_vote_gap=gap,raw_vote_k=str(k) if raw else "",adjusted_margin=margin,
                serial=serial,map_family=source,geometry_eligible=before["eligible"],signal_eligible=row["eligible"],
                true_class_candidate=candidates.get((task,row["policy"],family,source,serial))))
        for (task,family), data in groups.items():
            fields = dict(task=task,group=family,representation=rep,design=condition,seed=seed,sigma=sigma)
            for population, targets in (("end-to-end",data),
                ("common-qualified",[r for r in data if r["geometry_eligible"] == r["signal_eligible"] == "1"])):
                if targets:
                    g,s = scores(targets,"G1"),scores(targets,"GS")
                    table.append(dict(fields,population=population,target=len(targets),geometry_ba=g["ba"],signal_ba=s["ba"],
                        actual_gain=s["ba"]-g["ba"], coverage=s["predicted"]/len(targets),**paired(targets)))
            for axis in ("raw","prior-adjusted"):
                margin_classes, contrasts, _ = contribution(data,fields,axis)
                strata.extend(margin_classes)
                elements.extend(contrasts)
    write(folder/"frozen_signal_paired_family_results.csv",table)
    write(folder/"frozen_reliability_strata.csv",strata)
    write(folder/"frozen_reliability_element_attribution.csv",elements)


def paired_queries(folder):
    inventory = folder/"external-audit/external_inventory_reconciliation.jsonl"
    sources = {row["model_key"]: row["pdb"] for line in inventory.read_text().splitlines()
               if (row := json.loads(line)).get("model_key")}
    policies = {"V-GS-G1": "G1", "V-GS-Y2": "Y2", "V-GS-Y5": "Y5"}
    groups = defaultdict(dict)
    for row in rows(folder/"external_predictions.csv"):
        policy = policies.get(row["policy"])
        if policy is None:
            continue
        source = sources[row["source"]]
        group = groups[row["task"], row["family"], source]
        sample = group.setdefault((row["serial"], row["element"]), {"element": row["element"]})
        if policy in sample:
            raise ValueError(f"Duplicate {source} target/policy in {folder}")
        sample[policy] = row["prediction"]
        sample[policy+"_eligible"] = row["eligible"] == "1"
    return groups


def compare_transfers(reference, shifted, output):
    before, after = paired_queries(reference), paired_queries(shifted)
    results = []
    for task, family, pdb in sorted(before.keys() | after.keys()):
        clean = before.get((task, family, pdb), {})
        stress = after.get((task, family, pdb), {})
        paired_keys = clean.keys() & stress.keys()
        for rep in ("Y2", "Y5"):
            for population in ("end-to-end", "common-qualified-both"):
                keys = sorted(paired_keys)
                if population == "common-qualified-both":
                    keys = [key for key in keys if all(group[key][policy+"_eligible"]
                            for group in (clean, stress) for policy in ("G1", rep))]
                complete = bool(keys) and (population != "end-to-end" or clean.keys() == stress.keys())
                data = dict(task=task, family=family, pdb=pdb, representation=rep, population=population,
                            clean_targets=len(clean), stress_targets=len(stress), paired_targets=len(keys),
                            status="Evaluated" if complete else "Unavailable")
                for name, group in (("clean", clean), ("stress", stress)):
                    if complete:
                        g, s = (scores([group[key] for key in keys], policy) for policy in ("G1", rep))
                        data.update({name+"_geometry_ba": g["ba"], name+"_signal_ba": s["ba"],
                                     name+"_gain": s["ba"]-g["ba"], name+"_signal_coverage": s["predicted"]/s["target"]})
                    else:
                        data.update({name+key: None for key in ("_geometry_ba", "_signal_ba", "_gain", "_signal_coverage")})
                data["compensation_gain"] = data["stress_gain"]-data["clean_gain"] if complete else None
                results.append(data)
    write(output, results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode",required=True)
    setup = modes.add_parser("v4-inventory")
    setup.add_argument("inputs",type=Path)
    setup.add_argument("output",type=Path)
    known = modes.add_parser("known-stress")
    known.add_argument("historical",type=Path)
    known.add_argument("replays",type=Path)
    known.add_argument("output",type=Path)
    study = modes.add_parser("summary")
    study.add_argument("folder",type=Path)
    study.add_argument("policy",type=Path)
    study.add_argument("cohort")
    study.add_argument("condition")
    study.add_argument("--sigma",type=float,default=0.)
    study.add_argument("--seed",type=int,default=20261201)
    compare = modes.add_parser("compare")
    compare.add_argument("reference", type=Path)
    compare.add_argument("shifted", type=Path)
    compare.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.mode == "v4-inventory":
        preflight(args.inputs,args.output)
    elif args.mode == "known-stress":
        known_stress(args.historical,args.replays,args.output)
    elif args.mode == "compare":
        compare_transfers(args.reference,args.shifted,args.output)
    else:
        summary(args.folder,args.policy,args.cohort,args.condition,args.sigma,args.seed)

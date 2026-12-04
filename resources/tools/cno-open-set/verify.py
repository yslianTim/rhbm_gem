"""Check the research probe, frozen predictions and retained production paths."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

from calibrate import KNOWN, decide, p_value, prediction, quantile, validate

MODELS = ("8DQV", "9EVX", "6CVM", "8TO5", "9GHE")
REFERENCES = ("6Z6U", "6Z9E", "6Z9F", "7A6A", "7A6B", "7KOD", "7VD8", "8RQB")


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def require(expr, note):
    if not expr:
        raise AssertionError(note)


def calibration_checks():
    require(quantile([2.], 0.95) == 2., "single-sample quantile")
    require(quantile([1., 2., 2., 4.], 0.50) == 2., "order statistic and tie")
    require(p_value([1., 2., 2., 4.], 2.) == .8, "inclusive conformal ties")
    require(p_value([2.], 3.) == .5, "finite-sample floor")
    for winner in KNOWN:
        require(decide(winner, set(KNOWN)) == winner, "preserve a compatible KNN winner")
    require(decide("N", {"C", "O"}) == "Ambiguous", "nonempty conflict")
    require(decide("N", set()) == "Unknown", "reject all classes")
    require(decide("-", set(KNOWN)) == "Unavailable", "geometry unavailable")
    rank = {"C": .1, "N": .1, "O": .1}
    require(prediction("C", None, rank, "conformal", .1, None) == "Unknown", "strict conformal alpha boundary")
    require(prediction("C", rank, rank, "quantile", .1, rank) == "C", "inclusive quantile boundary")


def captured(args, logfile):
    start = time.monotonic()
    with logfile.open("w") as log:
        process = subprocess.Popen(args, stdout=log, stderr=log)
        _, status, usage = os.wait4(process.pid, 0)
        process.returncode = os.waitstatus_to_exitcode(status)
    require(process.returncode == 0, f"Command failed, see {logfile}")
    return {"wall_seconds": time.monotonic() - start, "peak_rss": usage.ru_maxrss,
            "rss_units": "bytes" if sys.platform == "darwin" else "KiB"}


def relabel(inputs, output, model):
    """Copy a test query and change its labels without changing its observations."""
    output.mkdir(exist_ok=True)
    for pdb in (*REFERENCES, "7N8O", "6V21"):
        shutil.copyfile(inputs / f"{pdb}.tsv", output / f"{pdb}.tsv")
    with (inputs / f"{model}.tsv").open() as original, (output / f"{model}.tsv").open("w", newline="") as changed:
        reader = csv.DictReader(original, delimiter="\t")
        writer = csv.DictWriter(changed, reader.fieldnames, delimiter="\t")
        writer.writeheader()
        for row in reader:
            row["element"] = {"C": "O", "N": "S", "O": "N", "S": "C"}[row["element"]]
            writer.writerow(row)



def check_frozen_csv(scores, study, destination, policy):
    for pdb in ("7N8O", "6V21"):
        shutil.copyfile(study / "scores" / f"{pdb}.tsv", scores / f"{pdb}.tsv")
    for group, models in (("regression", MODELS[:3]), ("final", MODELS[3:])):
        results = destination / group
        results.mkdir(parents=True, exist_ok=True)
        validate(scores, results, policy, models)
        for pdb in models:
            require((results / f"{pdb}.csv").read_bytes() == (study / group / f"{pdb}.csv").read_bytes(),
                    f"Frozen B4 decision drift at {pdb}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cli", "probe", "shared", "study", "historical", "output"):
        parser.add_argument(name, type=lambda p: Path(p).resolve())
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    here = Path(__file__).resolve().parent
    policy = Path("docs/research/cno-open-set/policy.json")
    artifact = Path("resources/models/element_prediction_v1.json")
    cli = args.cli
    profile = {}
    calibration_checks()

    # Study decisions and evidence headers remain deterministic across workers.
    for workers in (1, 2, 4):
        name = f"scores-j{workers}"
        scores = out / name
        profile[name] = captured([args.probe, artifact, args.study / "features", scores,
                                  str(workers), "--scores", *MODELS], out / f"{name}.log")
        for pdb in MODELS:
            require((scores / f"{pdb}.tsv").read_bytes() == (args.study / "scores" / f"{pdb}.tsv").read_bytes(),
                    f"Research score drift at {pdb}, j={workers}")
        check_frozen_csv(scores, args.study, out / f"b4-j{workers}", policy)
        closed = out / f"closed-j{workers}"
        captured([args.probe, artifact, args.study / "features", closed, str(workers), *MODELS],
                 out / f"closed-j{workers}.log")
        for pdb in MODELS:
            require((closed / f"{pdb}.tsv").read_bytes() == (args.study / "closed" / f"{pdb}.tsv").read_bytes(),
                    f"B3 ranking or decision drift at {pdb}, j={workers}")

    # Ground-truth only enters evaluation, after the winner and compatibility decisions.
    model = "8TO5"
    relabel(args.study / "features", out / "permuted", model)
    permuted_scores = out / "permuted-scores"
    captured([args.probe, artifact, out / "permuted", permuted_scores, "4", "--scores", model], out / "permuted.log")
    for name in ("7N8O", "6V21"):
        shutil.copyfile(args.study / "scores" / f"{name}.tsv", permuted_scores / f"{name}.tsv")
    profile["frozen_validation"] = captured(
        [sys.executable, "-B", here / "calibrate.py", "validate", permuted_scores, out / "permuted-validation",
         "--policy", policy, "--datasets", model], out / "permuted-validation.log")
    require((out / "permuted-validation" / f"{model}.csv").read_bytes() == (args.study / "final" / f"{model}.csv").read_bytes(),
            "Query label permutation changed frozen B4 output")

    # Hash the production SQLite before and after real commands, including embedding.
    before = sha256(args.shared)
    key = "8dqv_unsharpened"
    file = key + "_element_prediction.csv"
    reference = (args.study / "p0" / file).read_bytes()
    for workers in (1, 2, 4):
        destination = out / f"cli-j{workers}"
        destination.mkdir(exist_ok=True)
        captured([cli, "element_prediction", "-d", args.shared, "-k", key, "--assume-cnos",
                  "-j", str(workers), "-v", "3", "-o", destination], out / f"cli-j{workers}.log")
        require((destination / file).read_bytes() == reference, "B0 CSV differs by worker count or label evaluation")
        sidecar = json.loads((destination / (key + "_element_prediction_metadata.json")).read_text())
        require(sidecar["csv_sha256"] == sha256(destination / file), "CSV publication digest")
    embedding = out / "embedding"
    embedding.mkdir(exist_ok=True)
    captured([cli, "atom_feature_embedding", "-d", args.shared, "-k", "6z6u_unsharpened", "-j", "1",
              "--seed", "42", "--neighbors", "15", "--min-dist", "0.1", "--epochs", "0", "-o", embedding],
             out / "embedding.log")
    observed_embedding = {}
    for expected in sorted(args.historical.glob("*.csv")):
        observed_embedding[expected.name] = sha256(embedding / expected.name)
        require(observed_embedding[expected.name] == sha256(expected), f"Embedding CSV changed: {expected.name}")
    require(len(observed_embedding) == 2, "Expected both historical embedding CSVs")
    require(before == sha256(args.shared), "Production SQLite bytes changed")
    evidence = dict(calibration_checks="pass", study_decisions_match_across_workers=list(MODELS),
                    research_worker_counts=[1, 2, 4], B4_csv_matches_frozen_workers=[1, 2, 4],
                    B4_label_permutation="identical",
                    bundled_cli_label_flag_and_workers="identical", B0_sqlite_sha256=before,
                    embedding_csv_sha256=observed_embedding, research_runtime=profile)
    (out / "verification.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(json.dumps(evidence, indent=2))


if __name__ == "__main__":
    main()

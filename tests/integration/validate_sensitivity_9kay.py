"""Release check for the v14 9KAY chain A coordinate-sensitivity output directory."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics


def close(value, expected):
    return math.isclose(float(value), expected, rel_tol=0., abs_tol=1e-12)


def check(directory):
    fixture = Path(__file__).resolve().parents[1] / "fixtures/element_prediction/9kay_v14.json"
    expected = json.loads(fixture.read_text())
    prefix = "9KAY_element_prediction"
    metadata = json.loads((directory / f"{prefix}_sensitivity_metadata.json").read_text())
    for key in ("model_sha256", "map_sha256", "artifact_sha256", "output_serial_sha256",
                "output_labels_sha256", "baseline_csv_sha256"):
        assert metadata[key] == expected[key], key
    assert hashlib.sha256((directory / f"{prefix}.csv").read_bytes()).hexdigest() == expected["baseline_csv_sha256"]
    for suffix, field in (("_runs.csv", "runs_sha256"), ("_summary.csv", "summary_sha256"), (".png", "png_sha256")):
        assert hashlib.sha256((directory / f"{prefix}_sensitivity{suffix}").read_bytes()).hexdigest() == metadata[field]
    assert metadata["output_count"] == metadata["target_count"] == metadata["labeled_count"] == 1257
    assert metadata["model_version"] == "atom-cno-open-set-v14" and metadata["k"] == 15
    assert metadata["map_bytes_reread"] and metadata["excluded_label_count"] == 0
    vectors = metadata["vectors"]
    assert len(vectors) == 5 and all(v["eligible"] == 30168 for v in vectors)
    assert {str(v["seed"]): v["vectors_sha256"] for v in vectors} == expected["vectors_sha256"]

    def rows(name):
        with (directory / f"{prefix}_sensitivity_{name}.csv").open(newline="") as stream:
            return list(csv.DictReader(stream))

    runs, summary = rows("runs"), rows("summary")
    assert len(runs) == 51 and len(summary) == 66
    predictions = {(float(r["sigma"]), r["seed"]): r for r in runs}
    groups = {(float(r["sigma"]), r["scope"], r["chain"]): r for r in summary}
    curve = expected["mean_kea"]
    scopes = ("conditional", "end_to_end")
    # Counts from independent pre-migration CSVs for the baseline and the two pilot fits.
    pilot_counts = {(0, ""): (1215, 1224, 216), (1, "188"): (1208, 1217, 215), (10, "188"): (1037, 1098, 152)}
    for step, reference in enumerate(curve):
        sigma = step / 100
        sample = []
        for seed in (expected["csv_sha256"] if step else [""]):
            run = predictions[sigma, seed]
            digest = expected["csv_sha256"][seed][step - 1] if step else expected["baseline_csv_sha256"]
            assert run["qualified"] == run["available"] == "1" and run["csv_sha256"] == digest, (sigma, seed)
            assert (int(run["known_support"]), int(run["n_support"]), int(run["other_support"])) == (1251, 229, 6)
            correct, closed, nitrogen = (int(run[key]) for key in ("known_correct", "closed_correct", "n_correct"))
            key, index = seed or "baseline", step - 1 if step else 0
            unknown = expected["other_unknown"][key][index]
            assert int(run["other_unknown"]) == unknown
            assert 0 <= nitrogen <= 229 and nitrogen <= correct <= closed <= 1251
            if (step, seed) in pilot_counts:
                assert (correct, closed, nitrogen) == pilot_counts[step, seed]
            rates = dict(kea=correct / 1251, closed_accuracy=closed / 1251, n_recall=nitrogen / 229,
                         other_unknown_recall=unknown / 6, kea_loss_pp=100 * (curve[0] - correct / 1251))
            # Earlier v14 reports did not retain per-run false rejections.
            if "known_false_rejection" in run:
                rates["known_false_rejection"] = expected["known_rejected"][key][index] / 1251
            for name, value in rates.items():
                assert close(run[name], value), (sigma, seed, name)
            sample.append(rates)
        assert close(statistics.mean(r["kea"] for r in sample), reference), sigma
        for scope in scopes:
            for chain in ("All", "Main-chain", "Side-chain"):
                group = groups[sigma, scope, chain]
                assert all(int(group[k]) == len(sample) for k in ("planned", "qualified", "available"))
            group = groups[sigma, scope, "All"]
            for name in sample[0]:
                values = [r[name] for r in sample]
                assert int(group[name + "_n"]) == len(values)
                assert close(group[name + "_mean"], statistics.mean(values)), (sigma, name)
                sd = group[name + "_sd"]
                if step:
                    assert close(sd, statistics.stdev(values)), (sigma, name)
                else:
                    assert sd == ""
    integral = sum(a + b for a, b in zip(curve, curve[1:])) / 20
    for scope in scopes:
        assert close(metadata["R"][scope], integral), scope
    print(f"Verified 51 predictions, 66 summary rows and both R values ({integral:.9f})")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    check(parser.parse_args().directory)

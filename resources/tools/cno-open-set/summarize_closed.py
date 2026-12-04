"""Summarize the B0–B3 comparison without dropping unavailable predictions."""
import csv
import json
from pathlib import Path
from statistics import mean
import sys

from metrics import KNOWN, evaluate


def summarize(rows):
    result = {}
    for policy in ("B0", "B1", "B2", "B3", "global"):
        result[policy] = evaluate(
            (row["truth"], {"-": "Unavailable", "S": "Unknown"}.get(row[policy], row[policy]))
            for row in rows)
    result["B0_B1"] = dict(
        candidates_mean_overlap=mean(int(row["B0_B1_candidates"]) for row in rows),
        neighbors_mean_overlap=mean(int(row["B0_B1_neighbors"]) for row in rows),
        neighbors_mean_same_rank=mean(int(row["B0_B1_rank"]) for row in rows),
        candidates_mean_composition={policy: [mean(int(row[policy + "_" + c]) for row in rows)
                                               for c in "CNOS"] for policy in ("B0", "B1")},
        removed_sulfur_false_positives=sum(row["truth"] in KNOWN and row["B0"] == "S" for row in rows),
        changed=sum(row["B0"] != row["B1"] for row in rows))
    result["B1_B2"] = {x: sum(row[x] == "0" for row in rows) for x in (
        "coordinates_equal", "geometry_distances_equal", "integrated_distances_equal", "candidates_equal",
        "neighbors_equal", "votes_equal", "scores_equal")}
    result["B1_B2"].update(prediction_mismatches=sum(row["B1"] != row["B2"] for row in rows),
                          direct_prediction_mismatches=sum(row["B1"] != row["B2_direct"] for row in rows),
                          direct_diff_coordinates=sum(float(row["B2_direct_max_delta"]) > 0 for row in rows),
                          direct_max_delta=max(float(row["B2_direct_max_delta"]) for row in rows))
    integrated = [row for row in rows if row["branch"] == "integrated"]
    result["B2_B3"] = dict(
        prediction_changes=sum(row["B3"] != row["B2"] for row in rows),
        neighbor_set_changes=sum(int(row["B2_B3_neighbors"]) != 15 for row in rows),
        distance_means={key: mean(float(row[key]) for row in integrated) if integrated else None
                        for key in ("B2_geometry_distance", "B2_signal_distance", "B3_geometry_distance",
                                    "B3_signal_distance")},
        global_gate_recall=mean(int(row["global_in_gate"]) / 15 for row in integrated) if integrated else None,
        global_top15_overlap=mean(int(row["global_in_conditional"]) / 15 for row in integrated) if integrated else None,
        width_strata={group: {policy: evaluate((row["truth"], row[policy]) for row in integrated
                                              if (row["boundary"] == "0") == (group == "interior"))
                              for policy in ("B2", "B3")} for group in ("interior", "bound")})
    return result


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    summary = {}
    combined = []
    for name in sys.argv[2:]:
        with (folder / (name + ".tsv")).open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        summary[name] = summarize(rows)
        summary[name]["time"] = json.loads((folder / (name + ".time.json")).read_text())
        combined.extend(rows)
    summary["combined"] = summarize(combined)
    summary["fit"] = json.loads((folder / "fit.json").read_text())
    print(json.dumps(summary, indent=2))

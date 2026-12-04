"""Describe sensitivity to halving each CNO reference class at fixed B3 scaling."""
from collections import defaultdict
import json
from pathlib import Path
from statistics import median
import sys

from calibrate import KNOWN, quantile, read_rows

original, thinned = map(Path, sys.argv[1:3])
summary = {}
for name in sys.argv[3:]:
    groups = defaultdict(list)
    for base, reduced in zip(read_rows(original, name), read_rows(thinned, name), strict=True):
        if base["serial"] != reduced["serial"] or base["B3"] != reduced["B3"]:
            raise ValueError("Density comparison changed the query or the closed-set winner")
        truth = base["truth"]
        for branch in ("G", "S", "I"):
            for m in (1, 3, 5, 10, 15):
                columns = [f"{branch}_{cls}_{m}" for cls in KNOWN if truth not in KNOWN or cls == truth]
                if not base[columns[0]]:
                    continue
                x, y = (min(float(row[key]) for key in columns) for row in (base, reduced))
                if y < x:
                    raise ValueError("Removing references reduced a nearest-neighbor score")
                groups[branch, m, truth].append((x, y))
    summary[name] = {}
    for (branch, m, truth), pairs in sorted(groups.items()):
        ratios = sorted(y / x for x, y in pairs if x > 0)
        summary[name][f"{branch}_{m}_{truth}"] = {
            "n": len(pairs), "higher": sum(y > x for x, y in pairs), "zero_baseline": len(pairs) - len(ratios),
            "median_ratio": median(ratios) if ratios else None, "p95_ratio": quantile(ratios, .95) if ratios else None}
print(json.dumps(summary, separators=(",", ":")))

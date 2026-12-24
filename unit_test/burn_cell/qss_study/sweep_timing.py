"""Summarize staged_clock runs, retaining solver failures."""

import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

root = Path(sys.argv[1])
writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(
    [
        "suite",
        "network",
        "seconds",
        "method",
        "successes",
        "trials",
        "rhs",
        "median_us",
        "min_us",
        "max_us",
    ]
)
for prefix, runs, size in (
    ("co", 3, 56),
    ("he", 3, 56),
    ("repeat", 4, 16),
    ("final", 4, 16),
    ("multi", 3, 16),
):
    groups = defaultdict(list)
    for i in range(1, runs + 1):
        with (root / f"{prefix}{i}.csv").open() as src:
            rows = list(csv.DictReader(src))
        assert len(rows) == size
        for row in rows:
            groups[row["network"], row["seconds"], row["method"]].append(row)
    for key, rows in sorted(groups.items()):
        assert len(rows) == runs
        valid = [r for r in rows if r["rhs"] != "failed"]
        times = [1.0e6 * float(r["cpu_seconds"]) for r in valid]
        stats = [""] * 4
        if valid:
            assert len({r["rhs"] for r in valid}) == 1
            stats = [
                valid[0]["rhs"],
                *[round(op(times), 1) for op in (median, min, max)],
            ]
        writer.writerow([prefix, *key, len(valid), runs, *stats])

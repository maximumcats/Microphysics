"""Summarize rotated staged_clock.py runs for the projection storage study."""

import csv
import statistics
import sys
from collections import defaultdict
from pathlib import Path

root = Path(sys.argv[1])
methods = ("buffer", "scratch", "width", "combined")
out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(["suite", "network", "seconds", "rhs", *[f"{m}_us" for m in methods]])
for suite in ("fixed", "heat"):
    groups = defaultdict(lambda: defaultdict(list))
    for i in range(1, 5):
        with (root / f"{suite}{i}.csv").open() as source:
            rows = list(csv.DictReader(source))
        assert len(rows) == 32
        for row in rows:
            key = row["network"], row["seconds"], row["rhs"]
            groups[key][row["method"]].append(float(row["cpu_seconds"]) * 1e6)
    assert len(groups) == 8
    for key, samples in groups.items():
        assert all(len(samples[m]) == 4 for m in methods)
        out.writerow(
            [suite, *key, *[round(statistics.median(samples[m]), 1) for m in methods]]
        )

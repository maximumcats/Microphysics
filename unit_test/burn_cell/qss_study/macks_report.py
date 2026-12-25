"""Assemble the self-heating results from progress_cases.py."""
import csv
from pathlib import Path
import sys

from matrix import CASES, NETWORKS
from short_burns import TESTS

root = Path(sys.argv[1])
out = csv.writer(sys.stdout, lineterminator="\n")
baseline = {}
for method in ("controller", "diagonal", "relaxed", "normalized", "progress", "refreshed", "shared"):
    rows = {}
    for net in NETWORKS:
        with (root / method / (net + ".csv")).open() as stream:
            data = list(csv.DictReader(stream))
        assert len(data) == 25
        for row in data:
            params = (CASES if row["suite"] == "matrix" else TESTS)[row["case"]]
            if params and not params[3]:
                continue
            key = (net, row["suite"], row["case"])
            assert key not in rows and row["network"] == net
            rows[key] = row
    assert len(rows) == 80
    if not baseline:
        baseline = rows
        out.writerow(["method", *row.keys()])
    assert rows.keys() == baseline.keys()
    completed = []
    for key, r in rows.items():
        assert r["VODE_rhs"] == baseline[key]["VODE_rhs"]
        out.writerow([method, *r.values()])
        if r["status"] == "ok":
            completed.append(r)
    print(method, len(completed), "max half-L1", max(float(r["half_l1"]) for r in completed),
          "above 0.01", sum(float(r["half_l1"]) > 0.01 for r in completed), file=sys.stderr)

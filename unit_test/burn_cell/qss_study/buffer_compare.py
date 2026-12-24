"""Check identical solver paths except for recomputed rate sets on retries."""

import csv
import sys
from pathlib import Path


def read(path):
    rows = {}
    with path.open() as source:
        for line in source:
            row = line.split()
            i, j, k = map(int, row[:3])
            trace = row[-1]
            assert row[3] == "1" and int(row[4]) == trace.count("S")
            assert int(row[5]) == 1 + trace.count("E") + trace.count("R")
            key = i + 16 * (j + 16 * k)
            assert key not in rows
            rows[key] = row
    assert set(rows) == set(range(4096))
    return rows


def compare(original, single):
    extra = []
    for i in range(4096):
        a, b = original[i], single[i]
        assert a[:5] == b[:5] and a[6:-1] == b[6:-1], a[:3]
        assert a[-1].replace("R", "") == b[-1].replace("R", ""), a[:3]
        extra.append(int(b[5]) - int(a[5]))
    assert min(extra) >= 0
    totals = [sum(int(row[5]) for row in data.values()) for data in (original, single)]
    return [*totals, sum(extra), sum(x > 0 for x in extra), max(extra)]


writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(
    [
        "case",
        "network",
        "endpoint_rhs",
        "buffer_rhs",
        "extra_rhs",
        "affected_cells",
        "max_extra_per_cell",
    ]
)
for case in ("deck", "smooth", "hot"):
    for net in ("aprox13", "aprox21"):
        rows = [
            read(Path(root) / case / net / "QSS/lanes.txt") for root in sys.argv[1:]
        ]
        writer.writerow([case, net, *compare(*rows)])

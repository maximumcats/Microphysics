"""Compare the two 8^3 fixed-temperature grids with successful VODE endpoints."""

import csv
import sys
from pathlib import Path
from statistics import median

root = Path(sys.argv[1])
out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(
    [
        "network",
        "method",
        "success",
        "reference_cells_added",
        "mean_rhs_all",
        "median_l1",
        "p95_l1",
        "max_l1",
        "worst_cell",
        "mean_retries",
        "step_fill",
    ]
)


def read(net, method):
    rows = {}
    for line in (root / net / method / "lanes.txt").read_text().splitlines():
        a = line.split()
        key = tuple(map(int, a[:3]))
        assert key not in rows
        rows[key] = (int(a[5]), list(map(float, a[8:-1])) if a[3] == "1" else None)
    assert len(rows) == 512
    return rows


def work(net, method):
    if method == "native":
        return ["", ""]
    steps = [0] * 512
    retries = 0
    for line in (root / net / method / "lanes.txt").read_text().splitlines():
        a = line.split()
        i, j, k = map(int, a[:3])
        assert a[3] == "1" and int(a[4]) == a[-1].count("S")
        assert int(a[5]) == 1 + a[-1].count("E") + a[-1].count("R")
        steps[i + 8 * (j + 8 * k)] = int(a[4])
        retries += a[-1].count("A") - int(a[4])
    return [
        retries / 512,
        sum(steps) / (32 * sum(max(steps[i : i + 32]) for i in range(0, 512, 32))),
    ]


for net in ["aprox13", "aprox21"]:
    ref = {}
    for method in ["tight", "alternate", "fine", "finest"]:
        data = read(net, method)
        old = len(ref)
        for k, (_, x) in data.items():
            if x is not None:
                ref.setdefault(k, x)
        out.writerow(
            [
                net,
                method,
                sum(x is not None for _, x in data.values()),
                len(ref) - old,
                sum(r for r, _ in data.values()) / 512,
                "",
                "",
                "",
                "",
                "",
                "",
            ]
        )
        if len(ref) == 512:
            break
    assert len(ref) == 512
    for method in ["native", "pivot", "stride", "simple", "fused"]:
        data = read(net, method)
        errors = []
        for k, (_, x) in data.items():
            if x is not None:
                assert len(x) == len(ref[k]) == int(net[5:])
                if method != "native":
                    assert abs(sum(x) - 1) < 1e-6 and min(x) >= 0
                errors.append((sum(abs(a - b) for a, b in zip(x, ref[k])) / 2, k))
        errors.sort()
        out.writerow(
            [
                net,
                method,
                len(errors),
                "",
                sum(r for r, _ in data.values()) / 512,
                median(t for t, _ in errors),
                errors[int(0.95 * len(errors))][0],
                *errors[-1],
                *work(net, method),
            ]
        )

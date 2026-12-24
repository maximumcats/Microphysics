"""Summarize only self-heating cases, with a fixed-temperature regression check."""

import csv
import sys
from pathlib import Path
from statistics import median

from matrix import CASES
from short_burns import TESTS

root = Path(sys.argv[1])
out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(
    [
        "network",
        "case",
        "variant",
        "cells",
        "failed",
        "mean_rhs",
        "max_steps",
        "mean_warp_steps",
        "mean_retries",
        "step_fill",
        "median_half_l1",
        "max_half_l1",
        "max_rel_T",
    ]
)
variants = sys.argv[2:] or ["base", "floor", "total", "mid", "both"]


def lanes(p):
    rows = {}
    with p.open() as f:
        for l in f:
            a = l.split()
            i, j, k = map(int, a[:3])
            idx = i + 16 * (j + 16 * k)
            assert idx not in rows
            x = list(map(float, a[8:-1]))
            assert a[3] == "1" and min(x) >= 0 and abs(sum(x) - 1) < 1e-6
            steps = int(a[4])
            rhs = int(a[5])
            trace = a[-1]
            if p.parent.name == "QSS":
                assert steps == trace.count("S") and rhs == 1 + trace.count(
                    "R"
                ) + trace.count("E")
            rows[idx] = (steps, rhs, trace.count("A") - steps, x, float(a[6]))
    assert len(rows) == 4096
    return [rows[i] for i in range(4096)]


for net in ["iso7", "aprox13", "aprox19", "aprox21"]:
    base = {}
    for v in variants:
        with (root / v / (net + ".csv")).open() as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == 25
        for r in rows:
            key = r["suite"] + "/" + r["case"]
            params = (CASES if r["suite"] == "matrix" else TESTS)[r["case"]]
            if params and not params[3]:
                # Tabulation changes the underlying rates, including at fixed T.
                if v != "tables":
                    assert r == base.setdefault(key, r)
                continue
            assert r["status"] == "ok"
            out.writerow(
                [
                    net,
                    key,
                    v,
                    1,
                    0,
                    r["rhs"],
                    "",
                    "",
                    "",
                    "",
                    "",
                    r["half_l1"],
                    abs(float(r["dT"])),
                ]
            )
    if net not in ("aprox13", "aprox21"):
        continue
    for case in ("deck", "smooth", "hot"):
        ref = lanes(root / "ref" / case / net / "tight/lanes.txt")
        for v in variants:
            data = lanes(root / v / case / net / "QSS/lanes.txt")
            steps = [r[0] for r in data]
            fill = sum(steps) / (
                32 * sum(max(steps[i : i + 32]) for i in range(0, len(data), 32))
            )
            errors = [
                sum(abs(a - b) for a, b in zip(r[3], t[3], strict=True)) / 2
                for r, t in zip(data, ref)
            ]
            dt = max(abs(r[4] / t[4] - 1) for r, t in zip(data, ref))
            out.writerow(
                [
                    net,
                    "grid/" + case,
                    v,
                    len(data),
                    0,
                    sum(r[1] for r in data) / len(data),
                    max(steps),
                    sum(steps) / len(data) / fill,
                    sum(r[2] for r in data) / len(data),
                    fill,
                    median(errors),
                    max(errors),
                    dt,
                ]
            )

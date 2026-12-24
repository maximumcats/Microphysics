"""Estimate lockstep lane use from serial solver traces, without timing weights."""

import csv
import io
import random
import re
import sys
from collections import defaultdict
from itertools import zip_longest
from pathlib import Path
from statistics import median

root = Path(sys.argv[1])
summary = csv.writer(sys.stdout, lineterminator="\n")
summary.writerow(
    [
        "case",
        "network",
        "solver",
        "failed",
        "steps_per_cell",
        "rhs_per_cell",
        "step_fill",
        "shuffled_fill",
        "sorted_fill",
        "paired",
        "median_half_l1",
        "p95_half_l1",
        "max_half_l1",
        "max_rel_T",
    ]
)
buffer = io.StringIO()
events = csv.writer(buffer, lineterminator="\n")
events.writerow(
    [
        "case",
        "network",
        "solver",
        "event",
        "lane_events",
        "warp_events",
        "fill",
        "live_fill",
    ]
)


def read(case, net, method):
    lanes = {}
    for line in (root / case / net / method / "lanes.txt").read_text().splitlines():
        i, j, k, ok, steps, rhs, t, _e, *x, trace = line.split()
        key = int(i) + 16 * (int(j) + 16 * int(k))
        assert key not in lanes and len(x) == int(net[5:])
        if ok == "1":
            assert trace.count("S") == int(steps)
            if method == "QSS":
                evaluations = (
                    trace.count("R") if "I" in trace or "R" in trace else int(steps)
                )
                assert int(rhs) == 1 + evaluations + trace.count("E")
            assert abs(sum(map(float, x)) - 1) < 1.0e-6 and min(map(float, x)) >= 0
        lanes[key] = (ok == "1", int(rhs), float(t), list(map(float, x)), trace)
    return [lanes[i] for i in range(4096)]


def groups(seq):
    for i in range(0, len(seq), 32):
        yield seq[i : i + 32]


def fill(counts):
    return sum(counts) / (32 * sum(max(w) for w in groups(counts)))


def paired(rows, ref):
    diffs = []
    for (ok, _, t, x, _), (valid, _, temp, y, _) in zip(rows, ref):
        if ok and valid:
            diffs.append((sum(abs(a - b) for a, b in zip(x, y)) / 2, abs(t / temp - 1)))
    return [
        len(diffs),
        median(x for x, _ in diffs),
        sorted(x for x, _ in diffs)[int(0.95 * len(diffs))],
        max(x for x, _ in diffs),
        max(t for _, t in diffs),
    ]


def slots(traces, delim):
    for parts in zip_longest(*(s.split(delim)[1:] for s in traces)):
        yield [s for s in parts if s is not None]


def analyze(case, net, method, rows, ref):
    steps = [r[-1].count("S") for r in rows]
    shuffled = steps.copy()
    random.Random(42).shuffle(shuffled)
    summary.writerow(
        [
            case,
            net,
            method,
            sum(not r[0] for r in rows),
            sum(steps) / len(rows),
            sum(r[1] for r in rows) / len(rows),
            fill(steps),
            fill(shuffled),
            fill(sorted(steps)),
            *paired(rows, ref),
        ]
    )
    sys.stdout.flush()
    totals = defaultdict(lambda: [0, 0, 0])

    def record(key, issued, active, parent):
        if issued:
            v = totals[key]
            v[0] += active
            v[1] += issued
            v[2] += parent * issued

    for warp in groups(rows):
        for step in slots([r[-1] for r in warp], "S"):
            record("step", 1, len(step), 32)
            for index, attempt in enumerate(slots(step, "A")):
                record("attempt", 1, len(attempt), len(step))
                if index:
                    record("retry", 1, len(attempt), len(step))
                if method == "QSS":
                    ranks = defaultdict(list)
                    for lane in attempt:
                        for stage, pivots in re.findall(r"([FHMD])(P*)", lane):
                            ranks[stage].append(len(pivots))
                    for stage, counts in ranks.items():
                        record(stage, 1, len(counts), len(attempt))
                        record("pivot", max(counts), sum(counts), len(counts))
                    evaluations = sum("E" in s for s in attempt)
                    record(
                        "middle_rhs", int(evaluations > 0), evaluations, len(attempt)
                    )
                else:
                    for cycle in slots(attempt, "N"):
                        jac = sum("J" in s for s in cycle)
                        record("jacobian", int(jac > 0), jac, len(cycle))
                        iters = [s.count("C") for s in cycle]
                        record("corrector", max(iters), sum(iters), len(cycle))
    for key, (active, issued, parent) in sorted(totals.items()):
        assert 0 < active <= parent <= 32 * issued
        events.writerow(
            [
                case,
                net,
                method,
                key,
                active,
                issued,
                active / (32 * issued),
                active / parent,
            ]
        )
    assert totals["step"][0] == sum(steps)
    if method == "QSS":
        assert totals["pivot"][0] == sum(r[-1].count("P") for r in rows)


for net in ("aprox13", "aprox21"):
    for case in ("deck", "smooth", "hot"):
        ref = read(case, net, "tight")
        for method in ("QSS", "VODE", "tight"):
            analyze(
                case,
                net,
                method,
                ref if method == "tight" else read(case, net, method),
                ref,
            )

Path(sys.argv[2]).write_text(buffer.getvalue())

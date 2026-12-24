"""Compare the outputs from progress_cases, progress_grid and lean_extra."""

import csv
import sys
from pathlib import Path

endpoint, buffer = map(Path, sys.argv[1:])
out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(
    ["network", "suite", "case", "endpoint_rhs", "buffer_rhs", "VODE_rhs", "half_l1"]
)


def compare(file, count):
    def read(root):
        with (root / file).open() as stream:
            return list(csv.DictReader(stream))

    left, right = read(endpoint), read(buffer)
    assert len(left) == len(right) == count
    for a, b in zip(left, right):
        calls = a.pop("rhs"), b.pop("rhs")
        assert a == b and a.get("status", "ok") == "ok", (a, b)
        key = a.get("case") or "/".join(a[k] for k in ("T", "rho", "seconds"))
        out.writerow(
            [
                a["network"],
                a.get("suite", "fixed"),
                key,
                *calls,
                a["VODE_rhs"],
                a["half_l1"],
            ]
        )


for net in ("iso7", "aprox13", "aprox19", "aprox21"):
    compare(f"{net}.csv", 25)
    compare(f"fixed-{net}.csv", 13)

for net in (
    "ignition_chamulak",
    "ignition_simple",
    "powerlaw",
    "rprox",
    "triple_alpha_plus_cago",
    "general_null",
    "CNO_He_burn",
    "subch_simple",
    "he-burn-19am",
):
    left, right = [
        (root / f"{net}.txt").read_text().splitlines() for root in (endpoint, buffer)
    ]
    assert len(left) == len(right) == 5
    for x, y in zip(left, right):
        a, b = x.split(), y.split()
        calls = int(a.pop(2)), int(b.pop(2))
        assert a == b
        if net == "general_null" or a[1] == "zero":
            assert len(a) == 3 and a[2] != "None"
            out.writerow([a[0], "extra", a[1], *calls, "", ""])
            continue
        assert len(a) == 6
        out.writerow([a[0], "extra", a[1], *calls, a[2], a[3]])

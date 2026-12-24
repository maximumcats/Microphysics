"""Compare QSS revisions with common VODE references."""

import csv
import sys
from pathlib import Path

w = csv.writer(sys.stdout, lineterminator="\n")
w.writerow(
    [
        "network",
        "suite",
        "case",
        "variant",
        "rhs",
        "VODE_rhs",
        "half_l1",
        "Ni56",
        "VODE_Ni56",
    ]
)
root = Path(sys.argv[1])
for n in ("iso7", "aprox13", "aprox19", "aprox21"):
    for pre in ("", "fixed-"):
        base = []
        for v in ("combined", "pivot", "reuse", "fixed", "stride", "simple", "fused"):
            with (root / v / (pre + n + ".csv")).open() as src:
                rows = list(csv.DictReader(src))
            assert len(rows) == (13 if pre else 25)
            if not base:
                base = rows
            if v == "pivot":
                assert rows == base
            if v == "simple":
                simple = rows
            if v == "fused":
                assert rows == simple
            for x in rows:
                assert x.get("status", "ok") == "ok"
                key = (
                    x["case"]
                    if not pre
                    else "/".join(x[k] for k in ("T", "rho", "seconds"))
                )
                w.writerow(
                    [
                        n,
                        x.get("suite", "grid"),
                        key,
                        v,
                        *[
                            x[k]
                            for k in ["rhs", "VODE_rhs", "half_l1", "Ni56", "VODE_Ni56"]
                        ],
                    ]
                )

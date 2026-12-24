"""Compare results from the progress, lean and staged experiments."""

import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(label, suite, expected):
    with (HERE / f"{label}_{suite}.csv").open() as f:
        rows = list(csv.DictReader(f))
    if len(rows) != expected:
        raise ValueError(f"{label} {suite} has {len(rows)} rows, expected {expected}")
    return rows


def report(label, suite, rows):
    good = [r for r in rows if r["half_l1"]]
    print(f"{label:10} {suite:12} {len(good):2}/{len(rows):2}", end="")
    if good:
        print(
            f"  {sum(int(r['rhs']) for r in good):6}  {sum(int(r['VODE_rhs']) for r in good):6}",
            end="",
        )
        for metric in ("half_l1", "dE", "dYe"):
            if metric in good[0]:
                print(f"  {max(abs(float(r[metric])) for r in good):10.4g}", end="")
    print()


if __name__ == "__main__":
    print("Sweeps and maximum errors over completed comparisons only")
    print(
        "Variant    Suite        Pass    Sweeps    VODE     Half L1          dE         dYe"
    )
    for name in sys.argv[1:] or ["progress", "lean", "staged"]:
        cases = read(name, "cases", 100)
        for suite in ("matrix", "short_burns", "repeated"):
            report(name, suite, [r for r in cases if r["suite"] == suite])
        if (HERE / f"{name}_grid.csv").is_file():
            report(name, "grid", read(name, "grid", 52))

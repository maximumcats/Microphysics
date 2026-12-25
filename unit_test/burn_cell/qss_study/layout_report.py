"""Compare paired burner times and validate exact storage changes."""
import csv
import filecmp
from pathlib import Path
from statistics import median
import sys

study = Path(__file__).resolve().parent
nets = ("iso7", "aprox13", "aprox19", "aprox21")


def compare(root, a, b, file):
    left, right = root / a / file, root / b / file
    if not filecmp.cmp(left, right, shallow=False) or not left.stat().st_size:
        raise ValueError(f"traces differ: {left}, {right}")


def verify(root):
    for net in nets:
        for case in ("helium", "carbon", "hot", "oxygen"):
            compare(root, "trace", "packedtrace", f"{net}/{case}/steps.txt")
        for control, variant in (("controller", "packed"), ("float", "split32")):
            compare(root, control, variant, f"{net}.csv")
            if net in ("aprox13", "aprox21"):
                for grid in ("deck", "smooth", "hot"):
                    compare(root, control, variant, f"{grid}/{net}/QSS/lanes.txt")


if len(sys.argv) == 2:
    verify(Path(sys.argv[1]))
with (study / "packed_clock.csv").open() as stream:
    rows = list(csv.DictReader(stream))
data = {(r["network"], r["case"], int(r["round"]), r["method"]): r for r in rows}
assert len(data) == len(rows) == 144
out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(["network", "case", "method", "median_change_pct", "min_change_pct", "max_change_pct"])
for net in nets:
    for case in ("helium", "carbon", "hot"):
        for method in ("packed", "split32"):
            changes = []
            for i in range(4):
                a = data[net, case, i, "compact"]
                b = data[net, case, i, method]
                assert a["rhs"] == b["rhs"]
                changes.append(100 * (float(b["median_us"]) / float(a["median_us"]) - 1))
            out.writerow([net, case, method, *(round(x, 2) for x in
                          (median(changes), min(changes), max(changes)))])

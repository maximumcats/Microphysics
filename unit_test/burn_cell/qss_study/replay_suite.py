"""Run the same candidate bank for each input deck and the pooled traces."""
import csv
from pathlib import Path
import subprocess
import sys

root = Path(sys.argv[1])
binary = Path(sys.argv[2]).resolve()
nets = ("iso7", "aprox13", "aprox19", "aprox21")
cases = ("helium", "hot", "carbon", "oxygen")
paths = [root/net/case/"steps.txt" for net in nets for case in cases]
writer = csv.writer(sys.stdout, lineterminator="\n")
for i, path in enumerate([None, *paths]):
    args = paths if path is None else [path]
    label = ("all", "all") if path is None else (path.parent.parent.name, path.parent.name)
    output = subprocess.check_output([binary, *args], text=True)
    rows = list(csv.reader(output.splitlines()))
    if i == 0:
        writer.writerow(["network", "case", *rows[0]])
    assert rows[1][0] == "control" and int(rows[1][2]) == 0
    for row in rows[1:]:
        writer.writerow([*label, *row])

"""Print self-heating CPU cost shares and paired median reductions."""

import csv
from pathlib import Path
from statistics import median

root = Path(__file__).parent
networks = ("iso7", "aprox13", "aprox19", "aprox21")
cases = ("helium", "hot", "carbon")


def read(name):
    with (root / name).open() as stream:
        rows = list(csv.DictReader(stream))
    result = {(r["network"], r["case"], int(r["round"]), r["method"]): r for r in rows}
    assert len(result) == len(rows)
    return result


def reduction(rows, network, case, base, variant):
    def time(i, method):
        return float(rows[network, case, i, method]["median_us"])

    return median(100 * (1 - time(i, variant) / time(i, base)) for i in range(4))


split = read("heat_split.csv")
compact = read("heat_compact.csv")
tables = read("heat_table_clock.csv")
print("network,case,setup_pct,flux_pct,assembly_pct,compact_saving_pct,table_saving_pct")
for network in networks:
    for case in cases:
        r = split[network, case, 0, "split"]
        values = [100 * float(r[name]) / float(r["median_us"])
                  for name in ("setup_us", "flux_us", "assembly_us")]
        values.append(reduction(compact, network, case, "control", "compact"))
        values.append(reduction(tables, network, case, "compact", "tables"))
        print(network, case, *(f"{v:.1f}" for v in values), sep=",")

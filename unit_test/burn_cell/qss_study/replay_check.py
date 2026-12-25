"""Check live promotions against tight VODE and compare trajectories to control."""
import csv
from pathlib import Path
import sys
from matrix import CASES, NETWORKS
from short_burns import TESTS

root = Path(sys.argv[1])
out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(["network", "case", "method", "count", "failed", "rhs", "worst_half_l1",
              "worst_rel_T", "max_delta_from_controller", "changed_rhs"])


def grid(path):
    data = {}
    for line in path.read_text().splitlines():
        fields = line.split()
        key = tuple(map(int,fields[:3]))
        assert key not in data and all(0 <= j < 16 for j in key)
        trace = fields[-1]
        x = list(map(float,fields[8:-1]))
        rhs = int(fields[5])
        assert fields[3] == '1' and min(x) >= 0 and abs(sum(x)-1) < 1.e-6
        if path.parent.name == 'QSS':
            assert int(fields[4]) == trace.count('S')
            assert rhs == 1 + trace.count('R') + trace.count('E')
        data[key] = (rhs, float(fields[6]), x)
    assert len(data) == 4096
    return data


def distance(a,b):
    return sum(abs(x-y) for x,y in zip(a,b,strict=True))/2


for net in NETWORKS:
    for method in sys.argv[2:]:
        with (root/method/(net+".csv")).open() as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows)==25
        cases = {}
        for r in rows:
            params = (CASES if r["suite"]=="matrix" else TESTS)[r["case"]]
            if params and not params[3]:
                continue
            cases[r["suite"],r["case"]] = r
        assert len(cases)==20
        ok = [r for r in cases.values() if r["status"]=="ok"]
        out.writerow([net,"single",method,len(cases),len(cases)-len(ok),
                      sum(int(r["rhs"]) for r in ok),
                      max(float(r["half_l1"]) for r in ok),
                      max(abs(float(r["dT"])) for r in ok),"",""])
    if net not in ("aprox13","aprox21"):
        continue
    for case in ("deck","smooth","hot"):
        ref = grid(root/"ref"/case/net/"tight/lanes.txt")
        base = grid(root/"controller"/case/net/"QSS/lanes.txt")
        for method in ("controller","float","window16"):
            data = base if method=="controller" else grid(root/method/case/net/"QSS/lanes.txt")
            out.writerow([net,case,method,len(data),0,sum(v[0] for v in data.values()),
                          max(distance(data[k][2],ref[k][2]) for k in ref),
                          max(abs(data[k][1]/ref[k][1]-1) for k in ref),
                          max(distance(data[k][2],base[k][2]) for k in ref),
                          sum(data[k][0]!=base[k][0] for k in ref)])

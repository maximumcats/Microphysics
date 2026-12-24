"""Compare self-heating builds with a repeated burner clock."""
import csv
from pathlib import Path
from statistics import median
import subprocess
import sys

from matrix import CASES, species

root = Path(sys.argv[1])
out = csv.writer(sys.stdout, lineterminator="\n")
methods = sys.argv[2:]
profile = methods in (["profile"], ["split"])
tables = "tables" in methods
columns = ["network", "case", "round", "method", "rhs", "median_us"]
if profile:
    sections = ("setup", "flux", "assembly") if methods == ["split"] else ("eos", "evaluate", "damp")
    for name in sections:
        columns.extend([name + "_calls", name + "_us"])
out.writerow(columns)
for run in range(1 if profile else 4):
    for net in ("aprox13", "aprox21", "iso7", "aprox19"):
        for case in ("helium", "hot", "carbon"):
            temp, rho, dt, heat, comp = CASES[case]
            assert heat
            args = ["./main3d.llvm.ex", "inputs_" + net, "unit_test.nsteps=1",
                    "unit_test.tfirst=0", f"unit_test.density={rho}",
                    f"unit_test.temperature={temp}", f"unit_test.tmax={dt}",
                    "integrator.call_eos_in_rhs=1", "integrator.burner_verbose=0"]
            args.extend(f"unit_test.X{i}={comp.get(s, 0)}"
                        for i, s in enumerate(species(net), 1))
            calls = set()
            for method in (methods[::-1] if run % 2 else methods):
                options = ["network.use_tables=1"] if method == "tables" else []
                log = subprocess.check_output(args + options, cwd=root/net/method, text=True)
                trials = [s.split() for s in log.splitlines() if s.startswith("trial ")]
                assert len(trials) == 51
                if tables:
                    calls.clear()
                calls.update(t[2] for t in trials)
                assert len(calls) == 1
                us = [1.e6 * float(t[3]) / float(t[4]) for t in trials[1:]]
                row = [net, case, run, method, trials[0][2], median(us)]
                if profile:
                    for i in range(3):
                        group = [s.split() for s in log.splitlines()
                                 if s.startswith(f"section {i} ")]
                        assert len(group) == 51 and len({s[2] for s in group}) == 1
                        row.extend([group[0][2], median(int(s[3]) for s in group[1:]) / 1000])
                out.writerow(row)
                sys.stdout.flush()

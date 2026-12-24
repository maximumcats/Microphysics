"""Compare the staged variant with tight VODE. See progress.md for build instructions."""

import csv
import statistics
import subprocess
import sys
from pathlib import Path

from matrix import species

root = Path(sys.argv[1])
helium = "--helium" in sys.argv[2:]
methods = [a for a in sys.argv[2:] if a != "--helium"]
networks = ("aprox13", "iso7") if helium else ("aprox13", "aprox19", "aprox21", "iso7")
times = (1.0e-5, 5.0e-5, 0.01) if helium else (0.01, 1.0)
composition = {"He4": 1.0} if helium else {"C12": 0.5, "O16": 0.5}
out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(
    ["network", "seconds", "method", "rhs", "cpu_seconds", "min_cpu", "max_cpu"]
)
for net in networks:
    for t in times:
        for method in methods or ("VODE", "staged"):
            args = [
                "./main3d.llvm.ex",
                "inputs_" + net,
                "unit_test.nsteps=1",
                "unit_test.tfirst=0",
                "unit_test.density=1e6" if helium else "unit_test.density=1e7",
                "unit_test.temperature=3e9" if helium else "unit_test.temperature=5e9",
                f"unit_test.tmax={t}",
                f"integrator.call_eos_in_rhs={int(helium)}",
                "integrator.burner_verbose=0",
                "amrex.fpe_trap_zero=1",
                "amrex.fpe_trap_invalid=1",
                "amrex.fpe_trap_overflow=1",
            ]
            args += [
                f"unit_test.X{i}={composition.get(s, 0)}"
                for i, s in enumerate(species(net), 1)
            ]
            if net == "iso7":
                args = [a for a in args if not a.startswith("amrex.fpe_trap_")]
            if method == "VODE":
                args += [
                    "integrator.ode_max_steps=100000",
                    "integrator.rtol_spec=1e-8",
                    "integrator.atol_spec=1e-12",
                    "integrator.rtol_enuc=1e-8",
                ]
            else:
                args.append("integrator.ode_max_steps=3000")
            log = subprocess.check_output(args, cwd=root / net / method, text=True)
            trials = [s.split() for s in log.splitlines() if s.startswith("trial ")]
            assert len(trials) == 4 and len({s[2] for s in trials}) == 1, log[-400:]
            cpu = [float(s[3]) / float(s[4]) for s in trials[1:]]
            out.writerow(
                [
                    net,
                    t,
                    method,
                    trials[0][2],
                    statistics.median(cpu),
                    min(cpu),
                    max(cpu),
                ]
            )
            sys.stdout.flush()

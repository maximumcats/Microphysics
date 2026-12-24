"""Compare the staged variant with tight VODE. See progress.md for build instructions."""

import csv
import statistics
import subprocess
import sys
from pathlib import Path

from matrix import species

root = Path(sys.argv[1])
helium = "--helium" in sys.argv[2:]
steps = 100 if "--repeated" in sys.argv[2:] else 1
methods = [a for a in sys.argv[2:] if a not in ("--helium", "--repeated")]
networks = ("aprox13", "iso7") if helium else ("aprox13", "aprox19", "aprox21", "iso7")
times = (1.0e-6, 1.0e-5, 5.0e-5, 0.01) if helium else (0.01, 1.0)
if steps > 1:
    times = (1.0e-4,)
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
                f"unit_test.nsteps={steps}",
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
            if method == "native":
                # Retain the input deck tolerances and Jacobian.
                args += ["integrator.ode_max_steps=100000", "amrex.signal_handling=0"]
            elif method == "VODE":
                args += [
                    "integrator.ode_max_steps=100000",
                    "integrator.rtol_spec=1e-8",
                    "integrator.atol_spec=1e-12",
                    "integrator.rtol_enuc=1e-8",
                ]
            else:
                args.append("integrator.ode_max_steps=3000")
            if steps > 1:
                args.append("amrex.signal_handling=0")
            try:
                log = subprocess.check_output(
                    args, cwd=root / net / method, text=True, stderr=subprocess.STDOUT
                )
            except subprocess.CalledProcessError as exc:
                if "integration failed" not in exc.stdout or not (
                    method == "native" or steps > 1
                ):
                    raise
                print(net, t, method, exc.stdout[-400:], file=sys.stderr)
                out.writerow([net, t, method, "failed", "", "", ""])
                continue
            trials = [s.split() for s in log.splitlines() if s.startswith("trial ")]
            assert len(trials) == 4 * steps, log[-400:]
            # Each group of four starts from the same incoming burn state.
            # Sum matching trial indices across steps before taking the median.
            calls = 0
            cpu = [0.0] * 3
            for i in range(0, len(trials), 4):
                group = trials[i : i + 4]
                assert len({s[2] for s in group}) == 1
                calls += int(group[0][2])
                for k, s in enumerate(group[1:]):
                    cpu[k] += float(s[3]) / float(s[4])
            out.writerow(
                [
                    net,
                    t,
                    method,
                    calls,
                    statistics.median(cpu),
                    min(cpu),
                    max(cpu),
                ]
            )
            sys.stdout.flush()

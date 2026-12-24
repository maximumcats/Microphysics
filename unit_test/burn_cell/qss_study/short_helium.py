"""Compare explicit updates on short, self-heating helium burns."""

import csv
import re
import subprocess
import sys
from pathlib import Path

from matrix import species

net, vode, bounded, doubled, *extra = sys.argv[1:]
methods = [("VODE", vode), ("bounded", bounded), ("doubled", doubled)]
for spec in extra:
    label, directory = spec.split("=", 1)
    methods.append((label, directory))
out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(["network", "seconds", "method", "calls", "energy", "dE", "half_l1"])
names = species(net)


def burn(directory, method, end):
    args = [
        "./main3d.llvm.ex",
        "inputs_" + net,
        "unit_test.nsteps=1",
        "unit_test.tfirst=0",
        "integrator.burner_verbose=1",
        "integrator.call_eos_in_rhs=1",
        "unit_test.temperature=3e9",
        "unit_test.density=1e6",
        f"unit_test.tmax={end}",
        "amrex.signal_handling=0",
    ]
    args += [f"unit_test.X{i}={int(name == 'He4')}" for i, name in enumerate(names, 1)]
    if method == "VODE":
        args += [
            "integrator.atol_spec=1e-16",
            "integrator.rtol_spec=1e-10",
            "integrator.rtol_enuc=1e-10",
            "integrator.ode_max_steps=100000",
        ]
    else:
        args += [
            "integrator.ode_max_steps=3000",
            "amrex.fpe_trap_zero=1",
            "amrex.fpe_trap_invalid=1",
            "amrex.fpe_trap_overflow=1",
        ]
    log = subprocess.check_output(args, cwd=Path(directory), text=True)
    final = log.partition("new mass fractions:")[2].partition(
        "species creation rates:"
    )[0]
    x = {
        k: float(v)
        for k, v in re.findall(r"^(\w+) +(\S+)", final, re.MULTILINE)
        if k in names
    }
    assert (
        set(x) == set(names)
        and min(x.values()) >= 0
        and abs(sum(x.values()) - 1) < 1.0e-6
    )
    return (
        int(re.search(r"number of f evaluations: +(\d+)", log)[1]),
        float(re.search(r"- added e = +(\S+)", log)[1]),
        x,
    )


for t in (2.0e-6, 5.0e-6, 1.0e-5, 2.0e-5, 5.0e-5):
    for method, folder in methods:
        calls, e, x = burn(folder, method, t)
        if method == "VODE":
            ref_e, ref_x = e, x
        out.writerow(
            [
                net,
                t,
                method,
                calls,
                e,
                e / ref_e - 1,
                sum(abs(x[n] - ref_x[n]) for n in names) / 2,
            ]
        )
        sys.stdout.flush()

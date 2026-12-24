"""Refine the short CNO and helium energy comparisons independently."""

import csv
import re
import subprocess
import sys
from pathlib import Path

from matrix import species
from short_burns import TESTS

root = Path(sys.argv[1])
out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(
    [
        "network",
        "method",
        "atol_spec",
        "rtol",
        "subdivisions",
        "rhs",
        "energy",
        "temperature",
    ]
)
for net in ("iso7", "CNO_He_burn"):
    if net == "iso7":
        temperature, density, end, _, x = TESTS["helium_step10"]
        deck = "iso7"
        abundances = [x.get(s, 0) for s in species(net)]
    else:
        temperature, density, end = 2.0e8, 1.0e5, 1.0e-9
        deck = "subch_simple"
        abundances = [0.7, 0.28, 0.02, 0, 0, 0]
    for method, atol, rtol, subdivisions in [
        ("VODE", 1e-12, 1e-8, 1),
        ("VODE", 1e-16, 1e-10, 1),
        ("VODE", 1e-16, 1e-10, 16),
        ("VODE", 1e-19, 1e-11, 64),
        *(("QSS", "", "", n) for n in (1, 4, 16, 64)),
    ]:
        args = [
            "./main3d.llvm.ex",
            "inputs_" + deck,
            "unit_test.nsteps=1",
            "integrator.burner_verbose=1",
            f"unit_test.tmax={end}",
            f"unit_test.temperature={temperature}",
            f"unit_test.density={density}",
            "integrator.ode_max_steps=100000",
            "amrex.signal_handling=0",
        ]
        if net == "iso7":
            args += ["unit_test.tfirst=0", "integrator.call_eos_in_rhs=1"]
        args += [f"unit_test.X{i}={v}" for i, v in enumerate(abundances, 1)]
        if subdivisions > 1:
            args.append(f"integrator.ode_max_dt={end / subdivisions}")
        if method == "VODE":
            args += [
                f"integrator.atol_spec={atol}",
                f"integrator.rtol_spec={rtol}",
                f"integrator.rtol_enuc={rtol}",
            ]
        proc = subprocess.run(
            args, cwd=root / net / method, text=True, capture_output=True, check=False
        )
        if proc.returncode:
            out.writerow([net, method, atol, rtol, subdivisions, "failed", "", ""])
            continue
        log = proc.stdout
        out.writerow(
            [
                net,
                method,
                atol,
                rtol,
                subdivisions,
                *[
                    re.search(pattern, log)[1]
                    for pattern in (
                        r"number of f evaluations: +(\d+)",
                        r"- added e = +(\S+)",
                        r"- final T = +(\S+)",
                    )
                ],
            ]
        )
        sys.stdout.flush()

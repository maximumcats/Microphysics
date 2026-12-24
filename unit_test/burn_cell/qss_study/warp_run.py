"""Run instrumented serial test_react builds in separate scratch directories."""

import subprocess
import sys
from pathlib import Path

root, network, method = sys.argv[1:4]
assert sys.argv[4:] in ([], ["--tables"])
root = Path(root).resolve()
solver = "QSS" if method == "QSS" else "VODE"
source = root / "src/unit_test" / f"{network}_{solver}"
for case, bounds in [
    ("deck", None),
    ("smooth", (9.0e6, 1.1e7, 2.9e9, 3.1e9)),
    ("hot", (1.0e6, 1.0e8, 4.5e9, 5.5e9)),
]:
    work = root / case / network / method
    work.mkdir(parents=True, exist_ok=True)
    table = work / "helm_table.dat"
    if not table.exists():
        table.symlink_to(source / "helm_table.dat")
    args = [
        source / "main3d.llvm.ex",
        source / ("inputs_" + network),
        "integrator.use_burn_retry=0",
        "integrator.call_eos_in_rhs=1",
        "integrator.use_jacobian_caching=0",
        "amrex.signal_handling=0",
    ]
    if "--tables" in sys.argv[4:]:
        args.append("network.use_tables=1")
    if bounds:
        args += [
            f"unit_test.{k}={v}"
            for k, v in zip(["dens_min", "dens_max", "temp_min", "temp_max"], bounds)
        ]
        args += ["unit_test.tmax=1.e-5"]
    if method == "tight":
        args += [
            "integrator.rtol_spec=1e-8",
            "integrator.atol_spec=1e-12",
            "integrator.rtol_enuc=1e-8",
            "integrator.jacobian=2",
        ]
    with (work / "run.log").open("w") as out:
        subprocess.run(args, cwd=work, stdout=out, stderr=subprocess.STDOUT, check=True)

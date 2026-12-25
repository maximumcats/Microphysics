"""Collect four self-heating traces per serial burn_cell build."""
from pathlib import Path
import subprocess
import sys
from matrix import CASES, species

root = Path(sys.argv[1]).resolve()
net = sys.argv[2]
source = root / net / "QSS"
for case in ("helium", "hot", "carbon", "oxygen"):
    temp, rho, dt, heat, comp = CASES[case]
    assert heat
    work = root / net / case
    work.mkdir(exist_ok=True)
    table = work / "helm_table.dat"
    if not table.exists():
        table.symlink_to(source / table.name)
    args = [source/"main3d.llvm.ex", source/("inputs_"+net), "unit_test.nsteps=1",
            "unit_test.tfirst=0", f"unit_test.density={rho}", f"unit_test.temperature={temp}",
            f"unit_test.tmax={dt}", "integrator.call_eos_in_rhs=1",
            "integrator.burner_verbose=1", "integrator.ode_max_steps=3000"]
    args.extend(f"unit_test.X{i}={comp.get(s, 0)}" for i, s in enumerate(species(net), 1))
    with (work/"log").open("w") as out:
        subprocess.run(args, cwd=work, stdout=out, stderr=subprocess.STDOUT, check=True)

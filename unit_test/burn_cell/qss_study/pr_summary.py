"""Run production burn_cell against frozen VODE endpoints, or render a saved run."""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import statistics
import subprocess

import matrix
import repeated
import short_burns

HERE = Path(__file__).resolve().parent
SUITES = {"matrix": (matrix.CASES, 1), "short_burns": (short_burns.TESTS, 1),
          "repeated": (repeated.CASES, 100)}


def run(directory, network, case, config, steps, executable):
    names = matrix.species(network)
    args = [f"./{executable}", "inputs_" + network, "unit_test.tfirst=0",
            f"unit_test.nsteps={steps}", "integrator.burner_verbose=1",
            "integrator.call_eos_in_rhs=1", "integrator.ode_max_steps=3000",
            "amrex.fpe_trap_invalid=1", "amrex.fpe_trap_zero=1", "amrex.fpe_trap_overflow=1"]
    if config:
        temp, rho, end, heat, x = config
        args += [f"unit_test.temperature={temp}", f"unit_test.density={rho}",
                 f"unit_test.tmax={end}", f"integrator.call_eos_in_rhs={int(heat)}"]
        args += [f"unit_test.X{i}={x.get(name, 0.)}" for i, name in enumerate(names, 1)]
    out = subprocess.check_output(args, cwd=directory, text=True, timeout=120)
    final = out.split("new mass fractions:")[-1].split("species creation rates:")[0]
    abundances = {k: float(v) for k, v in re.findall(r"^(\w+) +(\S+)", final, re.M) if k in names}
    calls = re.findall(r"number of f evaluations: +(\d+)", out)
    if (len(calls) != steps or set(abundances) != set(names) or min(abundances.values()) < 0
            or not math.isclose(sum(abundances.values()), 1., abs_tol=1.e-8)):
        raise ValueError((network, case, steps, abundances, len(calls)))
    return dict(network=network, case=case, status="ok", calls=sum(map(int, calls)), X=abundances,
                T=float(re.search(r"final T = +(\S+)", out)[1]),
                energy=float(re.search(r"added e = +(\S+)", out)[1]))


def collect(builds, executable):
    for suite, (configs, steps) in SUITES.items():
        records = map(json.loads, (HERE / f"{suite}.jsonl").read_text().splitlines())
        refs = {(r["network"], r["case"]): r for r in records
                if r.get("variant", r["method"]) in ("VODE", "reference")}
        for net in matrix.NETWORKS:
            for case, config in configs.items():
                trial = run(builds / net / "QSS", net, case, config, steps, executable)
                score = matrix.compare(refs[net, case], trial)
                yield dict(network=net, suite=suite, case=case, rhs_calls=trial["calls"],
                           half_l1=score["tv"], relative_energy_error=score["dE"], delta_ye=score["dYe"])


def render(rows):
    expected = {(n, s, c) for n in matrix.NETWORKS for s, (cases, _) in SUITES.items() for c in cases}
    keys = {(r["network"], r["suite"], r["case"]) for r in rows}
    if keys != expected or len(rows) != len(expected):
        raise ValueError("Missing, duplicate or unexpected benchmark cases")
    for r in rows:
        if int(r["rhs_calls"]) <= 0 or not all(math.isfinite(float(r[k])) for k in
                                               ("half_l1", "relative_energy_error", "delta_ye")):
            raise ValueError(r)
    print("| Network | Short RHS | Matrix RHS | 100-call RHS | Max half L1 | Max energy error | Max ΔYe |")
    print("|---|---:|---:|---:|---:|---:|---:|")
    for net in matrix.NETWORKS:
        group = [r for r in rows if r["network"] == net]
        work = [statistics.median(int(r["rhs_calls"]) for r in group if r["suite"] == suite)
                for suite in ("short_burns", "matrix", "repeated")]
        tv, energy, ye = [max(abs(float(r[key])) for r in group)
                          for key in ("half_l1", "relative_energy_error", "delta_ye")]
        print(f"| {net} | {work[0]:,} | {work[1]:,} | {work[2]:,} | {tv:.2%} | {energy:.2%} | {ye:.2g} |")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--builds", type=Path, help="rerun from ROOT/NETWORK/QSS and write CSV")
    parser.add_argument("--executable", default="main3d.llvm.ex")
    args = parser.parse_args()
    if args.builds:
        data = list(collect(args.builds, args.executable))
        render(data)
        with args.csv.open("w") as stream:
            writer = csv.DictWriter(stream, fieldnames=data[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)
    else:
        with args.csv.open() as stream:
            render(list(csv.DictReader(stream)))

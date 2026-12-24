"""Cross-network single-zone checks using identical controls in every case."""
from pathlib import Path
import csv
import json
import math
import re
import subprocess
import tempfile

import study

NETWORKS = ("aprox13", "aprox19", "aprox21", "iso7")
CO = {"C12": .5, "O16": .5}
HE = {"He4": 1.}
CASES = {
    # T (K), rho (g/cm^3), duration (s), evolve T, initial composition
    "mott": (5.e9, 1.e7, .01, False, CO),
    "relax": (5.e9, 1.e7, 1., False, CO),
    "helium": (3.e9, 1.e6, .01, True, HE),
    "carbon": (2.e9, 1.e7, .01, True, CO),
    "hot": (5.e9, 1.e7, 1.e-4, True, CO),
    "oxygen": (3.e9, 1.e7, .001, True, {"O16": 1.}),
    "helium_fixed": (3.e9, 1.e6, .01, False, HE),
    "deck": None,
    "mixed": (2.75e9, 3.e6, .001, True, {"C12": .3, "O16": .45, "He4": .25}),
    "cool": (4.75e9, 3.e7, .01, False, {"C12": .3, "O16": .7}),
    "warm": (5.25e9, 5.e6, .01, False, {"C12": .7, "O16": .3}),
}


def species(network):
    lines = (study.ROOT / "networks" / network / f"{network}.net").read_text().splitlines()
    return [line.split()[1] for line in lines if line.strip()
            and not line.lstrip().startswith(("#", "__"))]


def sampling(out):
    direct, ordinary, wide, reused = map(int, re.search(r"^sampling (.+)", out, re.M)[1].split())
    return dict(direct=direct, ordinary=ordinary, wide=wide, reused=reused)


def run(work, network, method, case, analytic=False, quick=True, timed=False, reference=True,
        cases=CASES, steps=1):
    names = species(network)
    deck = "inputs_" + network
    args = ["./main3d.llvm.ex", deck, f"unit_test.nsteps={steps}", "unit_test.tfirst=0",
            "integrator.burner_verbose=1", "integrator.call_eos_in_rhs=1",
            "amrex.signal_handling=0", "integrator.ode_max_steps=3000"]
    if cases[case]:
        temp, rho, duration, heat, initial = cases[case]
        assert set(initial).issubset(names)
        args += [f"unit_test.temperature={temp}", f"unit_test.density={rho}",
                 f"unit_test.tmax={duration}", f"integrator.call_eos_in_rhs={int(heat)}"]
        args += [f"unit_test.X{i}={initial.get(name, 0.)}" for i, name in enumerate(names, 1)]
    if method == "VODE":
        if analytic:
            args.append("integrator.jacobian=1")
        if reference:
            args += ["integrator.ode_max_steps=100000", "integrator.rtol_spec=1e-8",
                     "integrator.atol_spec=1e-12", "integrator.rtol_enuc=1e-8"]
    else:
        args += [f"study.quick={int(quick)}", "integrator.atol_spec=1e-6", "study.enabled=1", "study.budget=1.4",
                 "study.subdivisions=2", f"study.feedback={int(method == 'feedback')}",
                 "integrator.num_timestep_iters=60", "integrator.dt_max_change_factor=1.5"]
    directory = work / network / ("VODE" if method == "VODE" else "QSS")
    row = dict(network=network, method=method, case=case)
    if method == "VODE":
        row["jacobian"] = "analytic" if analytic else "numerical"
    try:
        result = subprocess.run(args, cwd=directory, text=True, capture_output=True, timeout=90)
    except subprocess.TimeoutExpired:
        return dict(row, status="timeout")
    out = result.stdout
    label = method + ("-analytic" if analytic else "")
    (work / network / f"{case}-{label}.log").write_text(out + result.stderr)
    stats = re.search(r"^stats (.+)", out, re.M)
    if steps > 1:
        if result.returncode:
            raise RuntimeError(f"Repeated burn failed for {row}")
        series = (directory / "state_over_time.txt").read_text().splitlines()[2:]
        if len(series) != steps or not math.isclose(float(series[-1].split()[0]), cases[case][2]):
            raise ValueError(f"Incomplete trajectory for {row}")
        if method == "feedback":
            records = re.findall(r"^stats (.+)", out, re.M)
            if len(records) != steps:
                raise ValueError(f"Missing step diagnostics for {row}")
            calls = [int(record.split()[2]) for record in records]
            row.update(reached=sum(float(record.split()[0]) for record in records),
                       calls=sum(calls), two_call=calls.count(2))
    elif stats:
        end, outer_steps, calls, attempts, micro, drift, projected, low, high = map(float, stats[1].split())
        row.update(reached=end, steps=int(outer_steps), calls=int(calls), projected=int(projected),
                   micro=int(micro), drift=drift, h_min=low, h_max=high)
        if method == "feedback":
            row.update(sampling(out))
            row["saved_rhs"] = int(re.search(r"^saved_rhs (.+)", out, re.M)[1])
    if result.returncode:
        return dict(row, status="limit" if row.get("steps", 0) >= 3000 else "failed")

    def read(label):
        return float(re.search("^ *" + re.escape(label) + r" +(\S+)", out, re.M)[1])

    if timed:
        times = re.findall(r"^burn_ns (\d+)", out, re.M)
        if len(times) != steps:
            raise ValueError(f"Missing timer output for {row}")
        row["ns"] = sum(map(int, times))
    final = out.split("new mass fractions:")[-1].split("species creation rates:")[0]
    x = dict((n, float(v)) for n, v in re.findall(r"^(\w+) +(\S+)", final, re.M) if n in names)
    if set(x) != set(names) or (method != "VODE" and not stats):
        raise ValueError(f"Missing diagnostics in {row}")
    if method != "VODE" and not math.isclose(row["reached"], read("Maximum Time (s):"), rel_tol=1.e-8):
        return dict(row, status="incomplete")
    if method == "VODE" and steps > 1:
        evaluations = re.findall(r"number of f evaluations: +([0-9]+)", out)
        if len(evaluations) != steps:
            raise ValueError("Missing VODE evaluations")
        row.update(calls=sum(map(int, evaluations)))
    elif method == "VODE":
        row.update(steps=int(read("number of steps taken:")), calls=int(read("number of f evaluations:")))
    row.update(T=read("- final T ="), energy=read("- added e ="), X=x)
    valid = (all(math.isfinite(v) and v >= 0 for v in x.values())
             and math.isfinite(row["energy"]) and math.isfinite(row["T"]) and row["T"] > 0
             and abs(sum(x.values()) - 1.) < 1.e-6)
    return dict(row, status="ok" if valid else "invalid")


def compare(ref, trial):
    """Score a completed trial over all species including light particles."""
    report = {k: trial.get(k) for k in ("network", "case", "method", "status", "reached",
                                       "steps", "micro", "calls", "projected", "drift",
                                       "direct", "ordinary", "wide", "reused", "saved_rhs")}
    report.update(reference=ref["status"], jacobian=ref.get("jacobian"),
                  ref_calls=ref.get("calls"), tv=None, dNi=None, dYe=None, dT=None, dE=None)
    if ref["status"] != "ok" or trial["status"] != "ok":
        return report
    network = trial["network"]
    names = species(network)
    props = (study.ROOT / "networks" / network / f"{network}.net").read_text()
    za = {col[1]: float(col[3]) / float(col[2]) for line in props.splitlines()
          if len(col := line.split()) >= 4 and col[1] in names and not col[0].startswith("#")}
    dx = {n: trial["X"][n] - ref["X"][n] for n in names}
    report.update(tv=sum(abs(v) for v in dx.values()) / 2, dNi=dx["Ni56"],
                  dYe=sum(za[n] * dx[n] for n in names), dT=trial["T"] / ref["T"] - 1,
                  dE=(trial["energy"] - ref["energy"]) / max(abs(ref["energy"]), 1.))
    return report


def summarize(rows, directory):
    by_key = {(r["network"], r["case"], r["method"]): r for r in rows}
    if len(by_key) != len(rows):
        raise ValueError("duplicate network/case/method")
    comparisons = []
    for network in NETWORKS:
        for case in CASES:
            ref = by_key[network, case, "VODE"]
            for method in ("paired", "feedback"):
                trial = by_key[network, case, method]
                comparisons.append(compare(ref, trial))
    with (directory / "matrix.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(comparisons[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(comparisons)
    for network in NETWORKS:
        for method in ("paired", "feedback"):
            subset = [c for c in comparisons if c["network"] == network and c["method"] == method]
            valid = [c for c in subset if c["tv"] is not None]
            print(network, method, f"{len(valid)}/{len(subset)} comparable",
                  "RHS calls", sum(c["calls"] for c in valid))
            for key in ("tv", "dNi", "dYe", "dT", "dE"):
                if valid:
                    worst = max(valid, key=lambda c: abs(c[key]))
                    print(f"  {key:5} {worst[key]:10.5g}  {worst['case']}")
            for row in subset:
                if row["tv"] is None:
                    print("  incomplete", row["case"], row["status"], row["reference"])
    return comparisons


def experiment():
    work = Path(tempfile.mkdtemp(prefix="qss-matrix-"))
    print(f"Builds, logs and results in {work}", flush=True)
    rows = []
    with (work / "matrix.jsonl").open("w") as output:
        for network in NETWORKS:
            (work / network).mkdir()
            for method in ("VODE", "QSS"):
                study.build(work / network, method, network)
            for case in CASES:
                for method in ("VODE", "paired", "feedback"):
                    row = run(work, network, method, case)
                    if method == "VODE" and row["status"] != "ok":
                        first = row["status"]
                        row = run(work, network, method, case, analytic=True)
                        row["numerical_status"] = first
                    print(network, case, method, row["status"], flush=True)
                    rows.append(row)
                    output.write(json.dumps(row) + "\n")
                    output.flush()
    summarize(rows, work)


if __name__ == "__main__":
    experiment()

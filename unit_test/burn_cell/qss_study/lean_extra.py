import sys
import subprocess
import re
from pathlib import Path

w = Path(sys.argv[1])
decks = dict(
    ignition_simple="ignition",
    triple_alpha_plus_cago="triple",
    powerlaw="ignition",
    general_null="aprox13",
)


def run(n, m, case):
    d = w / n / m
    args = [
        "./main3d.llvm.ex",
        "inputs_" + decks.get(n, n),
        "integrator.burner_verbose=1",
        "unit_test.nsteps=1",
        "amrex.signal_handling=0",
        "integrator.ode_max_steps=3000",
    ]
    if m == "VODE":
        args += [
            "integrator.ode_max_steps=100000",
            "integrator.rtol_spec=1e-8",
            "integrator.atol_spec=1e-12",
            "integrator.rtol_enuc=1e-8",
        ]
    if n == "ignition_simple" and m == "VODE":
        args += ["integrator.jacobian=1"]
    if n == "powerlaw":
        args += [
            "network.T_burn_ref=1e9",
            "network.rho_burn_ref=1e9",
            "network.specific_q_burn=1e17",
            "network.f_act=0",
            "unit_test.X1=0.8",
            "unit_test.X3=0.2",
        ]
    if n == "CNO_He_burn":
        args += [
            "unit_test.temperature=2.e8",
            "unit_test.density=1.e5",
            "unit_test.tmax=1.",
            "unit_test.X1=0.70",
            "unit_test.X2=0.28",
            "unit_test.X3=0.02",
            "unit_test.X4=0",
            "unit_test.X5=0",
            "unit_test.X6=0",
        ]
    if case == "fixed":
        args += ["integrator.call_eos_in_rhs=0"]
    if case == "short":
        args += ["unit_test.tmax=1e-9"]
    if case == "zero":
        args += [
            "unit_test.skip_initial_normalization=1",
            "amrex.fpe_trap_zero=1",
            "amrex.fpe_trap_invalid=1",
            "unit_test.tmax=1e-9",
        ]
    if case == "repeated":
        args += ["unit_test.nsteps=100"]
    proc = subprocess.run(args, cwd=d, text=True, capture_output=True, timeout=90)
    out = proc.stdout
    if proc.returncode:
        print(n, case, m, out[-500:], file=sys.stderr)
    if proc.returncode:
        return dict(status="failed")

    def field(k):
        return float(re.search("^ *" + re.escape(k) + r" +(\S+)", out, re.M)[1])

    final = out.split("new mass fractions:")[-1].split("species creation rates:")[0]
    x = {k: float(v) for k, v in re.findall(r"^(\w+) +(\S+)", final, re.M)}
    return dict(
        status="ok",
        X=x,
        T=field("- final T ="),
        energy=field("- added e ="),
        calls=sum(
            int(v) for v in re.findall("number of f evaluations: +([0-9]+)", out)
        ),
    )


decks.update({"CNO_He_burn": "subch_simple", "he-burn/he-burn-19am": "subch_simple"})
for n in sys.argv[2:]:
    for c in ("native", "fixed", "short", "repeated", "zero"):
        q = run(n, "QSS", c)
        if n == "general_null" or c == "zero":
            print(n, c, q.get("calls"), q.get("energy"), flush=True)
            continue
        v = run(n, "VODE", c)
        if "failed" in (v["status"], q["status"]):
            print(n, c, "QSS", q["status"], "VODE", v["status"], flush=True)
            continue
        tv = sum(abs(q["X"][k] - x) for k, x in v["X"].items()) / 2
        print(
            n,
            c,
            q["calls"],
            v["calls"],
            *[
                f"{z:.4g}"
                for z in (
                    tv,
                    q["T"] / v["T"] - 1,
                    (q["energy"] - v["energy"]) / max(abs(v["energy"]), 1),
                )
            ],
            flush=True,
        )

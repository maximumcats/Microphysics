"""CPU-only QSS experiments in fresh burn_cell builds. Run from any directory."""
import csv
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
CELL = HERE.parent
ROOT = CELL.parents[1]
SPECIES = "He4 C12 O16 Ne20 Mg24 Si28 S32 Ar36 Ca40 Ti44 Cr48 Fe52 Ni56".split()


def instrument(directory):
    """Reuse the existing QSS driver and initialization in an isolated source copy."""
    source = (ROOT / "integration/QSS/actual_integrator.H").read_text()
    # Let the predictor consume a split RHS already evaluated at the
    # same state. Keep the stock predictor arithmetic in one place.
    pos = source.index("bool predictor (")
    end = source.index("    // Compute the predictor state.", pos)
    predictor = source[pos:end].replace("BurnT& state)", "BurnT& state, bool cached = false)")
    predictor = predictor.replace("    evaluate_rhs(", "    if (!cached) evaluate_rhs(")
    source = source[:pos] + predictor + source[end:]
    start = source.index("        // Calculate the quasi")
    end = source.index("        // If we didn", start)
    source = source[:start] + '''
        if (study) {
#include "advance.H"
            if (timestep_iter == integrator_rp::num_timestep_iters) {
                state.success = false;
                break;
            }
            t += dt_sub;
            ++num_timesteps;
            state.time = t;
            state.n_step = num_timesteps;
            continue;
        }
''' + source[start:]
    source = source.replace("    initialize_state(state);", """
    initialize_state(state);
    amrex::ParmParse params("study");
    bool study = false;
    params.query("enabled", study);
    amrex::Real budget{}, peak_drift{}, min_spacing = dt, max_spacing = 0;
    bool feedback = false, quick = false;
    params.query("quick", quick);
    int saved_rhs = 0;
    int subdivisions = 1;
    int direct_steps = 0, ordinary_steps = 0, wide_steps = 0, reused_steps = 0;
    int attempts = 0, micro_steps = 0, projected = 0;
    constexpr amrex::Real change_limit = 0.20, cutoff = 1.e-11;
    constexpr amrex::Real pc_limit = 0.15, direct_limit = 0.03;
    if (study) {
        params.query("feedback", feedback);
        params.get("budget", budget);
        params.get("subdivisions", subdivisions);
        AMREX_ALWAYS_ASSERT(subdivisions == 1 || subdivisions == 2);
        AMREX_ALWAYS_ASSERT(budget > 0 && std::isfinite(budget));
    }
    study_calls = 0;""")
    # Count every RHS, even calls on temporary states discarded by retries.
    source = source.replace("state.n_rhs += 1;", "++study_calls; ++state.n_rhs;")
    pos = source.index("    // Subtract off the initial energy")
    source = source[:pos] + '''
    state.n_rhs = study_calls;
    std::cout << "saved_rhs " << saved_rhs << std::endl;
    std::cout << "sampling " << direct_steps << " " << ordinary_steps << " "
              << wide_steps << " " << reused_steps << std::endl;
    std::cout << "stats " << t << " " << num_timesteps << " " << study_calls
              << " " << attempts << " " << micro_steps << " " << peak_drift
              << " " << projected << " " << (projected ? min_spacing : 0)
              << " " << max_spacing << std::endl;
''' + source[pos:]
    (directory / "study.H").write_text(
        '#include <AMReX_ParmParse.H>\nstatic int study_calls;\n' + source)
    shutil.copy(HERE / "advance.H", directory)
    main = directory / "main.cpp"
    main.write_text(main.read_text().replace("#include <burn_cell.H>",
                                             '#include "study.H"\n#include <burn_cell.H>'))


def add_timer(directory):
    path = directory / "burn_cell.H"
    source = (CELL / "burn_cell.H").read_text()
    call = "        burner(burn_state, dt);"
    assert source.count(call) == 1
    path.write_text("#include <chrono>\n" + source.replace(call, """
        auto begin_burn = std::chrono::steady_clock::now();
        burner(burn_state, dt);
        auto elapsed = std::chrono::steady_clock::now() - begin_burn;
        std::cout << "burn_ns " << std::chrono::duration_cast<std::chrono::nanoseconds>(elapsed).count()
                  << std::endl;
"""))


def build(work, method, network="aprox13"):
    directory = work / method
    directory.mkdir()
    for name in ("GNUmakefile", "Make.package", "main.cpp", "burn_cell.H",
                 "inputs_aprox13_mott", "inputs_" + network, "_parameters"):
        shutil.copy(CELL / name, directory)
    shutil.copy(CELL.parent / "_parameters", work)
    if method == "QSS":
        instrument(directory)
    add_timer(directory)
    with (directory / "build.log").open("w") as log:
        subprocess.run([shutil.which("gmake") or "make", "-j4", "COMP=llvm",
                        f"MICROPHYSICS_HOME={ROOT}", f"NETWORK_DIR={network}",
                        f"INTEGRATOR_DIR={method}"],
                       cwd=directory, stdout=log, stderr=subprocess.STDOUT, check=True)
    return directory


# Dimensionless maximum nominal turnover per QSS stage.
CONFIGS = {"VODE": None, "QSS": None, "adaptive": 1.4, "paired": 1.4, "fine": 1.0, "coarse": 2.0}
CASES = [(5e9, 1e7, t) for t in (1e-6, 1e-4, 1e-3, .01, .1, 1, 100)]
CASES += [(temp, rho, t) for temp, rho in ((4.5e9, 1e7), (5e9, 1e8), (5.5e9, 1e7))
          for t in (.01, 1)]


# Reserve these combinations of T, density and initial C/O split for validation.
HOLDOUT = [(temp, rho, t, carbon)
           for temp, rho, carbon in ((4.75e9, 3e7, .3), (5.25e9, 5e6, .7))
           for t in (1.e-4, .01, .1, 1.)]
FIELDS = ["method", "T", "rho", "t", "exit", "steps", "calls", "attempts", "micro_steps",
          "peak_drift", "energy", *SPECIES, "reached", "carbon", "projected", "h_min", "h_max"]


def arguments(name, temp, rho, t, carbon):
    args = ["./main3d.llvm.ex", "inputs_aprox13_mott", f"unit_test.tmax={t}",
            f"unit_test.temperature={temp}", f"unit_test.density={rho}",
            "amrex.signal_handling=0"]
    args += [f"unit_test.X2={carbon}", f"unit_test.X3={1-carbon}"]
    if CONFIGS[name]:
        args += ["study.enabled=1", f"study.budget={CONFIGS[name]}",
                 f"study.subdivisions={2 if name == 'paired' else 1}",
                 "integrator.num_timestep_iters=60", "integrator.ode_max_steps=3000",
                 "integrator.dt_max_change_factor=1.5"]
    return args


def run(work, name, temp, rho, t, carbon=.5):
    args = arguments(name, temp, rho, t, carbon)
    directory = work / ("VODE" if name == "VODE" else "QSS")
    proc = subprocess.run(args, cwd=directory, capture_output=True, text=True)
    (work / f"{name}-{temp}-{rho}-{t}-{carbon}.log").write_text(proc.stdout + proc.stderr)

    def value(label):
        return float(re.search("^" + label + r" +(\S+)", proc.stdout, re.M)[1])

    row = [name, temp, rho, t, proc.returncode]
    extra = ["", "", ""]
    end = t
    if name != "VODE" and "stats " in proc.stdout:
        end, steps, calls, attempts, count, drift, *extra = map(
            float, re.search(r"^stats (.+)", proc.stdout, re.M)[1].split())
        if not proc.returncode and abs(end - t) > 1.e-9 * t:
            raise ValueError(f"premature completion at {end}")
        row += [steps, calls, attempts, count, drift] if CONFIGS[name] else [steps, calls, "", "", ""]
        if not CONFIGS[name]:
            extra = ["", "", ""]
    elif proc.returncode:
        row += [""] * 5
        end = ""
    elif name == "VODE":
        row += [value("number of steps taken:"), value("number of f evaluations:"), "", "", ""]
    else:
        raise RuntimeError("missing QSS instrumentation")
    if proc.returncode:
        row += [""] * 14
    else:
        row += [value(" *energy released:")] + [value(n) for n in SPECIES]
    return row + [end, carbon, *extra]


def sweep(work, file, cases, methods):
    with (work / file).open("w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(FIELDS)
        for case in cases:
            for name in methods:
                result = run(work, name, *case)
                assert len(result) == len(FIELDS)
                writer.writerow(result)
                output.flush()


def restart_check(work):
    """Repeat the one-second case as seven successive calls on one cell."""
    directory = work / "QSS"
    with (work / "restarts.csv").open("w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(["method", "t", "calls", "Ni56"])
        for name in ("adaptive", "paired"):
            args = arguments(name, 5.e9, 1.e7, 1., .5)
            args.extend(["unit_test.nsteps=7", "unit_test.tfirst=1.e-6"])
            proc = subprocess.run(args, cwd=directory, capture_output=True, text=True, check=True)
            (work / f"{name}-restarts.log").write_text(proc.stdout + proc.stderr)
            stats = re.findall(r"^stats (.+)", proc.stdout, re.M)
            states = (directory / "state_over_time.txt").read_text().splitlines()[2:]
            if len(stats) != 7 or len(states) != 7:
                raise ValueError("expected seven successive integrations")
            calls = 0
            for stat, state in zip(stats, states):
                calls += int(stat.split()[2])
                writer.writerow([name, state.split()[0], calls, state.split()[-1]])


def main():
    work = Path(tempfile.mkdtemp(prefix="qss-study-"))
    print(f"Builds, logs and results in {work}", flush=True)
    for method in ("QSS", "VODE"):
        build(work, method)
    sweep(work, "results.csv", CASES, CONFIGS)
    sweep(work, "holdout.csv", HOLDOUT, ("VODE", "QSS", "adaptive", "paired"))
    restart_check(work)


if __name__ == "__main__":
    main()

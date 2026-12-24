"""Instrument a disposable qss-progress checkout for serial CPU traces."""

import sys
from pathlib import Path

root = Path(sys.argv[1])
integration = root / "integration"


def edit(path, replacements):
    text = path.read_text()
    for anchor, replacement in replacements:
        assert text.count(anchor) == 1, anchor
        text = text.replace(anchor, replacement)
    path.write_text(text)


edit(
    root / "unit_test/test_react/react_zones.H",
    [
        (
            "#include <burner.H>",
            """#include <fstream>
#include <iomanip>
#include <string>
inline std::string lane_trace;
#include <burner.H>""",
        ),
        (
            "    burner(burn_state, dt);",
            """    lane_trace.clear();
    burner(burn_state, dt);
    static std::ofstream out("lanes.txt");
    out << std::setprecision(17) << i << ' ' << j << ' ' << k << ' '
        << burn_state.success << ' ' << burn_state.n_step << ' ' << burn_state.n_rhs
        << ' ' << burn_state.T << ' ' << burn_state.e;
    for (int n = 0; n < NumSpec; ++n) { out << ' ' << burn_state.xn[n]; }
    out << ' ' << lane_trace << '\\n';""",
        ),
    ],
)
# Headers can be parsed before react_zones.H in the test driver.
edit(
    root / "unit_test/test_react/main.cpp",
    [
        (
            "#include <AMReX_PlotFileUtil.H>",
            "#include <string>\nextern std::string lane_trace;\n#include <AMReX_PlotFileUtil.H>",
        ),
        (
            '        amrex::Abort("Integration failed");',
            '        amrex::Print() << "Failed lanes: " << num_failed << "\\n";',
        ),
        (
            "    // get the name of the integrator",
            "    return; // No plotfiles in the serial trace driver.\n    // get the name of the integrator",
        ),
    ],
)


def mark(file, events):
    edit(
        integration / file,
        [
            (line, f"lane_trace += '{symbol}';\n        " + line)
            for line, symbol in events
        ],
    )


qss = integration / "QSS/actual_integrator.H"
step = "rates.evaluate(start);"
correction = [
    ("middle.evaluate(state);", "E"),
    ("return qss_trial(middle, start, state, dt, change)", "M"),
    ("if (!qss_trial(middle, half, state, half_dt, change)) {", "D"),
]
if "const bool valid = qss_trial(rates, half" in qss.read_text():
    step = "for (int i = 0; i < integrator_rp::num_timestep_iters; ++i) {"
    correction = [
        ("rates.evaluate(start);", "R"),
        ("    rates.evaluate(state);\n    ++calls;", "E"),
        ("if (qss_trial(rates, start, state, dt, change)) {", "M"),
        ("            rates.evaluate(state);\n            ++calls;", "R"),
        ("const bool valid = qss_trial(rates, half", "D"),
    ]
elif "if (rates.count == 0) {" in qss.read_text():
    step = "if (rates.count == 0) {"
    source = qss.read_text()
    for call in ("rates.evaluate(start);", "rates.evaluate(state);"):
        source = source.replace(call, "lane_trace += 'R'; " + call)
    qss.write_text(source)

if "reactions.evaluate(state);" in qss.read_text():
    correction.append(("reactions.evaluate(state);", "I"))

mark(
    "QSS/actual_integrator.H",
    [
        (step, "S"),
        ("if (qss_attempt(rates, history, start, state, dt, calls)) {", "A"),
        ("if (!qss_trial(rates, start, state, dt, change)) {", "F"),
        ("if (!qss_trial(rates, start, state, half_dt, change)) {", "H"),
        *correction,
        ("int r = active[pivot];", "P"),
    ],
)
mark("VODE/vode_dvode.H", [("int kflag = dvstep(state, vstate);", "S")])
mark(
    "VODE/vode_dvstep.H",
    [("const amrex::Real ACNRM = dvnlsd(NFLAG, state, vstate);", "A")],
)
mark(
    "VODE/vode_dvnlsd.H",
    [
        ("M = 0;\n        amrex::Real DELP", "N"),
        ("dvjac(IERPJ, state, vstate);", "J"),
        ("// Compute the corrector error, and solve", "C"),
    ],
)

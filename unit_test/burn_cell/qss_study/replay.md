# Replay self-heating QSS updates

This is a cheap way to reject proposed damping operators before building
Microphysics for every method and network. A single serial pass over
7,847 frozen trials and 66 configurations took about 2.7 seconds locally
with optimized Apple Clang. This measures screening cost, not burn speed.
No dependencies beyond C++20 are required to try the 48-row sample.

    c++ -std=c++20 -O3 replay.cpp -o /tmp/qss-replay
    /tmp/qss-replay replay_sample.txt

Add a mode in replay.cpp, implement it in apply and add candidates to
methods in main. The input contains the molar increment before damping
and each sparse row. Apply corrections in the span of reaction directions
to preserve balanced linear invariants. Score checks mass, positivity
and the same species and composition caps as 06737ae6. The control must
reproduce the saved increments to a relative aggregate tolerance of 1e-11.

## What is being tested

For a fast reaction let u be its stoichiometric direction, g its
relaxation row and s = g dot u. Starting with the **full** molar RHS
times h leaves the slow fluxes present. One sparse update is

    x <- x - u (g dot x / s) (1 - f)
    f = 1 / (1 + alpha(1/(s h)) s h)

It transfers material to reduce imbalance while leaving an isolated
slow channel's outgoing product unchanged when that product is absent
from u. Later corrections can undo earlier ones through shared species.

* sweep visits each active row in input, descending or ascending speed
  order. For k alternating sweeps use the kth root of f per visit to
  retain the exact controller attenuation for a single isolated row.
* block runs the controller projection independently within each group.
* window starts with K rows and admits one pending row as each pivot
  frees a slot. The new row sees the current pivot and all later pivots.
  This trades earlier coupling information for bounded dense storage.
  Restart if the current set has no useful pivot. The live variant uses
  K slots plus one temporary direction. The replay uses dynamic arrays
  for convenience and should never be used for memory estimates.
* float keeps all projected directions and rounds only the dense
  direction workspace to binary32 after each write. The physical
  state, weights, speeds and increment arithmetic remain binary64.

## Screening results

[Per-burn and aggregate scores](replay_scores.csv) give the L1 distance
of the candidate mass increment from the control divided by the larger
of 1e-14 and the L1 norm of the control increment. The last column
instead divides the sum of distances by the sum of movements. A close
trial is admissible and within 1% relative distance. Neither measure
estimates the actual integration error. Inspect the per-burn tails.

| Configuration | Invalid | Close out of 7847 | Worst relative distance |
|---|---:|---:|---:|
| Control | 0 | 7847 | 0 |
| One input-order sweep | 1148 | 5224 | 84.0 |
| 16 alternating sweeps starting fastest | 546 | 4752 | 10.7 |
| Fastest first, blocks of 16 | 125 | 7497 | .178 |
| Fastest first, window 8 | 68 | 6949 | 9.55 |
| Fastest first, window 12 | 9 | 7542 | .332 |
| Fastest first, window 16 | 2 | 7822 | .119 |
| Binary32 workspace | 0 | 7847 | .00000340 |

The captured set consists of locally admissible damped composition
trials on the controller trajectory. It includes trials later rejected
by the EOS or corrector and excludes undamped steps and early failures.
It cannot predict future rates, feedback, retries or the work of the
whole burn. A different accurate trajectory can also score poorly.

## Repeat on new traces

Use 06737ae6 and AMReX 9f4dc561796f in a disposable checkout. Save the
original integration/QSS/actual_integrator.H as base.H. From the study
directory run the following with absolute paths for the shell variables.

    python3 capture_steps.py < "$BASE" > "$TREE/integration/QSS/actual_integrator.H"

Build unit_test/burn_cell separately for iso7, aprox13, aprox19 and
aprox21 with NETWORK_DIR=NET INTEGRATOR_DIR=QSS COMP=llvm USE_MPI=FALSE
USE_OMP=FALSE. Use CPU double precision. Place main3d.llvm.ex,
inputs_NET and helm_table.dat in TRACE/NET/QSS. Use a fresh output
directory. The capture writes steps.txt in the process working directory.

    for n in iso7 aprox13 aprox19 aprox21; do
        python3 collect_steps.py "$TRACE" "$n"
    done
    /tmp/qss-replay "$TRACE"/*/*/steps.txt
    python3 replay_suite.py "$TRACE" /tmp/qss-replay > replay_scores.csv

The sample contains the first, middle and last rows per sorted trace.
Each line starts with species count, reaction count, h and temperature.
For each species it stores A, starting X, molar RHS and damped molar
increment. Each reaction gives its slot count, speed and triples of
zero-based species index, signed stoichiometry and relaxation weight.
Only rows with speed times h at least .05 enter the replay.

## Full burn checks

Generate each scratch header from the same untouched base. Use method
names float, window8, window12 and window16. The three window builds
use descending initial speed. Use the original header for controller.

    python3 replay_variant.py "$method" < "$BASE" > "$TREE/integration/QSS/actual_integrator.H"

Follow [the single-cell workflow](heat_limits.md) with each build.
Run [the grid workflow](warp.md) for controller, float and window16
with the same tight references. Keep reference and variant directories
under ROOT and use the following command.

    python3 replay_check.py ROOT controller float window8 window12 window16 > replay_live.csv

Single-cell rows aggregate the 20 self-heating cases per network.
Composition errors are half-L1 against tight VODE. The grid rows also
compare corresponding endpoints and RHS counts against the controller.

[Live results](replay_live.csv) illustrate why promotion needs a second
test. All four variants finished the 80 self-heating single-cell runs,
but windows of 8 and 12 reached worst half-L1 errors of .149 and .0813
respectively. Window 8 also failed the separate fixed-temperature
aprox21 relax regression. The 12-row hot aprox21 trace had only 602
close trials in 741 despite the pooled score of 7542 in 7847.

Window 16 and binary32 both used 32,517 single-cell RHS calls, matching
the controller total with worst errors near .00340. Both finished all
24,576 grid cells, with worst error .01605 on the aprox21 deck. Relative
to the controller, 239 cells changed RHS count for window 16 and 1316
for binary32. Even with enough slots, sorting can change tie breaking
and summation order. The 16-row choice is empirical and has no general
accuracy guarantee. No GPU performance claim follows from these results.

I also screened seven coupling-based window variants. Each starts
fastest first. Before discarding a pivot u with row g, select the pending
direction v with the largest absolute product of (g dot v)/(g dot u)
and (its row dot u)/(its row dot v). This extra scan reduced invalid
trials from two to one at width 16 but increased worst relative distance
from .119 to .212. At width 12 it increased invalid trials from 9 to 49.
Both patterns argue against promoting this ordering.

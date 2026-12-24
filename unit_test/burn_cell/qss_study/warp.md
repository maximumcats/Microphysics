# How much work do neighboring burns share?

Serial LLVM traces for qss-progress at e2fd729c. Each row covers 4096
test_react cells. These are estimates of how often lanes execute the same
loop body, with no GPU timing, occupancy or instruction weights.

| Grid | Network | Step fill QSS / VODE | Mean RHS QSS / VODE | QSS composition error p95 / max |
|---|---|---:|---:|---:|
| deck | aprox13 | 20.2% / 27.7% | 250 / 82 | .00126 / .00661 |
| smooth | aprox13 | 96.3% / 95.1% | 567 / 280 | .00208 / .00346 |
| hot | aprox13 | 46.5% / 75.3% | 711 / 347 | .00208 / .00268 |
| deck | aprox21 | 25.7% / 30.7% | 681 / 1049 | .00183 / .09163 |
| smooth | aprox21 | 97.4% / 88.2% | 770 / 3107 | .00253 / .00515 |
| hot | aprox21 | 86.3% / 85.0% | 710 / 3371 | .00296 / .00494 |

Hot aprox13 deserves attention first. QSS attempts fill 33% of lanes,
retries 21% and projection pivots 21%. Among lanes entering the same
trial stage, pivots fill 87%. Much of the loss happens before that loop.
Investigate which cells keep retrying before changing projection arithmetic.
Hot aprox21 has similar outer fill across solvers, yet VODE corrector
iterations fill 32% and Jacobian calls 8%. Rare branches can also have low
fill. Compare event counts and profile the actual kernel before drawing
throughput conclusions.

## Accuracy checks

Composition error is half the sum of absolute mass fraction differences
against tighter numerical-Jacobian VODE. All QSS and reference runs finished.
Default VODE failed once on deck aprox21 and three times on smooth aprox21.
Failed traces contribute work but are excluded from paired errors.
The reporter checks successful compositions for nonnegativity and unit sum
within 1e-6, step counters and QSS RHS accounting.

Keep two zero-based deck aprox21 cells as regression cases. Six cells exceed
.01 composition error. The worst at (14,9,9) ends at 5.784 GK versus
5.918 GK for tight VODE and 5.919 GK for default VODE. The largest relative
temperature difference is 10.27% at (10,10,4), 1.502 versus 1.674 GK.
Completion alone misses both. See [all errors and work](warp_summary.csv).

## Model

Group 32 adjacent cells in x-fast order, two density rows per group.
Step fill divides total lane steps by 32 times the sum of the longest
step counts in each group. Shuffling (seed 42) and sorting by known final
step count are outer-loop controls only. The latter requires hindsight.

[Event counts](warp_events.csv) align by step ordinal and then attempt
ordinal. QSS F, H, M and D mark full, first half, midpoint and second half
trials. Count middle RHS calls separately. Align projection pivots by
ordinal within each stage, ignoring reaction identity. VODE aligns dvstep,
dvnlsd and nonlinear restarts before counting Jacobian calls and corrector
iterations. Each issued event contributes 32 slots to fill. For live_fill
only lanes in the parent group contribute slots when the event occurs,
such as all lanes attempting a step for F or all lanes entering F for its
pivots. Different events have different costs. The model omits device
scheduling, memory traffic and divergence inside individual operations.

## Repeat

From this directory with AMREX_HOME set and the qss-progress commit fetched,
run in Bash with GNU make and LLVM. Use a fresh temporary tree because
instrumentation edits sources, disables plotfiles and continues after failed
cells. The trace string requires a serial CPU build.

```bash
set -e
z=$(mktemp -d)
mkdir "$z/src"
git archive e2fd729c | tar -x -C "$z/src"
python3 warp_instrument.py "$z/src"
for n in aprox13 aprox21; do
    for m in QSS VODE; do
        b="$z/src/unit_test/${n}_$m"
        cp -R "$z/src/unit_test/test_react" "$b"
        (cd "$b" && gmake -j3 NETWORK_DIR="$n" INTEGRATOR_DIR="$m" COMP=llvm USE_OMP=FALSE USE_MPI=FALSE)
        python3 warp_run.py "$z" "$n" "$m"
    done
    python3 warp_run.py "$z" "$n" tight
done
python3 warp_report.py "$z" warp_events.csv > warp_summary.csv
```

Deck uses the network input bounds and duration. Smooth spans 2.9–3.1 GK
and 9e6–1.1e7 g/cm³. Hot spans 4.5–5.5 GK and 1e6–1e8 g/cm³. Both run
for 1e-5 s with the driver's composition slices. These synthetic gradients
may differ substantially from a hydro calculation. All use EOS updates,
no whole-burn retries and no Jacobian caching. The tight reference sets
relative species and energy tolerances to 1e-8 and absolute species
tolerance to 1e-12. See warp_run.py for the exact overrides.

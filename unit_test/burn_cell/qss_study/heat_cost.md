# Where self-heating QSS spends time

The largest measured section in all nine aprox burns was reaction
evaluation, including rate construction and reaction row assembly.
For iso7 it was the EOS. These are ranges across helium, hot and carbon
from matrix.py, as percentages of the instrumented burner time.

| Network | Evaluate | EOS during trials | Damping |
|---|---:|---:|---:|
| iso7 | 27–31 | 40–41 | 5–11 |
| aprox13 | 34–44 | 24–27 | 13–27 |
| aprox19 | 39–49 | 18–21 | 17–30 |
| aprox21 | 39–49 | 17–20 | 19–32 |

[Profile data](heat_profile.csv) use the median accumulated time for
each section divided by median total time. Startup, energy updates,
controller logic and instrumentation also contribute to total time.
Section timers use steady_clock and the outer timer uses std::clock.
These serial LLVM estimates include timer overhead. They cannot predict
GPU speed or occupancy.

## Damping experiment

[The patch](heat_skip.patch) bypasses the active direction scan if the
maximum speed is below threshold and reuses stored speeds at rank zero.
All four progress_cases.py CSVs and six [grid traces](warp.md) matched
the control byte for byte (100 cases and 24,576 cells). Across the 12
self-heating timings the median paired change per case ranged from
about 1% faster to 0.6% slower. Keep d2f5f3ac unchanged.

## Repeat

Use three disposable copies of d2f5f3ac and AMReX 9f4dc561796f.
Apply efficiency_clock.patch to burn_cell.H in each and change k<4 to
k<51. Leave control QSS unchanged. Apply heat_skip.patch with patch -p1
for skip. For profile run instrument_cost.py with the original
actual_integrator.H on stdin and save stdout as the replacement header.
Use serial builds only. Build unit_test/burn_cell for each network with
COMP=llvm USE_MPI=FALSE USE_OMP=FALSE INTEGRATOR_DIR=QSS NETWORK_DIR=NET.
Place the executable, input deck and Helmholtz table in ROOT/NET/METHOD.

    python3 heat_cost.py ROOT control skip > heat_paired.csv
    python3 heat_cost.py ROOT profile > heat_profile.csv

Each process restores the starting state for 51 trials and discards
the first timing. Pair the [timings](heat_paired.csv) by network,
case and round. Take the median of skip/control minus one across four
rounds with alternating order. The profiler runs separately.

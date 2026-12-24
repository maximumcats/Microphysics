# Self-heating cost of reaction assembly and flux calculation

[06737ae6](https://github.com/maximumcats/Microphysics/commit/06737ae622ecd5ce37c7ba5cf156314be9dfa467)
packs the distinct species of a reaction at compile time. The first
slot for a species supplies its stoichiometry and exponent, as in
rhs_term. A single pass at runtime computes relaxation weights and
accumulates the molar derivative. Zero flux pairs still drop out.
The change is confined to integration/QSS/actual_integrator.H.

## CPU measurements

Ranges cover helium, hot carbon/oxygen and cooler carbon/oxygen
from matrix.py. The first three columns are shares of instrumented
burn time on d2f5f3ac. The final two are reductions in uninstrumented
burner time relative to the indicated control.

| Network | State setup | Fluxes | Row assembly | Compact vs d2f5f3ac | Tables vs compact |
|---|---:|---:|---:|---:|---:|
| iso7 | 2–3% | 18–22% | 5–6% | 2.8–4.2% | 9.7–12.6% |
| aprox13 | 2% | 27–36% | 7% | 5.7–7.1% | 13.9–17.0% |
| aprox19 | 2% | 27–35% | 9–11% | 8.5–8.8% | 13.7–15.7% |
| aprox21 | 2% | 26–34% | 9–11% | 7.1–8.1% | 13.3–16.4% |

The [split profile](heat_split.csv) stores intermediate fluxes so that
each phase needs just one timer per evaluation. Fluxes include rate
construction, screening, postprocessing and rhs_term. Splitting the
loop changes optimization and adds storage, so use this for ranking.
The [compact](heat_compact.csv) and [table](heat_table_clock.csv)
timings use separate paired runs. Each number is the median of four
paired fractional reductions with alternating execution order. Each
process discards one warmup and takes the median of 50 independent
burns from the same initial state. Startup and table initialization
are excluded. The estimates are local serial LLVM measurements.

## Accuracy and scope

The compact build matched all four progress_cases.py result files and
all six warp_run.py lane files byte for byte against d2f5f3ac. These
include 80 self-heating single-cell cases, 20 fixed-temperature checks
and 24,576 self-heating cells. The lane files record final states,
counts and event order, without individual timestep sizes.

The last column uses the existing network.use_tables=1 setting on
06737ae6. It changes the rates. All [self-heating cases](heat_tables.csv)
completed. Against tight VODE with analytical rates, maximum single-cell
half-L1 changed from .003396 to .002925. Only the aprox21 deck changed
its single-cell RHS count (898 to 896). Across grids the largest
half-L1 stayed at .01605 on the aprox21 deck. On hot aprox13 the mean
warp step count changed from 756 to 751. Small rate differences can
change adaptive decisions. Keep the analytical default. The CPU
results exclude setup costs and cannot predict GPU table traffic.

## Repeat

Use the [clock build procedure](heat_cost.md) and AMReX 9f4dc561796f.
Use d2f5f3ac for control and split. For split pass instrument_cost.py
output through split_cost.py before building. Build compact at
06737ae6 and copy it to tables. The clock driver sets the flag for tables.

    python3 heat_cost.py ROOT split > heat_split.csv
    python3 heat_cost.py ROOT control compact > heat_compact.csv
    python3 heat_cost.py ROOT compact tables > heat_table_clock.csv
    python3 heat_report.py

Follow the [self-heating accuracy procedure](heat_limits.md) with
compact and tables as the two variants. For tables add network.use_tables=1
to the scratch input decks used by progress_cases.py and pass --tables
as the last argument to warp_run.py. Use the original tight reference.

    python3 heat_limits.py ROOT compact tables > heat_tables.csv

Compare control and compact with cmp on each network CSV and each
lanes.txt. Repeat lean_extra.py for the networks in sweep_simple_extra.txt.

## Portability and device resources

All 45 extra checks reproduced [the previous output](sweep_simple_extra.txt)
byte for byte. [GNU and both CUDA builds passed](https://github.com/maximumcats/Microphysics/actions/runs/51682091566).
For CUDA 12.9 sm_80, compare [compact](heat_cuda.csv) with the simple
rows in [the previous sweep](sweep_cuda.csv). Stack bytes per thread
changed as follows.

| Network | eval_mf | eval_box |
|---|---:|---:|
| aprox13 | 9152 → 8304 | 9432 → 8992 |
| aprox21 | 16808 → 16864 | 17688 → 17744 |

Both kernels still use 255 registers. Shared memory was unchanged.
These are compiler resource counts. The builds provide no GPU runtime
or warp utilization measurements. Use cuda_resources.py on the two
raw job logs with solver label compact to repeat the extraction.

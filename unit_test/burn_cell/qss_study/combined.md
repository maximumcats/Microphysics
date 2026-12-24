# Combined explicit partial equilibrium

Apply combined.patch to the single-capture PE revision deb2d189 in a
scratch checkout. This CPU experiment uses the split-rate networks
aprox13, aprox19, aprox21 and iso7. Build burn_cell with LLVM and QSS.
The patch is self-contained relative to that revision. It includes
research-only environment switches, logging and process CPU timing.

On each outer step, try the single dominant pair first (pe.md). If it
does not qualify and T is fixed, try the conserved alpha-chain totals
from cluster_totals.md with the 12-stage controller described in
controller.md. Otherwise advance ordinary QSS. No step uses both
corrections. A pair dropped on a short retry goes back to ordinary QSS.
The cluster uses a single explicit tangent correction with frozen
coefficients. Its mask remains fixed on retries. No nonlinear iteration
is used. Net-only builds and GPU execution are outside this experiment.

## Matrix

Follow the matrix.py cases and shared_alpha.md burn settings. Enable
TRACE=1. For each of mott, relax, cool and warm run four variants.
Set NO_PAIR=1 and NO_CHAIN=1 for plain, NO_CHAIN=1 for pair, NO_PAIR=1
for chain and neither for both. Leave unused variables unset. For both,
also run the remaining seven matrix cases per network, including the
native deck and the self-heating tests. Save combined output under
RUNS/mixMODE/NETWORK/pr-CASE-1.log, then run
`python3 combined_matrix.py RUNS > combined_matrix.csv`.

All 92 runs completed. Negative trace IDs identify individual pairs,
positive values count cluster links, and zero means ordinary QSS.
The first activation times are in seconds. The 16 plain and 16 pair
RHS counts reproduced predictor_networks.csv and pe_networks.csv.
The 12 overlapping chain counts reproduced controller_cost.csv (half).

| 16 common cases | RHS calls | Mean half-L1 | Maximum half-L1 |
|---|---:|---:|---:|
| Plain | 1,739,470 | 1.211% | 2.852% |
| Pair | 1,310,977 | 1.233% | 2.852% |
| Chain | 1,756,505 | 1.074% | 2.950% |
| Both | 1,274,362 | 1.066% | 2.950% |

Across 44 cases against the saved plain baseline, calls fell from
2,149,436 to 1,684,410 and mean half-L1 from 0.735% to 0.682%.
The maximum increased from 2.852% to 2.950%. No chain activated in
self-heating burns. The cluster implementation still requires validation
with changing temperature. The iso7 cases used ordinary QSS.

## Timing and intermediate endpoints

Run `python3 combined_burn.py NETWORK VODE_DIR PATCHED_QSS_DIR` for
each of aprox13, aprox19 and aprox21. Concatenate the CSV outputs with
one header to obtain combined_burn.csv. Use separate working directories
when running networks concurrently. Each stop time starts a fresh burn.
The VODE reference uses tighter tolerances. All overlapping RHS counts,
nickel fractions and half-L1 errors matched the traced matrix runs.

CPU seconds use the process clock from initialization through completion
of the integration loop. This excludes loading tables and printing the
final report. Tracing is off. The one-second results use medians of
three runs with alternating variant order. Other endpoints use a single
measurement. Networks ran concurrently on macOS. Plain uses the same
instrumented binary with both PE paths disabled. These timings include
the extra rate calculations which are omitted from the RHS count.

| One-second burn | Plain | Pair | Chain | Both |
|---|---:|---:|---:|---:|
| aprox13 | 0.0590 | 0.0631 | 0.0345 | 0.0390 |
| aprox19 | 0.7545 | 0.4464 | 0.7196 | 0.4776 |
| aprox21 | 0.7383 | 0.4667 | 0.7243 | 0.4219 |

The 15 independent endpoints overlap the matrix. Across those endpoints
mean half-L1 fell from 1.663% to 1.377%. The combined algorithm still
increased aprox19 error at 50 ms from 0.155% to 0.784%. At one second
aprox21 nickel moved from 44.59% to 47.96% against 46.26% for VODE.
The one-second speedups warrant further work. Keep the patch experimental
pending wider trajectory checks and a simpler portable implementation.

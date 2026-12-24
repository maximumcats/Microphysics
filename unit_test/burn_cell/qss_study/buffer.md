# QSS reaction storage on GPUs

The [endpoint controller](https://github.com/maximumcats/Microphysics/commit/63767d7d)
keeps the starting reaction set while building a second one at the midpoint.
The [single-buffer implementation](https://github.com/maximumcats/Microphysics/commit/6518e16b)
overwrites the starting set. An early rejection can still reuse it. A
rejection after the midpoint or endpoint clears the set so that the next
attempt reconstructs the starting rates. Only a validated endpoint can
supply rates for the next step. The fixed-temperature path never needs a
midpoint. Net-only networks use their existing algorithm.

## Linked CUDA kernels

The [four-way build](https://github.com/maximumcats/Microphysics/actions/runs/51670049015)
and [buffer build](https://github.com/maximumcats/Microphysics/actions/runs/51670254138)
use AMReX 9f4dc561796f, CUDA 12.9, sm_80, GNU host compiler and test_react.
The workflow at f1c8a8c8 checks out e2fd729c for baseline, ab3eab00 for
predictor and 63767d7d for endpoint and VODE. The workflow at bea2fca4
checks out 6518e16b. Extract the two linked burn kernels from each raw
CUDA job log with cuda_resources.py, passing one network:variant:path
argument per log. The ValLocPair filter excludes the final reduction.

[Stack bytes per thread](buffer_cuda.csv) for eval_mf and eval_box are
shown in that order. All kernels use 255 registers. Shared memory is
5,552 bytes on aprox13 and 7,280 on aprox21.

| Network | Baseline | Predictor | Endpoint | Single buffer | VODE |
|---|---:|---:|---:|---:|---:|
| aprox13 | 15,832 / 16,312 | 15,840 / 16,320 | 21,952 / 22,040 | 11,696 / 11,968 | 9,424 / 10,112 |
| aprox21 | 34,976 / 35,856 | 34,984 / 35,864 | 34,984 / 35,864 | 29,992 / 30,872 | 18,848 / 19,728 |

The endpoint change increased aprox13 stack substantially while leaving
aprox21 unchanged. The single buffer reduced eval_mf stack relative to
endpoint by 46.7% and 14.3%, respectively. The remaining gaps to VODE
are 24.1% and 59.1%. Device timing and achieved occupancy are unmeasured.
The projection workspace is a candidate for further investigation.

Both GNU runs produced identical outputs. The [regression workflow](https://github.com/maximumcats/Microphysics/actions/runs/51670711281)
passed for aprox13 and subch_simple at 8dd31cf7 after updating only the
normal aprox13 fixture. The fixed-temperature Mott fixture was unchanged.

## Numerical and work checks

Repeat [the grid study](warp.md) at 63767d7d and 6518e16b in separate
directories. Only the QSS runs are needed. Run the comparison with both
roots in that order.

    python3 buffer_compare.py "$ENDPOINT" "$BUFFER" > buffer_compare.csv

[All 24,576 cells](buffer_compare.csv) matched exactly at the printed
precision in temperature, energy, composition, step count and sequence
of recorded operations after removing rate-set evaluations. The extra
4,276 evaluations out of 15,246,766 (0.028%) were concentrated in the
wide aprox21 deck. No cell added more than ten. The comparison includes
the ignition outlier in [the endpoint study](warp_controller.md).
This is a serial LLVM comparison. The work counts do not model device
memory traffic, register spilling or how lanes execute the extra branch.

For the [197 burn_cell comparisons](buffer_cases.csv), follow
[the consolidated build](consolidated.md) for each revision. In each
result directory save progress_cases.py output as NETWORK.csv and
progress_grid.py output as fixed-NETWORK.csv. Run lean_extra.py once
per additional network and save the output under the final network
directory name with a .txt suffix. Use the same VODE references for both.

    python3 buffer_cases.py "$ENDPOINT_RESULTS" "$BUFFER_RESULTS" > buffer_cases.csv

The reported physics fields matched on all rows. The 13 rows without
VODE columns check reported energy only. This verifies preservation of
outputs, not independent physical accuracy. Total evaluations rose by
24 across 23 cases. Absolute counts include much slower net-only burns.

[CPU timing samples](buffer_clock.csv) use efficiency_clock.patch with
staged_clock.py, passing controller and buffer as the two method names.
The first 16 rows are fixed-temperature C/O and the remaining 16 use
--helium for self-heating. One warm-up precedes three timed repetitions.
For the one-second C/O case aprox13 took 1.662 and 1.731 ms respectively,
while aprox21 took 3.136 and 3.058 ms. These small samples support no
general speedup claim.

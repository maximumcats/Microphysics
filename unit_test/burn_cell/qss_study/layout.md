# Exact packing of QSS reaction data

The [packed variant](https://github.com/maximumcats/Microphysics/commit/6ff47d2d35140f748e081b367ef1dc093ac72ddb)
changes the per-cell representation of the sparse reaction rows in
actual_integrator.H. The controller at 06737ae6 remains the control.
There is no change to the integrator stages, projection ordering, RHS,
time step controller or network interface.

* At compile time visit every eligible reaction and require every
  stoichiometric coefficient to fit exactly in a signed byte before
  narrowing the array. Otherwise keep all coefficients in amrex::Real.
  For example rprox consumes 6.5 alpha particles in an effective channel.
* Zero-based species indices fit in an unsigned byte through 256 species.
  Larger networks retain int indices. At most six slots contribute to
  the row count. Weights, relaxation speeds, direction updates and
  state variables all retain the original precision.
* An earlier shared table at 89d68c7d reproduced the serial grid traces
  but [failed CUDA compilation](https://github.com/maximumcats/Microphysics/actions/runs/51711676708).
  NVCC treated its managed variable initialization as dynamic. The packed
  variant has no global table or additional lookup.
* A second experiment, split32, combines packing with the earlier
  [binary32 projection workspace](replay.md). Only that scratch array
  has reduced floating-point precision. This remains a generated
  experiment outside the integrator branch.

## Device memory

[GNU and all four CUDA builds](https://github.com/maximumcats/Microphysics/actions/runs/51712238493)
passed. Stack bytes per thread for the linked test_react kernels using
CUDA 12.9, sm_80 and AMReX 9f4dc561796f follow. Sources are the
[control](heat_cuda.csv), [two experiments](packed_cuda.csv) and
[previous VODE builds](buffer_cuda.csv).

| Network | Kernel | VODE | Control | Packed | Packed + binary32 |
|---|---|---:|---:|---:|---:|
| aprox13 | eval_mf | 9424 | 8304 | 7608 | 6728 |
| aprox13 | eval_box | 10112 | 8992 | 8296 | 7416 |
| aprox21 | eval_mf | 18848 | 16864 | 15480 | 12520 |
| aprox21 | eval_box | 19728 | 17744 | 16360 | 13400 |

All kernels still use 255 registers. Reported shared memory is unchanged.
Stack size is a static resource metric. These builds do not establish
GPU speed, local memory traffic, occupancy or lane utilization.

## Correctness and timing

The packed serial LLVM build matched 06737ae6 byte for byte on 100
single-cell result rows (80 self-heating), 7,847 replay records from
16 self-heating burns, and 24,576 grid traces. All 45 extra checks
matched [the earlier output](sweep_simple_extra.txt), including rprox.
The net-only path did not change.

The generated split32 build matched the previous binary32-only results
on all 100 rows and 24,576 traces. Its accuracy limitations remain
[those of the earlier experiment](replay.md). In particular, 1,316
grid cells had different RHS counts from full precision.

[Paired CPU time changes](layout_changes.csv) use four rounds of
[burner timings](packed_clock.csv), alternating method order. Each
process used one warm-up and the median of 50 trials. Positive changes
mean slower. The host was busy with other builds and tests during
part of the measurement. The sign changed between rounds in 9 of 12
packed cases and 11 of 12 split32 cases. Packed was consistently
slower for hot aprox19 and aprox21. Keep this experimental until
device timing and an isolated CPU comparison establish a benefit.

## Reproduction

Use separate checkouts of 06737ae6 and 6ff47d2d. Follow the [replay
instructions](replay.md) for the same four networks, input decks and
serial builds. Use controller and packed as the two unmodified variants
and float and split32 for their respective generated binary32 headers.
To create either reduced-precision header, feed its original integrator
header through replay_variant.py float. Keep the respective original
and packed double-precision capture directories under ROOT as trace
and packedtrace. Run progress_cases.py and warp_run.py as in replay.md.
Repeat lean_extra.py for the nine networks in sweep_simple_extra.txt.

Follow the [timing procedure](heat_cost.md) with compact as the original
06737ae6 clock build, packed as 6ff47d2d, and split32 as the binary32
workspace generated from 6ff47d2d. Run the following in this directory.

    python3 heat_cost.py CLOCK_ROOT compact packed split32 > packed_clock.csv
    python3 layout_report.py ROOT > layout_changes.csv

Without ROOT the report uses the saved times and skips raw file comparisons.
For CUDA use workflow revision 05bebda1 on research/qss-resources.
Pass job logs to cuda_resources.py with solver names packed and split32
(the workflow labels the latter mixed).

For a [second hot-only comparison](packed_hot.csv) after the other
experiments finished, restrict heat_cost.py to aprox13, aprox19 and
aprox21 in that order, case hot only, and methods compact packed.
Median paired changes were −1.8%, +1.2% and +1.5% respectively.
All three changed sign across rounds, including the two that looked
consistently slower during the busy run. The timing differences
remain inconclusive.

# Projection storage experiments

These experiments start at [the single-buffer QSS](buffer.md) (8dd31cf7).
All changes are confined to integration/QSS/actual_integrator.H.

| Name | Revision | Change |
|---|---|---|
| buffer | 8dd31cf7 | One reaction set per burn, scratch local to damp |
| scratch | 02cfb212 | Move the dense directions and active indices into the reaction set for reuse by all trials |
| width | 14fcd71b | Size sparse rows at compile time from the largest eligible reaction |
| combined | 9aa78cd1 | Apply both changes |

The width counts every participating slot, including repeated species.
The add routine skips duplicates, so this bound also covers reactions that
use a species on both sides. Networks with six valid slots retain all six.
The minimum width is one. The four alpha-chain builds each need four
slots, reducing a reaction record from 136 to 96 bytes on the LLVM host.
That saves 680 bytes across 17 aprox13 directions and 1,400 bytes across
35 aprox21 directions. The scratch change does not alter the array sizes.
It makes the shared lifetime explicit across all trial calls. Every
selected direction is rebuilt before use.

## CUDA

[Six CUDA builds](https://github.com/maximumcats/Microphysics/actions/runs/51671936990)
use the same pinned AMReX revision, CUDA 12.9, sm_80 and test_react
settings as the single-buffer study. Use cuda_resources.py with the
raw job logs. The workflow commit is 16cd3813.

[Stack bytes per thread](storage_cuda.csv) compared with the
[previous build and VODE](buffer_cuda.csv) follow. Registers stayed
at 255 in every kernel. Shared memory stayed at 5,552 bytes for aprox13
and 7,280 for aprox21.

| Network | Kernel | buffer | scratch | width | combined | VODE |
|---|---|---:|---:|---:|---:|---:|
| aprox13 | eval_mf | 11,696 | 9,840 | 11,016 | 9,160 | 9,424 |
| aprox13 | eval_box | 11,968 | 10,120 | 11,288 | 9,440 | 10,112 |
| aprox21 | eval_mf | 29,992 | 18,208 | 28,592 | 16,808 | 18,848 |
| aprox21 | eval_box | 30,872 | 19,088 | 29,472 | 17,688 | 19,728 |

The savings add exactly for these builds. Sharing scratch accounts for
11,784 of the 13,184 bytes saved on aprox21. Combined reduces eval_mf
stack by 21.7% on aprox13 and 44.0% on aprox21 relative to buffer.
The combined build is now on research/qss-controller. Static stack
reports do not establish throughput, occupancy or memory traffic.

## Numerical checks

[Both GNU regressions](https://github.com/maximumcats/Microphysics/actions/runs/51672925954)
passed at 9aa78cd1 without changing the reference files.

For each variant, repeat the [serial warp study](warp.md) with only
the QSS runs. Check all six lanes.txt files with cmp against the buffer
build. All three variants matched byte for byte, including temperature,
energy, composition, counts, retries, stage choices and
pivot counts for 24,576 cells each. The trace omits
reaction identities. The CPU model of lane utilization is unchanged.

Repeat [the 197 burn_cell cases](buffer.md) for the combined variant.
Run buffer_cases.py with the buffer and combined directories and compare
the two RHS columns. All reported fields including RHS counts matched.
The original [case table](buffer_cases.csv) therefore applies to the
combined build using its buffer_rhs column.

## CPU timing

Build all four variants with efficiency_clock.patch. Use their names
above as executable subdirectories. For each ordering below run
staged_clock.py once normally and once with --helium. Save the CSVs
as fixed1.csv and heat1.csv through fixed4.csv and heat4.csv.

    buffer scratch width combined
    scratch combined buffer width
    width buffer combined scratch
    combined width scratch buffer

Run storage_clock.py with the directory of CSVs. The [result](storage_clock.csv)
reports the median of the four run medians in microseconds. Each run
warms up once and times three repetitions. Some runs overlapped other
local tests. Repeat before drawing conclusions about small differences.

The first timing series suggested a slowdown for combined on aprox13.
[Follow-up runs](storage_repeat.csv) used the same binaries after the
other local builds finished. Restrict the networks loop in staged_clock.py
to aprox13 for the isolated series and to aprox13 then aprox21 for the
pair series. Run without --helium, using the method order recorded for
each run in the CSV. The isolated series alternates forward and reverse
order six times. The pair series rotates all four methods across eight runs.

| Fixed C/O case | buffer µs | scratch µs | width µs | combined µs |
|---|---:|---:|---:|---:|
| aprox13, 0.01 s | 1247 | 1386 | 1248.5 | 1253 |
| aprox13, 1 s | 1689 | 1908.5 | 1697 | 1700.5 |
| aprox21, 0.01 s | 2382 | 2396 | 2371.5 | 2379 |
| aprox21, 1 s | 3041 | 3061.5 | 3043 | 3048.5 |

The table reports medians of the eight run medians. Only scratch alone
showed a repeatable slowdown on aprox13 in both follow-ups. Combined
was within 1% of buffer in these four cases. GPU timings remain open.

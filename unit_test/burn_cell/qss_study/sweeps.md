# Reducing explicit QSS work per burn

The first five revisions build on each other. The last two isolate fixed-temperature control. No network changes, implicit
solves, or runtime switches are involved. Each revision retains the
[shared projection workspace](storage.md).

| Timing label | Commit | Change |
|---|---|---|
| combined | 9aa78cd1 | Previous controller |
| pivot | 486d8fc2 | Use the stored initial reaction speed and select the next pivot while updating directions |
| reuse | 921b697a | Estimate the first step from the molar derivative already computed for the first trial |
| fixed | 28dd093f | Use the accepted composition changes to predict fixed-temperature steps too |
| stride | 60577fab | For fixed-temperature burns allow twice the composition displacement per trial |
| simple | 99f0b09e | Apply only the fixed and stride changes to combined |
| fused | 7a60125c | Apply the pivot change to simple |

The pivot update eliminates a second traversal of active directions.
Reusing the initial sweep saves one evaluation in ordinary burns. Summing net
fluxes directly can round differently from subtracting separately summed
production and loss, so startup reuse can change the subsequent path.
Step prediction and doubling the limits affect only fixed-temperature burns.
The largest speed gain comes with an accuracy cost.

## Fixed-temperature C/O burns

Run progress_cases.py and progress_grid.py as in [the storage study](storage.md).
Store NETWORK.csv and fixed-NETWORK.csv in directories named for the seven
timing labels. Run sweep_cases.py with their common parent. The
[152 cases](sweep_cases.csv) include 52 fixed-temperature comparisons at
independent stop times and varied densities and temperatures. The other
100 include self-heating, short and repeated burns. All completed.

| Revision | RHS across 52 | Max half-L1 across 52 | RHS across other 100 | Max half-L1 across other 100 |
|---|---:|---:|---:|---:|
| combined | 56,417 | .00189 | 51,108 | .00340 |
| pivot | 56,417 | .00189 | 51,108 | .00340 |
| reuse | 56,365 | .00189 | 49,820 | .00340 |
| fixed | 55,239 | .00202 | 49,436 | .00340 |
| stride | 28,270 | .00608 | 40,535 | .00642 |
| simple | 28,322 | .00608 | 41,823 | .00642 |

Repeat lean_extra.py for the nine additional networks in buffer_cases.py.
[All 45 checks](sweep_extra.txt) completed. Both [GNU regressions](https://github.com/maximumcats/Microphysics/actions/runs/51676554147)
passed at f7f57e9b. Only the fixed-temperature aprox13 fixture changed.
The [simple build](https://github.com/maximumcats/Microphysics/actions/runs/51677673345)
also passed at d2f5f3ac. It required 642 evaluations versus 641 with
stride. The long Mott burn finished in 641 steps instead of 1,265, with final
nickel-56 mass fraction 0.8508091994 versus 0.8508092006 previously.
Intermediate abundances differ more than this final value suggests.

## Independent fixed-temperature grid

Build the [instrumented test_react driver](warp.md) at pivot, stride, simple and fused.
Use the appropriate network inputs with these additional arguments.

    n_cell=8 unit_test.dens_min=1.3e5 unit_test.dens_max=7.5e7
    unit_test.temp_min=3.5e9 unit_test.temp_max=6.2e9 unit_test.tmax=0.013
    integrator.use_burn_retry=0 integrator.call_eos_in_rhs=0
    integrator.use_jacobian_caching=0 amrex.signal_handling=0

Store lanes.txt under NETWORK/METHOD. Run VODE as native with the same
arguments. For references use numerical Jacobians and the settings below.
Run sweep_grid.py on the root directory. For each cell, take the first
successful VODE result in the listed order. No reference is selected
using QSS error. The 24 aprox21 failures in the first reference pass
required three further passes. All cells have a reference.

| Method | Species and energy relative tolerance | Species absolute tolerance | Max steps | aprox21 endpoints added |
|---|---:|---:|---:|---:|
| tight | 1e-8 | 1e-12 | default | 488 |
| alternate | 1e-8 | 1e-14 | 12000 | 20 |
| fine | 1e-9 | 1e-16 | 12000 | 3 |
| finest | 1e-10 | 1e-18 | 12000 | 1 |

[All 1,024 QSS burns](sweep_grid.csv) succeeded. Native VODE failed in 13
aprox13 and 19 aprox21 cells with these settings. Its work totals include
failed runs and should not be used to claim a speed ratio. The pivot
version is the control and simple is the candidate in this table. It keeps the old
step sizes and matches the original 152 cases exactly.

| Network | Mean RHS | Mean retries | Step fill | 95th percentile half-L1 | Worst half-L1 |
|---|---:|---:|---:|---:|---:|
| aprox13 | 593 → 311 | 321 → 0 | 80.8 → 81.7% | .00200 → .00437 | .00860 → .01596 |
| aprox21 | 836 → 444 | 452 → 2.15 | 83.0 → 84.5% | .00265 → .00510 | .00880 → .01820 |

## Self-heating

Repeat the [warp workflow](warp.md) at stride. I marks the initial sweep,
which now also supplies the first trial. All [24,576 burns](sweep_warp.csv)
finished. Compare [stage counts](sweep_events.csv) with the prior
single-buffer results. The pivot version produced byte-identical traces
to combined. Stride produced byte-identical self-heating traces to reuse.
The worst hot aprox13 half-L1 rose from .00211 to .00267 after the
startup summation change. The worst aprox21 deck error remained .01605.

Applying the same doubled limits to self-heating reduced mean hot aprox13
RHS calls from 618 to 395 but reduced simulated outer step fill from
64.2% to 19.7%. This experiment used 0.012 and 0.2 in both paths. It was
excluded from the candidate.

## CPU time and VODE settings

[Timing results](sweep_timing.csv) include the input deck VODE settings
(native) and the tighter VODE settings used for references. Both use
the numerical Jacobian. Native keeps the burn_cell deck's relative and
absolute species tolerances of 1e-6. Tight uses relative species and
energy tolerances of 1e-8 and absolute species tolerance of 1e-12.
The step budgets are 100,000 for both VODE runs and 3,000 for QSS.
The fixed-temperature test_react grid above uses its own input files.
Do not combine the two sets of native solver results.

| Fixed C/O case | Previous QSS µs | Stride µs | Native VODE µs | Tight VODE µs |
|---|---:|---:|---:|---:|
| aprox13, 0.01 s | 1233 | 551.5 | 537.5 | 1380.5 |
| aprox13, 1 s | 1673 | 738.5 | 835.5 | 2111 |
| aprox21, 0.01 s | 2363 | 1009 | 1293 | 4411.5 |
| aprox21, 1 s | 3025.5 | 1281.5 | failed | 5691.5 |

These four repeat cases used 50/50 C/O at 5 GK and density 1e7 g/cm³.
The candidate is 2.24–2.36 times faster than the previous QSS here.
Native VODE is still faster in the 0.01 s aprox13 case. Its failed
aprox21 integrations are excluded from timing comparisons. Accuracy
targets differ. This study does not establish dominance over VODE.
For example, the self-heating aprox13 helium burn to 0.01 s used
244 RHS evaluations with stride versus 166 with native VODE.

Build using efficiency_clock.patch and follow the timing instructions
in storage.md. Use native and VODE directories pointing at the same
VODE build. Use the following three orders with staged_clock.py for
co1.csv through co3.csv. Repeat with --helium for he1.csv through he3.csv.
Other tests ran concurrently for some of these measurements.

    combined pivot reuse fixed stride VODE native
    native VODE stride fixed reuse pivot combined
    stride combined VODE reuse native pivot fixed

For the isolated repeat table above, restrict networks to aprox13 and
aprox21, omit --helium and use the following orders for repeat1.csv
through repeat4.csv. Run sweep_timing.py with the directory of CSVs.
Reported times are medians across run medians, including only successes.

    combined stride native VODE
    VODE native stride combined
    native combined VODE stride
    stride VODE combined native

## Isolating the fixed-temperature change

The simple variant keeps the original startup arithmetic and pivot
selection. It permits a maximum change of 0.012 in the sum norm and
0.2 times the sum of the mass fraction and its 1e-4 trace offset for each species when
integrator.call_eos_in_rhs is zero. The existing step predictor targets
75% of these limits. All self-heating limits stay unchanged.

Both simple and fused matched all 24,576 original self-heating traces
byte for byte including counts. The [additional network runs](sweep_simple_extra.txt)
matched each other. Only the five split-network fixed-temperature results
changed in those 45 checks relative to combined. The 52 fixed-temperature
endpoints used 28,322 evaluations in simple versus 56,417 previously.
Both simple and fused save a substantial amount of work even though they
give up the small saving from startup reuse.

For the last comparison add simple and fused to the two storage layouts
used for the case and grid scripts. The final timing series uses the same
four isolated cases as repeat, with final1.csv to final4.csv in this order.

    combined simple fused native
    native fused simple combined
    simple native combined fused
    fused combined native simple

The multi series uses --repeated for 100 calls with a total burn time
of 1e-4 seconds. Use multi1.csv through multi3.csv in this order.

    combined simple native VODE
    VODE native simple combined
    native simple VODE combined

Over 100 calls the simple version reduced total evaluations from 1,560
to 1,272 on each aprox network and from 1,661 to 1,319 on iso7. Native
VODE used 2,902, 3,562, 3,888 and 2,516 on aprox13, aprox19, aprox21
and iso7 respectively. Tight VODE failed on the three aprox networks
in this repeated test. Multi timings varied substantially between runs.
Use the work counts for this comparison.

## CUDA and selection

The [first workflow](https://github.com/maximumcats/Microphysics/actions/runs/51675927343)
and [follow-up](https://github.com/maximumcats/Microphysics/actions/runs/51677201430)
use the same CUDA 12.9 sm_80 build and AMReX revision as the
[previous experiment](storage.md). Run cuda_resources.py on the twelve
CUDA job logs to reproduce the [linked kernel results](sweep_cuda.csv).
Every kernel still uses 255 registers. The table lists bytes of stack per
thread for eval_mf / eval_box.

| Network | Previous | Pivot | Reuse | Fixed and stride | Simple and fused | VODE |
|---|---:|---:|---:|---:|---:|---:|
| aprox13 | 9160 / 9440 | 9160 / 9440 | 14344 / 10856 | 14336 / 10832 | 9152 / 9432 | 9424 / 10112 |
| aprox21 | 16808 / 17688 | 16808 / 17688 | 19040 / 17576 | 19032 / 17568 | 16808 / 17688 | 18848 / 19728 |

The startup rewrite increased the main kernel stack on both networks.
Simple keeps the fixed-temperature savings without this regression.
It is the version on research/qss-controller at d2f5f3ac. Fused adds a
different pivot traversal with no additional stack savings. Neither the
compiler reports nor CPU timings establish device throughput.

## Final comparison for the promoted revision

The final series ran later under substantially different host performance
conditions. Compare within this series only. The medians below are in
microseconds. The timing CSV includes the ranges across four runs.

| Fixed C/O case | Previous QSS | Simple | Fused | Native VODE |
|---|---:|---:|---:|---:|
| aprox13, 0.01 s | 5482.5 | 2602.5 | 2225.5 | 2896.5 |
| aprox13, 1 s | 7548.5 | 3292 | 3950.5 | 4042.5 |
| aprox21, 0.01 s | 10087.5 | 3871 | 5161.5 | 5392.5 |
| aprox21, 1 s | 13828 | 5676 | 5469 | failed |

Simple reduced median CPU time by factors of 2.11 to 2.61 relative to
the previous QSS. Its ranges overlap native VODE's in all three cases
where native VODE succeeded. Fused won two comparisons with simple and
lost two, so there is no consistent advantage to changing pivot selection.
The simple version retains the previous self-heating path, including its
performance limitations and its advantages over the wider limits.

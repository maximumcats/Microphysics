# Predicting the next self-heating step

Compare [ab3eab00](https://github.com/maximumcats/Microphysics/commit/ab3eab00)
with e2fd729c. Repeat [the serial warp study](warp.md) with the new hash
in git archive and use controller_summary.csv and controller_events.csv
as output names. These results reuse the original VODE traces. The modified
trace script reproduces both instrumented QSS headers byte for byte.

The controller uses the existing accepted-step history. Scale the previous
step to target 75% of the most restrictive change limit assuming locally
constant rates. Keep the existing growth cap and every rejection check.
Use the same 0.2% temperature limit for damped and midpoint trials.
This adds one scalar to history and no implicit solves. Fixed-temperature
and net-only burns keep their existing controls.

All 24,576 QSS cells succeeded in each version. Values run from baseline
to candidate. Fill estimates use serial CPU traces, with no GPU timings.

| Network and grid | Mean retries | Mean RHS | Step fill | Worst half-L1 |
|---|---:|---:|---:|---:|
| aprox13 deck | 77.6 → 0.9 | 250 → 221 | 20.2 → 22.1% | .00661 → .00493 |
| aprox13 smooth | 232.8 → <0.1 | 567 → 596 | 96.3 → 96.5% | .00346 → .00326 |
| aprox13 hot | 287.6 → 3.1 | 711 → 619 | 46.5 → 64.3% | .00268 → .00211 |
| aprox21 deck | 194.9 → 2.5 | 681 → 693 | 25.7 → 25.0% | .09163 → .02957 |
| aprox21 smooth | 417.8 → 0.2 | 770 → 863 | 97.4 → 97.5% | .00515 → .00477 |
| aprox21 hot | 385.7 → 0.1 | 710 → 728 | 86.3 → 86.8% | .00494 → .00458 |

Mean retries are retry lane events divided by 4096. On hot aprox13,
attempt fill rose from 33.1% to 57.3%. Starting rates are reused on retries,
so fewer attempts need not reduce RHS counts. See [events](controller_events.csv)
and [accuracy](controller_summary.csv).

## Accuracy still limits adoption

On deck aprox21 the relative temperature errors at (14,9,9) and (10,10,4)
fell to 0.30% and 0.23%. A different cell (9,5,11) ends at 1.558 GK versus
1.720 GK in tight VODE, a 9.43% error. Several network rates change form
at 1.5 GK. Trace the crossing and ignition timing before inferring a cause.
Applying only the tighter thermal limit gave 2.15% worst temperature error
but cost 842 RHS calls per cell. A 70% target with a 0.15% temperature cap
also gave 2.15% but cost 968 calls. The predictor changes the sequence of
accepted steps and can amplify individual errors.

For a separate grid repeat the aprox21 deck with the same solver overrides
and append the following arguments to each invocation in warp_run.py.

    n_cell=8 unit_test.dens_min=1.3e5 unit_test.dens_max=7.5e7
    unit_test.temp_min=1.5e8 unit_test.temp_max=1.8e9 unit_test.tmax=1.1e-8

Pair lanes by (i,j,k) directly since warp_report.py assumes 16 cells per
side. All 512 cells finished in both QSS runs and tight VODE. Worst half-L1
fell from .01576 to .00301 and worst relative temperature error from 2.90%
to 1.55%. Mean RHS rose from about 1169 to 1190. Before promotion rerun
the broader network matrix, refresh affected GNU fixtures and profile on GPU.

## Endpoint check at 63767d7d

The [ignition samples](endpoint_ignition.csv) use independent burns from
the same initial state. For each time in ns override unit_test.tmax in
the aprox21 deck and extract cell (9,5,11). Standard is ab3eab00 and
event is 63767d7d. Only the 10 ns endpoint was sampled for event.
The [warp workflow](warp.md) works with either commit. For 63767d7d
use endpoint_summary.csv and endpoint_events.csv as output names.
R marks a starting or endpoint evaluation, E a midpoint evaluation.
The initial RHS adds one further call. Fills retain the original stage
definitions and do not measure the cost of moving evaluations between
stages.

At 9.98 ns the standard and tight VODE runs differ by less than 0.3 MK.
At 9.99 ns they differ by 124 MK. In the 10 ns standard burn a midpoint
step from 9.9637303 to 9.9986539 ns takes T from 1.49858 to 1.50081 GK.
The next accepted step lasts only 0.0000421 ns. The midpoint missed a
rapid acceleration across the threshold.

The new check retries a midpoint step when the fastest endpoint
relaxation time is shorter than the step. It reuses accepted endpoint
rates at the next step and restores starting rates on rejection. This
requires no network-specific temperature or implicit solve.

| Cell (9,5,11) at 10 ns | T (GK) | Half-L1 | RHS |
|---|---:|---:|---:|
| Tight VODE | 1.72041 | 0 | 2964 |
| Predictor | 1.55819 | .029565 | 2547 |
| Predictor with endpoint check | 1.71853 | .000173 | 2642 |

All 24,576 QSS cells finished. In deck aprox21 the check triggered 633
retries in 370 cells. Mean RHS rose from 693.22 to 694.80. Worst half-L1
fell to .01605 at (4,11,8), and worst relative T error to 2.15% at
(9,4,11). Some cells worsened slightly, at most .000149 in half-L1.
The five other grids returned identical temperatures and compositions.
The separate 512-cell grid retained both error maxima and averaged
about 1193 calls. See [summary](endpoint_summary.csv) and
[event counts](endpoint_events.csv). The longer lifetime of the rate
set warrants a fresh CUDA resource comparison before promotion.

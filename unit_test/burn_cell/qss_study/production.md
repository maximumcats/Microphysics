# Standard QSS implementation

The [qss-adaptive branch](https://github.com/maximumcats/Microphysics/tree/qss-adaptive)
contains the replacement solver. Its base is development at 4b901ed5.
Keep this research branch on the old solver because study.py instruments
the original timestep loop by source substitution.

## CPU validation of 092bb5b1

Build burn_cell using COMP=llvm, INTEGRATOR_DIR=QSS, and NETWORK_DIR
set to each of aprox13, aprox19, aprox21 and iso7. The upstream-facing
branch includes check_qss.py for four aprox13 cases.

For the full comparison, use the corresponding inputs_NETWORK deck,
integrator.burner_verbose=1, integrator.call_eos_in_rhs=1,
integrator.ode_max_steps=3000 and unit_test.tfirst=0. Override the
initial state and EOS flag using the case definitions here. For each
network compare the printed final T, added energy, all new mass fractions
and sum of the reported RHS evaluations with these rows:

* matrix.jsonl, feedback, 11 cases from matrix.CASES, one call.
* short_burns.jsonl, quick, 11 cases from short_burns.TESTS, one call.
* repeated.jsonl, quick, three cases from repeated.CASES, 100 calls.

All 100 matched at printed precision. These comparisons establish
agreement with the research method. See the accompanying README for
accuracy against VODE, including the aprox21 electron fraction outlier.

## Multi-cell measurements

Build test_react with COMP=llvm, NETWORK_DIR=aprox13, USE_OMP=FALSE,
USE_MPI=FALSE and the selected integrator. Use inputs_aprox13 with
integrator.burner_verbose=0, integrator.ode_max_steps=3000 and the
following overrides. Use a distinct prefix per run. The old QSS build
used the original driver from 4b901ed5.

| n_cell | unit_test.dens_max | unit_test.temp_max | unit_test.tmax | QSS (s) | old QSS (s) | VODE (s) | max half L1 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 1e7 | 3e9 | 1e-7 | 0.0171 | 0.1301 | 0.0209 | 0.0000804 |
| 4 | 1e8 | 5e9 | 1e-5 | 0.1695 | failed | 0.0117 | 0.00750 |
| 16 | 1e8 | 5e9 | 1e-5 | 6.8266 | failed | 0.4735 | 0.01017 |

Times are the reaction kernel timer reported by test_react. First two
rows use medians of three successful runs. The last row is one run.
Old QSS failed on its first attempt in the two hotter configurations.
Compare Xnew fields in corresponding QSS and VODE plots cell by cell.
The sum of absolute rho_Hnuc differences divided by the sum of absolute
VODE rho_Hnuc was 0.000403, 0.000741 and 0.000365 respectively.
Cellwise relative heating errors can be large near zero. The final
implementation uses the corrector energy directly for very low turnover
single-pair burns to reduce mass subtraction noise.

These are CPU observations. The 18-stage sampling and extrapolation
arrays warrant GPU occupancy and stack testing. The hot grid and weak
reactions remain priorities.

## General network checks

See [general_networks.csv](general_networks.csv) for results on the
qss-adaptive implementation at 0da12cf1. These supersede the single-cell
results above. Use the same commands for the original 100 trajectories.
In addition, use burn_cell with the following network and input settings.

| NETWORK_DIR | Deck or overrides |
| --- | --- |
| ignition_simple | inputs_ignition |
| ignition_chamulak | inputs_ignition_chamulak |
| triple_alpha_plus_cago | inputs_triple |
| rprox | inputs_rprox |
| powerlaw | inputs_ignition with X1=0.8, X3=0.2, network.T_burn_ref=1e9, network.rho_burn_ref=1e9, network.f_act=0 and network.specific_q_burn=1e17 |
| general_null | NETWORK_INPUTS=aprox13.net and inputs_aprox13 |
| subch_simple and he-burn/he-burn-19am | inputs_subch_simple |
| CNO_He_burn | inputs_subch_simple with T=2e8 K, density=1e5, tmax=1 and initial mass fractions 0.70 H1, 0.28 He4, 0.02 C12 |

Use integrator.ode_max_steps=3000 and integrator.burner_verbose=1.
The native run uses one burner call. The fixed run sets
integrator.call_eos_in_rhs=0. The short run uses unit_test.tmax=1e-9.
The repeated run uses 100 calls over the native duration. The zero
run adds unit_test.skip_initial_normalization=1 to the short run.
All QSS runs enabled AMReX traps for invalid, zero and overflow.

The extension uses tighter VODE references with rtol_spec and rtol_enuc
of 1e-8, atol_spec of 1e-12 and ode_max_steps of 100000. Use the analytic
Jacobian for ignition_simple, where numerical differencing failed.
On the local LLVM build, VODE trapped for ignition_simple,
ignition_chamulak, powerlaw and triple_alpha_plus_cago. Their references
were run without traps. The smoke rows verify completion on exactly
absent species and zero heating for general_null. Empty error fields
indicate no comparison. Half L1 measures the full composition difference.

The weighted mass drift guard is empirical. Across the original 44
matrix rows it reduced the largest absolute electron-fraction error
from 0.0181 to 0.00136 at a cost of roughly 26% more RHS calls.
The largest error is now aprox21 warm. In the hydrogen-rich aprox21
deck alone, the error fell from 0.0181 to 0.00021. Direct stepping
alone failed the 3000-step limit on subch_simple. Adapting the forward
sampling window and carrying energy through the extrapolation recovered
that case. Stiff net-rate cases still require substantially more work
than VODE.

## Grid validation of the predictor EOS change

Run serial LLVM double precision builds of unit_test/test_react with
inputs_aprox13 and integrator.ode_max_steps=3000 integrator.burner_verbose=0.
Use the following overrides for n_cell, unit_test.temp_max,
unit_test.dens_max and unit_test.tmax. Set a unique prefix per run.
Compare to VODE with integrator.rtol_spec=1.e-8 integrator.atol_spec=1.e-12
integrator.rtol_enuc=1.e-8 using
`python3 compare_grid.py path/to/test_react.QSS path/to/test_react.VODE n_cell`.
Heating error is the sum of absolute differences in rho_Hnuc divided by
the sum of absolute VODE values. This avoids division by zero in nearly
inert cells and can hide large local relative errors there.

| grid | n_cell | maximum T | maximum density | seconds evolved |
| --- | ---: | ---: | ---: | ---: |
| short | 12 | 3e9 | 1e7 | 1e-7 |
| middle | 8 | 4.25e9 | 5e7 | 1e-6 |
| default | 16 | 5e9 | 1e8 | 1e-5 |

Deferring every predictor EOS inversion until after damping saved 9–10%
of kernel time relative to 0da12cf1. The default grid maximum half L1
rose from 0.01016 to 0.02216, even though its 99th percentile fell
from 0.00464 to 0.00451. The predictor temperature serves as the initial
guess for the next EOS inversion. Small numerical differences can affect
the sampling trajectory. Keep the inversion for stiff sampling.

Results for c345af5b (startup only) follow. See startup_networks.csv for
the 145 burn_cell cases. GNU g++-16 passed the aprox13, rprox,
subch_simple and powerlaw checks in check_qss.py. The grid times below
are local kernel milliseconds, median of three for short and middle,
one run for default. Timed VODE uses default tolerances. Errors use
the separate tighter VODE run described above.

| grid | upstream QSS ms | 0da12cf1 ms | c345af5b ms | VODE ms | upstream max half L1 | c345af5b max half L1 | c345af5b mean half L1 | relative L1 heating c345af5b |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| short | 130.0 | 17.24 | 16.92 | 20.87 | 0.000431 | 0.0000803 | 6.10e-7 | 0.000402 |
| middle | 85.90 | 223.61 | 223.73 | 28.41 | 0.04869 | 0.00871 | 7.05e-5 | 0.000329 |
| default | failed | 6281 | 6267 | 473 | — | 0.01016 | 0.000220 | 0.000365 |

The small short-grid speed difference between the two adaptive builds
needs more repetitions to establish significance. Upstream QSS aborted
on the default grid. The principal win there is completion. VODE retains
a substantial speed advantage on both hotter grids.

## Refresh the draft PR table

The current pr_results.csv is for 31f67ac1. Run the following from the
qss_study directory of the research/qss-mott checkout. Python 3.9+ is
required. To render the stored results without building, run
`python3 pr_summary.py pr_results.csv`.

For new measurements, set SRC to the absolute path of a separate checkout
of the candidate solver. Use the normal AMReX build environment with
AMREX_HOME set. The following Bash commands create isolated burn_cell
directories. Use GNU make (gmake on macOS) and a serial CPU build.

```bash
set -eu
builds=$(mktemp -d)
revision=$(git -C "$SRC" rev-parse --short HEAD)
for net in aprox13 aprox19 aprox21 iso7; do
    target="$builds/$net/QSS"
    mkdir -p "$target"
    cp "$SRC"/unit_test/burn_cell/{GNUmakefile,Make.package,main.cpp,burn_cell.H,_parameters,inputs_$net} "$target/"
    gmake -C "$target" -j4 COMP=llvm USE_MPI=FALSE USE_OMP=FALSE \
        MICROPHYSICS_HOME="$SRC" NETWORK_DIR="$net" INTEGRATOR_DIR=QSS
done
python3 pr_summary.py "$builds/$revision.csv" --builds "$builds" > "$builds/table.md"
cat "$builds/table.md"
```

With GNU builds pass --executable main3d.gnu.ex. The runner uses the
candidate's ordinary QSS defaults and compares to the frozen tight VODE
rows in matrix.jsonl, short_burns.jsonl and repeated.jsonl. Keep network
definitions, decks and physics consistent with those references. A change
to these requires fresh reference runs. Repeated cases measure total RHS
calls over 100 burns and errors in the final reported outputs. The script
fails on missing cases, invalid endpoints or failed executions. Inspect
the CSV and record the tested revision before publishing the new table.
Replace the block between the qss-table markers in the PR description.
Refresh the separate grid timings only when rerunning test_react.

## Simplifying the retry logic

The reference for this comparison is e1d74b4d. The changes keep a single
predictor and corrector for all forward steps. A failed forward pair
halves the sample spacing. A failed projection shortens the target
time, reusing the same samples. Reconstructing increments from the
sample endpoints takes 19 vectors instead of 36 for the history. This
count excludes the separate orthogonalization workspace.

The table records which 5 GK, 10⁷ g/cm³ C/O cases exhausted the solver
or failed to complete in experiments with the same 3,000-step cap.
The 0.01 s and 1 s cases are called mott and relax in matrix.py.

| Experiment | Failed at 0.01 s | Failed at 1 s |
| --- | --- | --- |
| Extend only the last sampled slope | aprox19, aprox21 | aprox13, aprox19, aprox21 |
| Correct the last slope using only the preceding curvature direction | none | aprox13, aprox19, aprox21 |
| Full extrapolation, halve spacing, no wide window | none | aprox19, aprox21 |
| Full extrapolation, halve spacing, retain wide window | none | none |

For the one-direction experiment, the correction used the difference
between the final two second differences, with a squared norm cutoff
of 1e-22. Only the listed cases are used to assess these rejected
variants. The tests establish why the multi-sample calculation and
wide window remain useful pending a future partial-equilibrium method.

For the accepted change, simplified_networks.csv contains all 145 runs.
The first 100 rows were used for the previous PR summary.
The 44 matrix cases used 2,097,487 RHS evaluations versus 4,812,720
before. The 44 short cases increased from 7,147 to 8,762 and the
12 repeated trajectories stayed at 12,130. Peak matrix half L1 dropped
from 0.06493 to 0.02963. Maximum matrix relative energy error rose
from 0.0380 to 0.0769. In the additional short rprox case, the energy
increment was 1.2093e14 erg/g versus 1.6386e14 erg/g in VODE, a 26.2%
underestimate. Its composition half L1 was 0.00146.

The accepted implementation is b65edd3a. The original 100 s
inputs_aprox13_mott deck now runs in CI with integrator.ode_max_steps=3000.
LLVM QSS took 408 steps and 54,752 evaluations, with X(Ni56) = 0.851239
versus 0.850809 in tight VODE. The half L1 error was 0.000499.
GNU g++-16 also passed, at 71,110 evaluations and half L1 0.0000288.
For the VODE reference use the tolerances in check_qss.py and
integrator.ode_max_steps=100000. This comparison tests relaxation
against a time-dependent network solution. No independent NSE solve
was used.

Grid settings match the earlier runs. The times below are median
milliseconds for five runs per build on short and middle and two on
default. Compare only within this session given differences in machine
speed. Mean half L1 on default was 0.000494 with peak error at cell 2550.

| Cells | Max T | Duration | e1d74b4d ms | b65edd3a ms | Previous max half L1 | Current max half L1 |
|---:|---:|---:|---:|---:|---:|---:|
| 1,728 | 3 GK | 10⁻⁷ s | 83.7 | 74.7 | 0.008% | 0.011% |
| 512 | 4.25 GK | 10⁻⁶ s | 1,053 | 1,121 | 0.87% | 1.45% |
| 4,096 | 5 GK | 10⁻⁵ s | 28,257 | 30,701 | 1.02% | 6.50% |

## Predictor and conservation experiments

First, the rate structure, step selection and sample loop were changed
without altering the damping formula. All 145 recorded rows matched
b65edd3a, including the evaluation counts. Next the predictor damping
was applied to its increment before normalization, eliminating a species
loop and an intermediate EOS inversion.

There are two distinct questions about electron fraction. The benchmark
reports the signed endpoint difference from VODE in its CSV and the
maximum absolute difference in its table. For normalized compositions,

    |ΔYe| ≤ (max Z/A − min Z/A) × half L1.

This follows by separating the positive and negative mass fraction
differences. Each group has total absolute mass equal to half L1.
A transfer between two alpha nuclei leaves Ye unchanged. A transfer
from hydrogen to helium changes Ye by half the mass transferred.
For aprox13 and iso7, all Z/A are 1/2, so residual values reflect
numerical precision, including rounding of printed abundances.

The runtime tests have no VODE reference. We varied each check separately
on the hydrogen-rich aprox21 input deck.

| Predictor | Weighted mass check | Charge source check | Half L1 | Absolute Ye error |
|---|---|---|---:|---:|
| b65edd3a | yes | yes | 0.000104 | 0.0000544 |
| b65edd3a | no | yes | 0.042546 | 0.022562 |
| Damped before normalization | yes | yes | 0.000103 | 0.0000530 |
| Damped before normalization | yes | no | 0.000223 | 0.0001163 |

The mass check limits raw drift before renormalization, weighted by
the squared variance of Z/A. The source check compares the actual Ye
change with the starting charge derivative times the interval. That
derivative can vary during the burn, so this is only a local estimate.

At 31f67ac1 the weighted mass check remains and the separate charge
source test is removed. Compare predictor_networks.csv to
predictor_with_charge_check.csv. Nine rows changed across aprox21,
subch_simple and he-burn-19am. Across the original 100 cases with Ye
data, maximum absolute Ye error increased from 0.000988 to 0.00120.
Maximum half L1 remained 0.02852. All 145 cases completed in each run.
The 100 s aprox13 CI case gave X(Ni56) = 0.85034 and half L1 = 0.000545
in LLVM. Both LLVM and GNU passed all four CI configurations.

The following serial grid comparisons use the earlier inputs. Work is
the mean RHS count per cell printed by test_react. Concurrent build
activity made wall times unreliable in this session.

| Cells | Max T | Duration | Previous RHS/cell | Current RHS/cell | Previous max half L1 | Current max half L1 |
|---:|---:|---:|---:|---:|---:|---:|
| 1,728 | 3 GK | 10⁻⁷ s | 7 | 7 | 0.011% | 0.011% |
| 512 | 4.25 GK | 10⁻⁶ s | 403 | 396 | 1.45% | 1.08% |
| 4,096 | 5 GK | 10⁻⁵ s | 1,480 | 1,480 | 6.50% | 6.45% |

## Local tolerance checks

Run the checker from a candidate burn_cell build directory with its
input decks and EOS table. Set QSS_STUDY to the absolute path of this
directory in the research checkout. Use the matching network name and
executable for each build.

```bash
python3 "$QSS_STUDY/check_qss.py" ./main3d.gnu.ex aprox13
```

The checker also supports rprox, subch_simple and powerlaw. It resolves
its VODE references and the analytic powerlaw input relative to the
script, so no test files need to be copied into the candidate checkout.

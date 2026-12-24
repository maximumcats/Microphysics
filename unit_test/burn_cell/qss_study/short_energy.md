# Short self-heating burns with explicit QSS

Apply doubled.patch to 35e967e3. It includes the [bounded workspace](workspace.md) and changes only integration/QSS/actual_integrator.H. The alternative smallstep.patch applies to the same base. These are independent research patches.

## Diagnosis

For a pure helium iso7 burn at 3 GK, density 10⁶ g/cm³ and duration 10 µs, the first trial has h times the fastest relaxation rate near 10¹⁴. The first accepted step produces about 1.14e−6 of carbon by mass. Carbon grows to about 6.93e−5 by the end of the bounded run. The fastest rate keeps midpoint evaluation disabled throughout, while the 1e−4 abundance floor allows large relative changes in newly produced species. The first-order update underestimates the energy release by 5.21%.

Reducing the floor to 1e−6 got the discrepancy down to 0.63% in 87 calls. Reusing the midpoint rates for a full step starting from the original composition (smallstep.patch) overshot by 3.58% in 21 calls. This mixes a flux evaluated at the midpoint with damping over the whole interval.

## Candidate

For a self-heating step with active damping, first take the ordinary QSS step. If its total absolute mass fraction change is at most 1e−4, take two half steps from the same starting state. The first half uses the same rates. The second evaluates the rates at the intermediate state. Extrapolate the composition as twice the two-half-step result minus the full step. Normalize and recompute energy. Keep the full step if extrapolation violates the negative abundance bound. Failed substeps or energy checks trigger the ordinary timestep retry. There is no coupled solve.

This is Richardson extrapolation of a first-order step. Stiffness and changes in active directions can invalidate the leading error model. The threshold is empirical. The extrapolation has no independent error test or second check of the individual species change limit. The extra burn states and additional EOS and projection work need consideration before upstreaming. Fixed-temperature, net-only and nonstiff paths retain their previous updates.

## Results

The bounded results are in staged_cases.csv, which was reproduced exactly in the workspace study. All variants finished all 100 cases. Errors below are maximum absolute relative errors in energy release against the saved VODE references.

| Suite | Bounded error | Doubled error | Bounded sweeps | Doubled sweeps | VODE sweeps |
| --- | ---: | ---: | ---: | ---: | ---: |
| Main, 44 | 0.712% | 0.704% | 33,470 | 33,914 | 104,613 |
| Short, 44 | 5.207% | 0.749% | 3,241 | 3,736 | 7,479 |
| Repeated, 12 | 0.113% | 0.0106% | 14,765 | 22,800 | 70,161 |

The four one-second C/O results and sweep counts matched exactly. All 25 additional split-network cases completed. Some results worsened slightly, including native rprox composition. The 52 fixed-temperature grid cases were not rerun for these variants.

Against a tighter independent VODE run, the 10 µs iso7 discrepancy dropped to 0.0028% in 21 calls. Across five durations from 2 to 50 µs on each of iso7 and aprox13, all ten absolute energy discrepancies decreased. The largest remaining discrepancy was 1.12% on aprox13 at 20 µs. The aprox13 composition error at 50 µs increased slightly. See short_helium.csv for all endpoints.

## Repeat

Follow staged.md for separate builds of each variant and VODE. Run progress_cases.py per network for both variants and concatenate the CSVs retaining one header. Run lean_extra.py for doubled with the five split networks from staged.md. The summary script skips the unmeasured grids for these two experiments.

    python3 progress_summary.py staged smallstep doubled
    python3 short_helium.py iso7 "$VODE" "$BOUNDED" "$DOUBLED"
    python3 short_helium.py aprox13 "$VODE13" "$BOUNDED13" "$DOUBLED13"
    python3 staged_clock.py "$CLOCK" --helium VODE bounded doubled

The helium comparison takes paths to untimed burn_cell directories. It uses 1e−16 absolute species and 1e−10 relative species and energy tolerances for VODE. The timing command uses efficiency_clock.patch builds and the usual timing reference of 1e−12 and 1e−8 respectively. Compare paired timings within short_clock.csv. The methods use different accuracy budgets.

The 10 µs iso7 burn took 191 µs CPU with step doubling versus 23 µs bounded and 234 µs VODE. At 50 µs the corresponding times were 433, 82 and 325 µs. The accuracy improvement is expensive despite the modest number of rate evaluations. A priority for future tests is reducing work for small steps whose projected increments vary slowly.

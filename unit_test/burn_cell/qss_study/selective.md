# Selective correction for self-heating QSS burns

Apply either fluxgate.patch or heatgate.patch directly to 35e967e3. Both contain the [bounded workspace](workspace.md) and the explicit [step doubling experiment](short_energy.md). Only integration/QSS/actual_integrator.H changes.

## Selection rule

Keep the ordinary QSS step when its projected rate is nearly constant. The species variant (fluxgate) compares the proposed full-step composition increment with the last **accepted** increment scaled to the same time interval. It requests the two-half-step correction when

    sum(abs(dX - (dt / previous_dt) * previous_dX)) > 0.01 * sum(abs(dX))

The energy variant (heatgate) uses the analogous scalar comparison with the specific energy increment, saving NumSpec − 1 reals of history. Net heating can obscure opposing flows and subtracting nearly equal internal energies can lose precision. Both tests use endpoint differences after normalization and compare against the last accepted state, including any earlier correction. Neither requires an extra reaction evaluation. Rejected trials never overwrite the history.

The rule applies only where the doubled experiment would try a correction, on stiff self-heating steps with total composition displacement at most 1e−4. The first step of each burn has no history and takes the ordinary update. This matters for repeated short burns. A 1% rate-change threshold is a heuristic, not a local error guarantee. The nonstiff midpoint update, fixed-temperature integration and net-only fallback remain unchanged.

## Comparison

The bounded baseline reproduces staged_cases.csv. All numbers below are total reaction sweeps and maximum absolute relative energy deviations from the saved VODE endpoints.

| Suite | Bounded | Doubled | Select by species |
| --- | ---: | ---: | ---: |
| Main, 44 | 33,470 / 0.712% | 33,914 / 0.704% | 33,726 / 0.712% |
| Short, 44 | 3,241 / 5.207% | 3,736 / 0.749% | 3,496 / 0.758% |
| Repeated, 12 | 14,765 / 0.113% | 22,800 / 0.0106% | 14,796 / 0.113% |

The repeated suite regains the original cost and loses most of the extra accuracy from always correcting. For example, aprox13 needs no additional correction in the repeated helium case. In the separate 10 µs iso7 helium burn the energy discrepancy is 0.108% for the species rule versus 5.21% for bounded and 0.0028% for doubled against the tighter reference. Across the ten helium endpoints in selective_helium.csv the species variant is slightly worse than bounded at 2 µs on aprox13. At 20 µs on aprox13 its error is 1.16%, larger than the maximum in the 44 short cases.

## Repeated helium timing

The test calls the burner 100 times over 100 µs, with logarithmically spaced endpoints, starting at 3 GK and 10⁶ g/cm³. Times are CPU milliseconds for the entire sequence. Each call uses four trials starting from its incoming state. The timer sums matching trial indices over the sequence and reports the median of the three totals after discarding the first. It excludes driver startup and output.

| Network | Tight VODE | Bounded | Doubled | Species | Energy |
| --- | ---: | ---: | ---: | ---: | ---: |
| aprox13 | 17.77 | 5.87 | 14.84 | 6.77 | 6.46 |
| iso7 | 10.71 | 3.55 | 9.54 | 4.12 | 3.79 |

Compare timings within the same run. Very short single calls are noisy. Neither timing nor accuracy data establish an equal-error speedup over VODE. GPU resource use remains unmeasured.

## Reproduction

Follow staged.md and short_energy.md for the builds. The CLI labels below correspond to separate directories in the timing tree. Use progress_cases.py for each network and variant and combine the rows retaining a single header. For the additional split networks use lean_extra.py with the species variant. The 52 fixed-temperature grid cases and net-only networks were not rerun in this study.

    python3 progress_summary.py staged doubled fluxgate heatgate
    python3 short_helium.py "$NET" "$VODE" "$BOUNDED" "$DOUBLED" fluxgate="$SPECIES" heatgate="$ENERGY"
    python3 staged_clock.py "$CLOCK" --helium VODE bounded doubled fluxgate heatgate
    python3 staged_clock.py "$CLOCK" --helium --repeated VODE bounded doubled fluxgate heatgate

For short_helium.py run iso7 and aprox13 with paths to their untimed burn_cell directories. This comparison uses the tighter 1e−16 absolute species tolerance and 1e−10 relative tolerances. The timing scripts use the standard 1e−12 and 1e−8 VODE reference settings.

## Decision

Keep the species comparison as the working candidate. Both variants completed the 100 standard cases and matched the four original one-second nickel endpoints and sweep counts. The energy variant used 33,712, 3,480 and 14,818 sweeps in the three suites, with essentially identical worst errors. It is a viable storage-saving alternative, but the species comparison directly measures the change being corrected and covers nearly energy-neutral composition changes. All 25 additional split-network tests completed with the species comparison, including repeated rprox at 1,410 sweeps versus 2,295 for doubled. Its half L1 there increased from 1.75e−7 to 5.92e−7.

The strongest timing result is for repeated burns. A single 50 µs iso7 burn still uses 65 sweeps versus 67 for doubled and took 521 µs versus 319 µs in this run. Do not assume a general speedup. Consider remaining correction costs and GPU storage before proposing this as an upstream default.

# Resolving thermal feedback in explicit reaction progress QSS

Apply staged.patch to 35e967e3. This candidate retains the sparse reaction storage and net-only fallback in lean.patch, plus the shared damping estimate from progress.patch. All integrator changes are in actual_integrator.H. There is no equilibrium solve.

## Why take a midpoint?

When every reaction has h times its relaxation rate below 0.05, the QSS projection loop is empty and the original increment is forward Euler. This can severely delay thermal runaway. In this regime with self-heating enabled, take a half step, evaluate the reactions again, then advance from the original state with those midpoint rates. Reject and halve the step if the corrected temperature changes by more than 0.2%. Each additional sweep counts, including on rejected steps. Fixed-temperature cases and steps with active relaxation keep the original single sweep.

The switch uses the fastest reaction at the starting state, so even a fast trace channel can suppress the extra evaluation. This is an experimental heuristic. The midpoint evaluation also adds a second reaction buffer. Thermal neutrino cooling and energy conversion still use the existing energy update. No claim of second-order accuracy for the coupled system is implied.

### Thermal sensitivity

On ignition_chamulak with the native step duration, the first-order update delivered 42.29% too little energy. Lowering the fractional temperature cap from 2% to 0.02% still left a 6.07% discrepancy after 1,701 calls. Explicit midpoint with a 0.2% cap reduced this to 0.735% in 534 calls versus 278 for tight VODE. Across 100 successive calls the final discrepancy fell from 26.37% to 0.293%.

The pilot sweep in staged_thermal.csv used the lean implementation. For the thermal rows vary max_temperature_change in update_energy. For midheat rows always use the half-step and midpoint pair on self-heating steps, enforcing the same temperature cap on both stages. These runs use the lean_extra.py native and repeated configurations without diagnostic RHS calls. The staged candidate applies the tighter cap only on the full midpoint step.

## Reproduction

Use the progress.md build recipe, substituting staged.patch. Run progress_cases.py and progress_grid.py for each of the four small networks, concatenating like CSVs with one header. For timing use the efficiency_clock.patch builds in CLOCK/NETWORK/staged and CLOCK/NETWORK/VODE. Run the extra split networks without diagnostic RHS checks. The four net-only builds are unchanged from lean.patch and their results are in lean_extra.txt.

    python3 staged_clock.py "$CLOCK"
    python3 lean_extra.py "$ROOT" ignition_chamulak ignition_simple triple_alpha_plus_cago powerlaw rprox

The latter prints the columns described in lean.md. The timing test covers fixed-temperature C/O. It does not measure the extra midpoint cost in self-heating burns.

## Results and tradeoffs

Run python3 progress_summary.py to compare all three experiments. The staged variant completed all 100 cases and reproduced the original 52 fixed-temperature grid rows exactly, including 1,276 sweeps on the hot dense aprox21 case. The 44 main burns used 33,470 sweeps against 30,937 in the original prototype and 104,613 in VODE. The maximum half L1 was 0.003431. Short burns grew from 1,836 to 3,241 sweeps. Their peak composition error dropped from 0.000835 to 0.000402, while the peak relative energy discrepancy remained 5.21%.

All 25 additional split-network checks completed. Staging has a real cost. On the native ignition_simple and powerlaw decks the candidate used 4,357 and 2,132 calls versus 2,233 and 329 for VODE. A useful next test is whether the midpoint can be limited to steps with appreciable thermal feedback. The absolute CPU times varied substantially across sessions, so compare paired rows within staged_clock.csv. These timings use different accuracy targets and CPU builds only.

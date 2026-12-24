# Explicit QSS damping along reaction directions

This CPU experiment asks whether a shared alpha pool can relax cheaply enough to follow silicon burning through nickel production. Apply [progress.patch](progress.patch) to 35e967e3. It changes only integration/QSS/actual_integrator.H. The experiment uses reaction metadata and split fluxes on iso7, aprox13, aprox19 and aprox21. The existing net-only path needs to be restored before general use.

## Algorithm

Start with the explicit molar increment x = h Σ νᵢ(fᵢ − bᵢ). Each pair supplies a signed stoichiometric direction ν and a row g approximating the sensitivity of the restoring flux. For each reactant use −f and for each product use b, multiplied by the larger of the kinetic exponent and absolute stoichiometric coefficient, divided by the molar abundance with a floor of 1e−40. This is a heuristic for effective rates.

1. Initialize vᵢ = νᵢ for pairs with h gᵢ·νᵢ ≥ 0.05.
2. Pick the largest positive remaining k = gᵢ·vᵢ, skipping near-dependent directions below 1e−10 of their original speed. Stop if h k < 0.05. Write u = vᵢ.
3. For each remaining j, subtract s u from vⱼ with s = (gᵢ·vⱼ)/k. This keeps later corrections from changing the fast coordinate just selected, even when both reactions consume helium. Add max(0, s gⱼ·u) to k_eff, initialized to k.
4. Damp only the component u (gᵢ·x)/k of x by the existing QSS factor 1 / (1 + z alpha(1/z)), z = h k_eff. Continue for at most NumSpec directions.

All rates come from the starting state. There is no implicit timestep, Newton iteration or equilibrium solve. The oblique projections have elimination-like costs and use dense scratch space proportional to NumRates × NumSpec. One initial RHS sets the timestep. Each new state costs one full reaction sweep. Retries halve h, reusing fluxes but repeating the projections, so CPU timing matters.

The first-order step replaces the predictor-corrector. It limits total absolute mass fraction change to 0.006 and each absolute change to 0.1 (X + 0.0001). These empirical bounds control displacement and provide no local error estimate. Negative values below −1e−10 or mass drift above 1e−7 trigger retries before normalization. The same settings apply throughout. The fractional bound reduced the aprox21 native deck absolute electron fraction discrepancy from 0.00461 to 0.00172.

## Reproduction

Keep this study directory and its JSONL references on the research branch. Use a separate source checkout at 35e967e3 with the patch applied. Build in fresh burn_cell directories per network and integrator with AMReX configured. For example, from unit_test/burn_cell run the following with NET and METHOD set to the network and QSS or VODE.

    make -j4 COMP=llvm NETWORK_DIR="$NET" INTEGRATOR_DIR="$METHOD"

Keep main3d.llvm.ex, inputs_NETWORK and helm_table.dat together in ROOT/NETWORK/METHOD. From the study directory run the following for each NET and concatenate like CSVs retaining one header.

    python3 progress_cases.py "$ROOT" "$NET"
    python3 progress_grid.py "$NET" "$ROOT/$NET/VODE" "$ROOT/$NET/QSS"

For the diagnostic repeat progress_cases.py after building QSS with -DCHECK_PROGRESS_RHS. It compares every reconstructed species derivative with the native split RHS within 1e−12 of gross turnover plus a tiny floor. The duplicate helium slot in He3_He4_H1_to_2He4 follows the native first-match convention. This checks agreement with the implementation, without establishing physical correctness of the slot convention.

For timing also apply efficiency_clock.patch to both builds. Use CLOCK/NETWORK/proof for timed QSS and CLOCK/NETWORK/VODE for timed VODE.

    python3 progress_clock.py "$CLOCK"
    python3 progress_vode.py "$CLOCK"

Times measure burner CPU only, resetting the state for four trials and reporting the median of the last three. Both timed iso7 builds omit explicit floating point traps because the VODE reference trapped. Grid runs omit traps only on iso7 VODE. The numerical VODE comparison uses species and energy relative tolerances 1e−8 and species absolute tolerance 1e−12. The additional comparisons use a tight analytic Jacobian or looser numerical tolerances 1e−5 and 1e−9. Nonzero process exits are recorded as failed. These are different accuracy budgets.

## Measurements

One second of 50/50 C/O at fixed 5 GK and density 10⁷ g/cm³. CPU times in ms. The first number in each pair is the prototype and the second is tight numerical VODE.

| Network | RHS sweeps | CPU ms | Final Ni56 |
| --- | ---: | ---: | ---: |
| iso7 | 1329 / 3094 | 0.780 / 1.346 | 0.95043 / 0.95047 |
| aprox13 | 1253 / 2582 | 1.833 / 2.120 | 0.84944 / 0.85023 |
| aprox19 | 1250 / 3867 | 3.230 / 4.337 | 0.46285 / 0.46324 |
| aprox21 | 1250 / 4865 | 3.540 / 6.145 | 0.46225 / 0.46264 |

Looser numerical VODE took 0.951 ms on aprox13 here, almost twice as fast as the prototype. See progress_clock.csv and progress_vode.csv for both stop times and unsuccessful comparisons. An equal-error timing study is still needed.

All 100 cases in progress_cases.csv completed and returned identical reported results with the extra RHS check enabled, apart from evaluation counts. The 44 main cases used 30,937 sweeps against 104,613 VODE evaluations. The largest half-sum of absolute mass fraction differences was 0.00345 on the aprox21 deck. The largest relative energy discrepancy was 0.712% in the main matrix and 5.21% on a short iso7 helium burn. The 12 repeated cases use 100 successive calls each. Columns dE and dT are relative differences and dYe is absolute signed change versus the reference.

All 52 extra fixed-temperature comparisons in progress_grid.csv completed. The largest composition discrepancy by the same measure was 0.00189 on aprox13 at 6 ms. These are independent endpoints, not a trajectory or an independent NSE calculation. CPU feasibility on small split networks leaves GPU storage, accuracy control, general network support and behavior on larger networks open.

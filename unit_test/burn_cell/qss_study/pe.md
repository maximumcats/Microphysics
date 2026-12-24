# Single-capture partial equilibrium

Compare predictor_networks.csv (35e967e3) with pe_networks.csv (633c2e40)
using the burn_cell procedure in production.md. Run both revisions with
the same LLVM settings, 3000 outer steps and floating-point traps. Use
the matching network species order when assigning 50% C12 and 50% O16.
The relax case uses fixed 5 GK, density 1e7 g/cm³ and a single 1 s burn.
Composition error is half the sum of absolute mass fraction differences
from the stored VODE reference. Compare the reports with
`diff predictor_networks.csv pe_networks.csv`. Seven rows change out of
145, including three rprox cases with slightly higher RHS counts.

Median CPU seconds for five whole burn_cell processes per variant,
including initialization, measured as child user plus system time on
macOS. Some runs overlapped other testing. Treat timings as indicative.
The extra individual rate evaluations are excluded from the RHS counts.

| relax | QSS | PE |
|---|---:|---:|
| aprox13 | 0.675 | 0.674 |
| aprox19 | 1.731 | 1.351 |
| aprox21 | 1.386 | 1.019 |
| iso7 | 0.682 | 0.676 |

In aprox13 at t = 0.98879 s the Si28, S32, Ar36, Ca40 and Fe52
alpha captures accounted for 14.7%, 38.1%, 19.3%, 6.0% and 18.3%
of turnover. For each pair divide product mass number times the sum
of forward and reverse molar fluxes by the sum of all mass fraction
loss rates. The 90% single-pair criterion leaves this case alone.
Independent sequential equilibrium corrections in an earlier experiment
gave only 0.048 Ni56 versus 0.343 for VODE at 0.01 s. A shared
alpha correction must also respect the heavy nuclei shared by adjacent
links. Test the whole cluster residual and Ni56 trajectory before
considering a default change.

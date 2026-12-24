# QSS branch validation

The [qss-progress implementation](https://github.com/maximumcats/Microphysics/tree/e2fd729c) is based on 35e967e3. Use it directly without applying any study patches. It combines the [reaction projections](progress.md), [bounded workspace](workspace.md) and [selective step doubling](selective.md). The implementation lives in integration/QSS/actual_integrator.H. There are no experimental mode flags or changes to networks/rhs.H.

The reaction update separates rate construction, directional damping, trial validation, and the choice of correction. Rejected trials reuse the original rate set and only accepted steps update the composition history. Both self-heating corrections share the half step. Net-only code no longer carries dead split-rate sampling branches. The single-step CI case explicitly selects dt_init_fraction=1 so it can attempt the full interval within its one-step budget.

## CPU validation

Use progress_cases.py, progress_grid.py and lean_extra.py with the directory layout in progress.md and lean.md. The following outputs matched the saved rows exactly at the reporting precision. This checks preservation of the experimental results, not independent physical accuracy.

| Suite | Comparisons | Reference file |
| --- | ---: | --- |
| Matrix, short and repeated | 100 | fluxgate_cases.csv |
| Fixed-temperature grid | 52 | staged_grid.csv |
| Other split networks | 25 | fluxgate_extra.txt |
| Net-only networks | 20 | lean_extra.txt rows for general_null, CNO_He_burn, subch_simple and he-burn/he-burn-19am |

For CPU timings build with efficiency_clock.patch, using progressci as the QSS executable directory. Run python3 staged_clock.py "$CLOCK" VODE progressci. See consolidated_clock.csv for medians and ranges. The one-second 50/50 C/O burn at fixed 5 GK and density 10⁷ g/cm³ gave the following results. VODE uses the tight numerical-Jacobian reference from progress.md. Error targets differ. Looser VODE can be faster.

| Network | QSS ms | VODE ms | QSS sweeps | VODE evaluations | QSS / VODE final Ni56 |
| --- | ---: | ---: | ---: | ---: | ---: |
| iso7 | 0.806 | 1.362 | 1329 | 3094 | 0.95043 / 0.95047 |
| aprox13 | 1.748 | 2.100 | 1253 | 2582 | 0.84944 / 0.85023 |
| aprox19 | 2.825 | 4.262 | 1250 | 3867 | 0.46285 / 0.46324 |
| aprox21 | 3.421 | 5.673 | 1250 | 4865 | 0.46225 / 0.46264 |

## Fork validation

The [compiler workflow](https://github.com/maximumcats/Microphysics/actions/runs/51649547733) uses the same integrator as e2fd729c before comment and formatting edits. It captures GNU output and builds the CUDA test_react driver. The [separate GNU regression workflow](https://github.com/maximumcats/Microphysics/actions/runs/51649964164) checks the consolidated branch including the refreshed burn_cell outputs.

Both Ubuntu regression jobs passed. All four CUDA 12.9 builds succeeded targeting sm_80. The AMReX test_react driver calls do_react from ParReduce. Inspect the linked launch_global entries for the ValLocPair<int, burn_t> reduction using cuobjdump --dump-resource-usage. Exclude the final reduction kernel and device helper functions. Stack sizes are bytes per thread. Registers are per thread and shared memory is bytes per block.

| Network | Integrator | eval_mf stack | eval_box stack | Registers | Shared |
| --- | --- | ---: | ---: | ---: | ---: |
| aprox13 | QSS | 15,832 | 16,312 | 255 | 5,552 |
| aprox13 | VODE | 9,424 | 10,112 | 255 | 5,552 |
| aprox21 | QSS | 34,976 | 35,856 | 255 | 7,280 |
| aprox21 | VODE | 18,848 | 19,728 | 255 | 7,280 |

Use the linked workflow's raw job logs or cuobjdump output to reproduce cuda_resources.csv. For example

    python3 cuda_resources.py aprox13:QSS:q13.log aprox13:VODE:v13.log aprox21:QSS:q21.log aprox21:VODE:v21.log

These are static compiler reports. No kernel was timed on a GPU. The QSS eval_mf stack is 1.68 times VODE on aprox13 and 1.86 times VODE on aprox21. The second reaction set and saved burn states used by the thermal corrections are candidates for reducing peak storage. Measure each change with the same linked kernels. The earlier replay experiment in workspace.md illustrates the cost of replacing arrays with repeated projections.

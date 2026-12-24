# Reducing reaction workspace

Use bounded.patch for the next experiment. Apply it directly to 35e967e3. It changes only integration/QSS/actual_integrator.H. The baseline is staged.patch applied separately to the same commit.

The staged version reserves a reaction record, an active index and a vector of NumSpec reals for every rate. Many rates enter only through postprocessing. The bounded version uses one compile-time predicate for counting and constructing directions, so the allocation tracks exactly the reactions eligible to contribute. It still evaluates the required intermediate rates. There is no cutoff on the number of active directions, change to the damping model or new runtime control.

## Storage

| Network | Species | Rates | Eligible directions | Dense bytes before | Dense bytes bounded | Dense bytes replay |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| iso7 | 7 | 11 | 10 | 616 | 560 | 392 |
| aprox13 | 13 | 34 | 17 | 3536 | 1768 | 1352 |
| aprox19 | 19 | 61 | 32 | 9272 | 4864 | 2888 |
| aprox21 | 21 | 68 | 35 | 11424 | 5880 | 3528 |

Dense storage counts only the direction array with eight-byte reals. Its row count is Rates::NumRates, reaction_set_t::capacity or min(NumSpec, capacity), respectively. Each reaction_set_t also saves 136 bytes per omitted record on the tested CPU build. These are source array sizes. Compiler stack layout, the second reaction set for midpoint steps, intermediate rate caches and GPU local memory need separate measurement.

The alternative replay.patch keeps only the selected directions. It rebuilds each candidate from sparse stoichiometry, applying all earlier projections in order. This repeats work both for pivot selection and for the combined damping estimate. It also needs selected indices, speeds and a temporary direction. A sweep counter cannot capture that cost.

## Reproduction

Use the build and reference instructions in staged.md with the corresponding patch. Run progress_cases.py for both variants, progress_grid.py for bounded, and compare the combined CSVs against staged_cases.csv and staged_grid.csv. Use lean_extra.py with the bounded builds for the nine extra networks in lean.md. Compare the split networks with staged_extra.txt and the net-only rows with lean_extra.txt. Net-only correctness and compilation are the goal here. Their cost does not enter the choice between projection implementations.

For timing build all three with efficiency_clock.patch in separate directories and run

    python3 staged_clock.py "$CLOCK" staged bounded replay

Each method uses the same four-trial procedure as progress.md. Timings can vary with host load. Use the paired measurements to identify large regressions.

## Regression results

Both versions reproduced all 100 staged_cases.csv rows exactly at the reported precision. Bounded also reproduced all 52 staged_grid.csv rows and the 25 staged_extra.txt rows. The 20 net-only rows matched lean_extra.txt on general_null, CNO_He_burn, subch_simple and he-burn/he-burn-19am. This includes native, fixed-temperature, short, repeated and initially zero-abundance checks. The null network returned zero energy in every case. Unchanged results are referenced directly to avoid duplicating data.

## Energy refinement

Run python3 workspace_energy.py "$ROOT" with the bounded QSS and original VODE builds in ROOT/NETWORK/METHOD. This varies the species absolute tolerance and both relative tolerances for VODE. A subdivision count above one caps the internal step at the burn duration divided by that count. The QSS tolerance settings stay at their deck values. The two checks target the largest apparent short-burn energy discrepancies on the net-only and split interfaces.

The short CNO energy difference of 5.14% is sensitive to the VODE reference. Tightening VODE alone changes the energy from 2.64716e9 to 2.51111e9 erg/g. The most refined VODE run gives 2.5111608e9 versus 2.5111581e9 for default QSS, a relative difference near 1.1e−6.

For the 10 microsecond iso7 helium burn, VODE remains near 7.8299e13 erg/g when tightened to 1e−16 absolute species tolerance. The most stringent VODE run failed. Default QSS gives 7.4222e13. A maximum step of one sixty-fourth of the interval raises this to 7.7771e13, reducing the discrepancy from 5.21% to 0.67%. This is an unresolved QSS accuracy issue. The smaller step is a diagnostic only.

## Timing decision

On the one-second aprox13, aprox19 and aprox21 burns, replay used 4.0, 5.6 and 6.5 times the bounded CPU time with identical RHS counts. Bounded varied from 11% faster on iso7 to 16% slower on aprox13 versus staged. The main gain is smaller storage with unchanged results. The benchmark is CPU only.

# Adaptive explicit QSS experiments

## Short self-heating burns

Run `python3 short_burns.py` for offline checks. To repeat, run
`python3 matrix.py` first, then `python3 short_burns.py WORK` using its
printed build directory. This writes short_burns.jsonl and short_burns.csv
under WORK. The saved JSON lines include all final mass fractions and the
elapsed nanoseconds inside burner(), including solver diagnostic output.

The matrix driver enables `study.quick=1` for feedback runs. If the initial
total destruction rate times the requested duration is at most 0.001 and
the duration is within ode_max_dt, try one explicit predictor-corrector
pair over the whole burn. In addition to the regular checks, require the
absolute predictor-corrector difference for every initially trace species
to stay within atol_spec. Failure restores the ordinary initial step and
subdivision count. The trial uses one iteration of the retry budget.

The trace check matters. In the initial experiment without this check,
a 100 microsecond helium burn at 3 GK and density 1e6 g/cm^3 underestimated
the energy release by about 94% on iso7. Newly produced species were initially
below the relative error test threshold. All 24 longer carbon, helium and
oxygen tests (10 and 100 times the short duration) now use multiple steps.

Across the 44 short tests the largest errors against tighter VODE were
0.0000163 in half L1, 4.08% in energy and 0.000455% in temperature. The
5% energy check in short_burns.py is an empirical regression threshold.
The longer cases informed the guard, so further independent validation
is needed, particularly for consecutive burns and weak reactions.

For the 12 shortest carbon, helium and oxygen cases the quick path took
two RHS calls versus 36 with ordinary startup. Median observed times
were 25.8 microseconds for quick QSS, 75.3 for ordinary startup and
64.0 for VODE using the input deck tolerances. These are single observations
per case, with other network tests running concurrently. They include I/O
and do not measure application throughput. The mixed and hot cases needed
145 to 410 QSS calls and generally ran slower than deck VODE. Only the
20 base cases include deck VODE and ordinary startup timings.

## Successive burns on evolving compositions

Run `python3 repeated.py` to check repeated.jsonl, or pass the matrix build
directory to run the experiment again. Each of the four networks evolves
the carbon/oxygen, helium and oxygen cases to 100 times the short duration
using 100 successive calls. burn_cell uses logarithmically spaced output
times from 1% of the total duration to the endpoint. Density stays fixed.
There is no hydrodynamic evolution between calls.

| Method | Total reported RHS calls | Summed burner time (ms) | Max relative energy error |
| --- | ---: | ---: | ---: |
| Quick QSS | 12,130 | 24.4 | 0.293% |
| Ordinary startup QSS | 43,200 | 64.3 | 0.262% |
| Deck VODE | 27,356 | 36.1 | 20.8% |

The reference uses tighter VODE settings with the same 100 calls. The
largest difference between this reference and a single tight VODE call
was 0.413% in energy. Quick QSS differed from the single-call reference by
at most 0.494%. The deck VODE outliers were the aprox19 and aprox21 oxygen
cases. These relative errors measure small energy increments. Solver RHS
accounting conventions can differ, especially for Jacobian construction.

Quick QSS finished 922 of 1,200 calls with one explicit pair. Its observed
summed time was lower than deck VODE on nine trajectories. Deck VODE was
faster for helium on iso7, aprox13 and aprox19. Timing caveats above apply.
Absolute timings and speed rankings need confirmation in an application
with diagnostic output disabled.

## Cross-network feedback controller

Run `python3 check_matrix.py` here to check the saved endpoints and regenerate
the comparison in a temporary directory. Run `python3 matrix.py` to build
LLVM CPU versions of burn_cell and repeat the experiment, then pass the
printed work directory to `python3 check_matrix.py`. The scripts use the local
AMReX build environment. Only temporary copies of QSS are instrumented.

The **feedback** variant in advance.H retains QSS production and destruction
updates with one corrector. It damps the predictor for rapid destruction,
checks predictor and corrector agreement and estimates the electron-fraction
error against the starting weak source. Failed samples trigger finer explicit
substeps before reducing the outer step. A nearly stationary sample can
trigger wider sampling to resolve slow changes before extrapolation.
Projected states have additional mass and charge checks before acceptance.
For self-heating, the controller uses the actual composition change and
neutrino losses to update energy, calls the EOS and limits temperature and
energy changes. There is no implicit ODE solve or partial equilibrium step.

Each network uses the same controls for fixed-temperature and self-heating
burns. See CASES in matrix.py for the initial states. The native deck repeats
the helium case for aprox13 and iso7, giving 42 distinct network/state tests.
The paired column uses the earlier experimental controller described below.
The outer step cap is 3000. VODE uses tighter tolerances and retried the
aprox21 helium and carbon runs with its analytic Jacobian.

| Network | Paired completed | Feedback completed | Worst feedback half L1 error |
| --- | ---: | ---: | ---: |
| aprox13 | 11/11 | 11/11 | 0.0145 |
| aprox19 | 7/11 | 11/11 | 0.0326 |
| aprox21 | 4/11 | 11/11 | 0.0346 |
| iso7 | 6/11 | 11/11 | 0.0599 |

In matrix.csv, tv is half the sum of absolute mass fraction differences from
VODE. dNi and dYe are signed absolute differences, dT and dE are signed
relative differences. The largest absolute nickel error was 0.0519 (iso7
warm). The largest temperature and energy errors were 1.57% and 6.05%.
The hydrogen-rich aprox21 deck still underestimated Ye by 0.0181. Local
charge checks do not guarantee accuracy over a whole burn.

The predictor-corrector discrepancy is a running maximum. Rejecting a
sample immediately when it crosses tolerance saved 14.9% of feedback RHS
calls across these 44 runs (5,193,316 to 4,417,748 versus commit 52a8c167).
Reported endpoints and outer-step counts were unchanged.

A rejected extrapolation may be retried at a shorter outer interval with
exactly the same forward samples. Within one outer step, advance.H saves
the sampled compositions, increments and final sampled state. Reuse requires
a projected retry with the same stride and subdivision count. This fixes
all sampling times since the starting state, time and turnover are unchanged.
The projections, filter and acceptance tests are recomputed for the new
endpoint. The cache is local to this CPU experiment and increases stack use.

Against 1cec848d, reuse cut another 558,576 RHS calls (12.6%), bringing the
total to 3,859,172 and the median to 29,348.5. All reported abundances,
temperatures, energies, outer-step counts and projection counts matched.
The feedback columns direct, ordinary and wide count inner updates in
accepted direct, projected and wide projected trajectories respectively.
Their sum is 1,600,202 out of 1,922,560 attempted updates. The reused column
counts 279,288 additional updates avoided on retries, including retries
that subsequently failed. These are work counts, not timings.

The current version also shares the initial split RHS with the first
predictor on each attempt. The saved_rhs column counts skipped evaluations.
This removed another 42,728 calls from the 44 feedback runs for a total of
3,816,444 (median 28,883), with identical printed endpoints to 782e6c62.
The iso7 cool case took 2,205 outer steps, 276,505 attempted inner
updates and 540,886 calls, down from 965,047. Relaxing direct discrepancy
limits fourfold caused the aprox21 deck to exceed the Ye regression limit,
so the original limits remain in place.

In a separate trial, reducing wide_stride from 32 to 8 in advance.H caused
both aprox19 and aprox21 to hit the 3000-step cap on the one-second relax
test. A different trial shortened ordinary samples to cap subdivisions at
16 while retaining the inner step size for projected samples. The iso7
cool case hit the step cap and total calls rose to 4,715,761 before caching.
Neither change is enabled.

Count retries and sampling when evaluating cost. These checks establish
endpoint behavior only. The regression limits in check_matrix.py are
empirical and do not establish convergence, speedup or production readiness.
The controller was developed on the aprox networks. The final settings were
also tested on iso7 without retuning.

## Earlier fixed-temperature aprox13 experiment

This CPU experiment replaces the temperature and elapsed-time schedule with
a spacing computed from the current reaction network. It uses the unmodified
QSS predictor and corrector for every forward step. The outer controller and
the explicit extrapolation are experimental. Production integrators are
unchanged. VODE runs separately as a reference.

## Choosing the sampling interval

At the start of a proposed interval H, call the split QSS RHS once. In mass
fraction units, let L_i be the nonnegative destruction flux of species i.
The network turnover frequency and sampling interval are

    omega = sum_i L_i = sum_i X_i k_i
    h_target = B / omega

B is dimensionless. The sum weights each destruction rate by the abundance
it acts on. A very fast trace species need not dominate. Conversely, a nearly
balanced forward and reverse pair can make a large contribution even when
the net RHS is almost zero. The controller sees this activity before the
QSS update damps it. It uses no isotope identities, temperature fit, burn
clock, equilibrium constraint or data from the reference solution.

The frequency is evaluated at the initial composition of each large step.
It is held fixed during retries. A floor of 1e-40 per second handles zero
turnover. This is a heuristic scale, not a local truncation error estimate.
The weighting depends on the network's production/destruction decomposition.

## Forward update

1. If H fits in 18 sampling intervals, cover it with evenly spaced QSS
   steps no longer than h_target. No extrapolation is needed.
2. Otherwise, record 18 consecutive increments with spacing h_target.
   Each interval uses one stock QSS predictor-corrector pair, or two
   consecutive half steps in the paired variant. Both halves advance
   physical time. Neither is a fixed-point iteration.
3. For index i starting at one, form independent linear predictions
   P_i = X_i + (H/h_target - i) d_i, with d_i the recorded increment.
   A single slope can amplify fast transients. Use consecutive increment
   differences to measure curvature. Orthogonalize curvature differences
   relative to the last curvature using modified Gram-Schmidt, discarding
   directions below 1e-11. Apply the same vector operations to differences
   of the predictions. Use the resulting paired vectors to remove the
   corresponding curvature components from the last extrapolation.
   Only completed forward stages enter this combination. The method never
   iterates on an unknown endpoint or solves a Jacobian system.
4. Halve H and retry from the old state for invalid stages, excessive
   predictor-corrector discrepancy (0.03 direct, 0.15 projected), negative
   or nonfinite projected abundances, or a projection changing any X by
   more than 0.20 (X + 1e-4) from the burst endpoint. The discrepancy test
   uses the deck's atol_spec to select species. There are at most 60 trials
   and growth is capped at 1.5. Reducing H eventually removes extrapolation
   and shortens the direct steps.
5. Normalize projected states. Compute nuclear energy from the accepted
   composition change and subtract thermal neutrino losses at fixed
   temperature. The energy quadrature differs from stock QSS. There is no
   temperature feedback in these experiments.

## Comparing variants

| Method | B | QSS steps per sample |
|---|---:|---:|
| fine | 1.0 | 1 |
| adaptive | 1.4 | 1 |
| coarse | 2.0 | 1 |
| paired | 1.4 | 2 |

The names fine and coarse refer to the target spacing. Changing it also
changes which slopes are filtered, so accuracy and work need not vary
monotonically. Pairing tests shorter QSS steps while retaining the same
nominal span for slope estimation. Shorter steps attenuate the physical
increment less when k_i h is large.

## Results

The main comparison uses equal carbon and oxygen, density 1e7 g/cm³ and
5 GK. Seven independent burns use different stopping times. Six more end
at 0.01 and 1 s with one change at a time (4.5 GK, 5.5 GK or 1e8 g/cm³).
The table gives Ni56 mass fractions at 5 GK and 1e7 g/cm³.

| Time (s) | VODE | adaptive | paired | adaptive RHS calls | paired RHS calls |
|---:|---:|---:|---:|---:|---:|
| 0.0001 | 0.02207 | 0.02343 | 0.02281 | 2,941 | 5,014 |
| 0.001 | 0.07807 | 0.07134 | 0.07541 | 4,391 | 22,717 |
| 0.01 | 0.34273 | 0.31612 | 0.33757 | 10,152 | 36,694 |
| 0.1 | 0.73114 | 0.68779 | 0.71337 | 16,987 | 41,975 |
| 1 | 0.85022 | 0.83565 | 0.84364 | 18,949 | 42,922 |
| 100 | 0.85081 | 0.85081 | 0.84999 | 54,445 | 49,388 |

At 100 s, the paired run used 519 accepted intervals including 344
projections, with 24,434 actual QSS step attempts. VODE used 1,111 RHS
calls. Pairing cost less on this long burn because it needed fewer intervals.
The opposite was true across the whole suite.

The validation runs use conditions held back during method selection.
Each mixture was integrated to 0.0001, 0.01, 0.1 and 1 s.

| T (GK) | Density (g/cm³) | Initial C12 | Initial O16 |
|---:|---:|---:|---:|
| 4.75 | 3e7 | 0.30 | 0.70 |
| 5.25 | 5e6 | 0.70 | 0.30 |

Maximum errors relative to VODE and total work follow. TV is half the sum
of absolute mass fraction differences. Ni errors are absolute fractions.
The energy metric uses relative error in the net energy release.

| Set | Method | Finished | Max TV | Max Ni error | Max energy error | RHS calls |
|---|---|---:|---:|---:|---:|---:|
| Original | adaptive | 13/13 | 0.05142 | 0.04947 | 1.04% | 247,774 |
| Original | paired | 13/13 | 0.02435 | 0.02347 | 0.49% | 444,698 |
| Held out | adaptive | 8/8 | 0.06382 | 0.06326 | 1.10% | 113,615 |
| Held out | paired | 8/8 | 0.03463 | 0.03428 | 0.57% | 212,737 |

The largest held-out Ni error occurs at 4.75 GK after 1 s. Paired gives
0.82730 and VODE gives 0.86158. Transfer to the iron group still lags.
The paired setting is the more accurate starting point. The single-step
setting is cheaper in aggregate. These results do not establish a wall-time
advantage or an accuracy guarantee for trace species.

A separate restart check advances the main problem in seven successive
calls ending at powers of ten from 1e-6 to 1 s. Paired ends at 0.843536
Ni56 versus 0.843640 in one call. Adaptive ends at 0.833264 versus 0.835650.
This checks sensitivity to restarting the controller at fixed temperature.
Self-heating, other networks and GPU execution remain untested.

## Reproduction

Tested with Microphysics 4b901ed5, AMReX 26.12-50-g9f4dc561796f, LLVM,
double precision, aprox13, screen5, Helmholtz and the
[Mott deck](../inputs_aprox13_mott). From this directory with AMREX_HOME
set and GNU make and clang++ available, run

```sh
python3 summarize.py
python3 study.py
```

The first command validates and summarizes the included results.csv and
holdout.csv. The second builds fresh burn_cell executables in a printed
temporary directory and writes logs, both tables and restarts.csv there.
Pass that directory to summarize.py to check a fresh run. The script
inserts [advance.H](advance.H) into a scratch copy of the existing trial
loop, so it depends on the source layout at the tested revision.

In the CSV files, steps counts accepted outer intervals and attempts includes
retries. micro_steps counts individual QSS predictor attempts, including
both halves and rejected trials. calls includes the initial RHS, one turnover
measurement per interval, and the predictor and corrector evaluations. It
excludes filtering arithmetic and separate cooling calls. VODE counts come
from burn_cell. h_min and h_max describe sample spacing in projected steps
before subdivision. peak_drift measures projected mass error before final
normalization. Intermediate QSS stages already normalize internally. An
exit code of zero indicates completion only.

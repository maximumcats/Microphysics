# QSS work and trajectory screen

The call ratio is a diagnostic. Compare successful trajectories against
the same tight VODE reference from matrix.jsonl. Count failed burns
separately and inspect nickel, energy, electron fraction and composition.
The ratio excludes individual PE rate lookups, VODE linear algebra and
other per-call costs. A lower ratio can accompany a wrong solution.

## Reproduction

Start with combined.patch applied to deb2d189 as described in combined.md.
Use a separate scratch checkout for each of the following CPU patches.
Each applies on top of combined.patch. Leave unused environment variables
unset. Run burn_cell with TRACE=1 and both PE modes enabled. Use the
four fixed-temperature cases from combined.md on all four networks.
Write stdout and stderr to RUNS/MODE/NETWORK/pr-CASE-1.log and run
`python3 efficiency.py RUNS > efficiency.csv`. The mixboth baseline
also includes the other seven matrix cases per network.

* efficiency_slope.patch disables widening with NARROW=1 for all seven
  configurations. slfine, slsmall, slsingle and slclip reorthogonalize
  the curvature basis (ORTHO=1) with FLOOR=1e-15 except slsmall at
  1e-13. slsingle and slclip set ONE=1 to use one pair per sample.
  slclip also sets NEG=1e-7 for the negative endpoint tolerance.
  sllean, sltiny and slmedium use ONE=1 without reorthogonalization
  and cover only mott and relax. sltiny and slmedium set NEG=1e-8
  with HIST=8 and HIST=12 respectively.
* efficiency_outer.patch uses the net displacement of a block of
  accepted steps after dropping the first step. Extrapolate along that
  displacement with positivity and total movement bounds. Leave room for
  another QSS step. Set LIMIT=0.02. The (BLOCK, GAIN) settings are (4,4)
  for obsteady, (3,10) for obquick and (8,8) for oblong. The last report
  column measures how much simulated time these extra jumps covered.
* efficiency_pred.patch checks the first predictor-corrector discrepancy
  but samples a trajectory of damped QSS predictors. prdfull uses this
  on all projected steps, prdonce also sets ONE=1, and prdwide sets
  WIDE_ONLY=1 to restrict it to the widened pass. Direct steps retain
  the original corrector.

## Outcomes

The narrow-window tests failed 32 of 88 burns and the block jumps
failed 9 of 48. Even successful jumps could cost more because the
subsequent QSS steps shrank. Skipping most correctors in the first
pass produced a particularly misleading result. At 10 ms in aprox19,
prdfull took 20,537 calls versus 2,710 in VODE but returned 10.11%
nickel versus 18.43%. The iso7 cool error reached 63.45%.

Only prdwide completed all 16 common cases among the new configurations.
It cut total calls from 1,274,362 to 1,073,919, with a median ratio
of 16.72 in both versions. The one-second aprox13 composition error
rose from 1.03% to 2.11%. Keep the combined PE baseline for now.

## CPU measurement

Apply efficiency_clock.patch to the burn_cell test for all builds.
Use one executable per network and solver in ROOT/NETWORK/VODE,
ROOT/NETWORK/combo and ROOT/NETWORK/pred. Each directory includes
inputs_NETWORK and helm_table.dat. Run
`python3 efficiency_clock.py ROOT > efficiency_clock.csv`.
Each test restores the original burn state for four calls, discards
the first timing and reports median, minimum and maximum process CPU
seconds around burner. Startup and EOS table loading are excluded.
The QSS research header prints one timer line per burn. Tracing and
ordinary burner verbosity are off. Plain uses the combined executable
with both PE paths disabled. Both and wide enable both PE paths.
VODE is the tight reference. deck_vode uses the deck tolerances with
the same high step ceiling. Both use the deck's Jacobian choice.

The 16 matched cases have mean composition error 1.066% for combined PE
and 1.128% with the wide predictor. Maximum absolute relative energy
error increases from 3.45% to 3.62%. Both versions have a maximum
absolute electron-fraction difference of about 0.0012. These are CPU
research patches with runtime experiment switches and apply only to
the tested split-rate networks. The CSV keeps failures with empty
accuracy and ratio fields.

The additional deck_vode rows use each deck's tolerances for the same
overridden 5 GK fixed-temperature C/O state, not the deck's native
initial conditions. In aprox19 the 10 ms run reported a convergence
failure at 0.004424 s and the one-second run exhausted the 100,000
step ceiling at 0.244 s. Retain the tighter VODE comparison throughout.
These failures do not establish a general issue with the solver.
The aprox21 one-second deck-tolerance run also failed at 0.103 s.

| One-second burn | Tight VODE CPU s | Combined PE CPU s | Wide predictor CPU s | Wide predictor / VODE calls | Wide predictor / VODE CPU |
|---|---:|---:|---:|---:|---:|
| aprox13 | 0.00886 | 0.1207 | 0.1320 | 12.7 | 14.9 |
| aprox19 | 0.02035 | 1.5751 | 1.1611 | 52.7 | 57.1 |
| aprox21 | 0.02875 | 1.3216 | 1.0171 | 40.8 | 35.4 |

CPU timings are specific to the local LLVM CPU builds and machine load.
Compare ratios within this run. The results give no evidence that faster
per-call execution will compensate for the number of QSS samples on CPU.

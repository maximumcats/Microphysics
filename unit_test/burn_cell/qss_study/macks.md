# Fixed-stage MACKS experiments for self-heating

Keep the controller at 06737ae6. The [experimental branch](https://github.com/maximumcats/Microphysics/commit/9391c348)
removes the dense projection workspace and uses a predictor and one
explicit residual correction. It fails the difficult burns. No change
to rhs.H or the net-only fallback.

## Method

This tests a truncation of the residual iteration in
[Morii & Shima, equations 22–24](https://pmc.ncbi.nlm.nih.gov/articles/PMC7721717/).
Published MACKS iterates toward an implicit endpoint. Here every successful
attempt uses exactly two stages with no convergence loop. For a starting
rate F0, predicted rate Fp, frequency k, step h and a = alpha(1/(hk)),
the predictor increment is p = h F0 / (1 + a h k). The corrected increment is

    p + (h ((1-a) F0 + a Fp) - p) / (1 + c a h k).

Use the existing rational alpha approximation. Rebuild composition from
the starting state and recompute energy and EOS for each stage. Keep
the controller's composition and thermal limits and next-step predictor.
A negative abundance below -1e-10 or mass defect at least 1e-7 rejects
the trial before normalization, except where noted. Rejections reduce h.

* diagonal uses species derivatives and initial loss divided by mass
  fraction, with c = 1.
* relaxed uses c = 2 in the correction only. This tends to half strength
  for very stiff species and retains full strength for slow species.
* normalized is relaxed with a looser pre-normalization mass limit of 1e-4.
* progress applies the update to each net reaction flux with c = 1 and
  the controller's unprojected directional relaxation rate. Scatter each
  corrected extent with its signed stoichiometry.
* refreshed also averages initial and predicted frequencies in the
  progress corrector.
* shared raises the progress frequency to at least the largest sum of
  relaxation contributions at any participating species.

## Results

[All 560 rows](macks_results.csv) cover the same 80 self-heating cases
per method across iso7 and aprox13/19/21, with 3000 steps per integration.
Error is half the sum of absolute mass fraction differences against tight
VODE. The 0.01 cutoff is a descriptive diagnostic. Maxima exclude failures,
so a small maximum paired with many failures can be misleading.

| Method | Completed | Completed above 0.01 | Worst completed error |
|---|---:|---:|---:|
| controller | 80 | 0 | .003396 |
| diagonal | 62 | 0 | .000081 |
| relaxed | 62 | 0 | .000119 |
| normalized | 74 | 4 | .163216 |
| progress | 64 | 0 | .000911 |
| refreshed | 65 | 0 | .000881 |
| shared | 80 | 16 | .811893 |

[Hot aprox13](macks_hot.csv) starts at 5 GK, 1e7 g/cm³, equal carbon
and oxygen, for 1e-4 s. Tight VODE gives X(Ni56) = .08054. The controller
gets .07971 with 1214 RHS calls. At 30000 steps both strict species variants
reach only 2.38% of the requested time. Loosening the mass limit allows
completion but gives .01187 nickel. Progress finishes in 9517 steps
(19035 RHS calls) with .05915 nickel. Refreshing the frequency barely
changes that result. Shared finishes in 720 steps with .00496 nickel.

## Why the pair test is insufficient

Run macks_pair.py for the analytical exponential weight without stage
guards, with h = 1. At equal forward and reverse rates of 1000, the
isolated A ⇌ B imbalance amplification is .998 for diagonal and about
-.00050 for relaxed. Reaction progress captures the exact decay to
roundoff. For A ⇌ B → C, start with equal A and B and no C. Set the slow
rate to .01. Exact C is .00498751, independent progress gives .00497508
and shared gives .00000999. The fast B turnover suppresses the slow
outgoing flux even though the fast reaction starts balanced. This
illustrates a mechanism for freeze-out. It does not establish the cause
of every network failure. A follow-up should preserve slow fluxes while
relaxing the coupled imbalance.

## Repeat

Use serial LLVM builds and AMReX 9f4dc561796f. Build control from
06737ae6 and each experimental variant from 9391c348 in separate
scratch trees. For each variant set the compile-time line
`constexpr auto method = relaxation::progress;` in
integration/QSS/actual_integrator.H to the corresponding enum value.
The first four variants were run before adding the two extra controls
normalized and refreshed. The arithmetic of those four is unchanged.

Build in unit_test/burn_cell with NETWORK_DIR=NET INTEGRATOR_DIR=QSS
COMP=llvm USE_MPI=FALSE USE_OMP=FALSE. Put main3d.llvm.ex, inputs_NET
and helm_table.dat under ROOT/METHOD/NET/QSS. Use method name controller
for the control. Run the following from this study directory, repeating
the first command for each method and network.

    python3 progress_cases.py ROOT/METHOD NET > ROOT/METHOD/NET.csv
    python3 macks_report.py ROOT > macks_results.csv
    python3 macks_hot.py ROOT controller progress shared diagonal relaxed normalized refreshed > macks_hot.csv
    python3 macks_pair.py

The hot diagnostic retries only failed integrations with the larger
budget. The suite summary filters out fixed-temperature checks. No GPU
timing was attempted after these accuracy failures.

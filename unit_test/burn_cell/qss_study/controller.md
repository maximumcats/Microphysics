# Sampling costs near equilibrium

Apply cluster_totals.patch to 35e967e3, then controller.patch to the
same scratch checkout. Follow cluster_totals.md for builds and cases.
Use TRACE=1 REFRESH=1 NET_TOTALS=1 BAL=0.001 LIMIT=4 for all five runs.
Store logs in RUNS/ctlVARIANT/NETWORK/pr-CASE-1.log and run
`python3 controller_cost.py RUNS > controller_cost.csv`.

| Variant | Extra environment settings |
|---|---|
| control | none |
| fast | FAST=1 |
| short | FAST=1 STAGES=8 |
| half | FAST=1 STAGES=12 |
| narrow | FAST=1 WIDE=1 |

FAST skips reconstructing and subtracting selected individual reaction
fluxes at intermediate rate evaluations. They cancel algebraically in
the net conserved totals, although floating-point rounding affects the
subsequent trajectory. Only use FAST with NET_TOTALS. STAGES and WIDE
apply during active PE only. WIDE=1 skips the second sampling window.
The research header uses CPU-only environment controls. Leave unused
flags unset. Use stages between 3 and 18 and wide stride between 1 and 32.

Each cost line records the starting time, accepted duration, PE group
count, internal RHS calls including retries, failed sampling attempts,
target cuts, final stride and whether extrapolation was used. The
reported overall count includes the initial RHS per step. A wide step
here means a step accepted with stride greater than one. Classification
is by final stride, so its cost includes the original narrow samples.
Individual rate evaluations are outside the RHS count.

## Results

Control took 1,500,834 calls over twelve burns at 1.22% mean composition
error. The eight-stage variant saved 4.4% but increased the mean to
2.03%. Twelve stages gave 1,497,472 calls and 1.33% mean error.
For the aprox13 10 ms case, twelve stages took 28,260 calls at 0.47%
error, compared with 36,328 calls at 0.74% for control.

In the aprox19 one-second control, 310 wide steps consumed 378,820
calls. In aprox21, 307 consumed 375,154. None used alpha PE. The
narrow pass costs 71 calls and the wide pass costs 1,151 more because
each reuses the initial RHS. Under 2% of calls were in alpha PE in each
of these burns. This limits the gain from optimizing alpha PE alone.

## Sampling without PE

Use ordinary QSS from 35e967e3 for this separate sweep. Each setting
is an independent build or an equivalent CPU-only runtime substitution.

* winN sets qss_wide_stride to N. For win1 bypass the widening condition
  entirely to avoid retrying an identical window.
* subN leaves the stride at 32 and replaces the forward substep count
  with `stride == 1 ? 2 : N`. This preserves the nominal window length
  and changes the internal step size. Sampling retries can shorten it.

Use matrix.py cases mott, relax, deck, cool and warm on aprox13,
aprox19, aprox21 and iso7, using the native deck with EOS calls for deck.
Use the same 3000-step cap and traps. Save output under
RUNS/VARIANT/NETWORK/pr-CASE-1.log and run
`python3 sampling.py RUNS > sampling.csv`. Compare against
predictor_networks.csv. The longer windows above stride 32 were screened
on the aprox19 and aprox21 one-second cases.

* depthN uses sampling_depth.patch against 35e967e3 with DEPTH=N.
  Keep stride 32 and 32 substeps. Only the widened pass uses fewer
  intervals. Test depths 8, 12 and 16 on aprox19 and aprox21 relax.
  The ordinary pass always uses 18 intervals.

The complete sweep uses win1/4/8/16 and sub2/4/8/16 on all five cases.
The one-second aprox19 and aprox21 screens also cover win24/28/40/64/128/256.
Stride 28 saves 16% on aprox19 but costs 4% on aprox21. Stride 16 fails
both within 3000 steps. Stride 64 completes both but takes more work.
The wider window is essential for these slow changes and can be skipped
when the target interval is too short to accommodate it.

## Trajectory check

Use cluster_history.py as in cluster_totals.md with FAST=1 STAGES=12
and the controller executable for the patched directory. Leave TRACE
unset. The three-run alternating whole-process CPU medians on aprox13
were 2.062 s for QSS and 2.069 s for this variant at 10 ms, then 2.078 s
and 2.045 s at 1 s. These runs overlapped other tests. Startup costs
dominate and the differences are too small to claim a CPU speedup.

Across nine independent stop times for the standard aprox13 burn, this
variant lowered mean half-L1 from 1.66% to 0.79% and total RHS calls
from 284,688 to 253,806. It improved composition at every stop time.
The cool aprox13 case regressed from 0.29% with the previous PE scheme
to 1.56%, versus 1.40% with ordinary QSS. This is a trajectory result
for a single initial composition and thermodynamic state. It does not
establish a general speedup or justify changing the production branch.

## Wide interval count

Of 178 ordinary sampling trials, 22 exhausted the 3000-step budget.
Eight wide intervals failed both long aprox19 and aprox21 burns and
twelve increased work. Sixteen reduced calls from 498,240 to 481,439
and 468,895 to 420,540 respectively. The aprox19 half-L1 improved
from 0.077% to 0.067% and aprox21 rose from 1.948% to 1.965%.
This two-case screen requires broader validation before adoption.

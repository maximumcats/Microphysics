# Evolving conserved alpha-chain totals

Apply cluster_totals.patch to a scratch checkout of 35e967e3 instead of
shared_alpha.patch. This CPU research patch targets fixed-temperature
aprox13, aprox19 and aprox21. Build and run as in shared_alpha.md using
the four matrix cases, storing unpatched QSS logs under diag. Run
`python3 shared_alpha.py RUNS --totals > cluster_totals.csv`.
The report includes 12 control and 168 experimental runs.

## Algorithm

Select balanced alpha captures as in shared_alpha.md. Build each connected
chain from the reaction metadata. For each chain store the molar abundance
of all its heavy nuclei in its lightest member's slot. Store free alphas
plus the alphas bound relative to those lightest members in the alpha slot.
Scale both by the slot mass number so their sum still represents mass.
Project the remaining rates onto these same variables. QSS advances,
samples and extrapolates the reduced variables. Individual species are
reconstructed only for RHS evaluation and at the accepted endpoint.

At the initial free alpha abundance compute the normalized equilibrium
weights along each chain from the ratios of adjacent capture rates.
The log-alpha derivative of a normalized weight is the weight times
the difference between its index and the chain mean index. Divide the
alpha budget discrepancy by the free abundance plus the sum of each
chain's molar total times its index variance. Apply this single tangent
correction to the weights and free alpha abundance. Reject shifts of
magnitude 0.1 or more and negative abundances. The weights and activation
mask are frozen over each outer step. No iteration or matrix solve occurs.
The recorded drift measures reconstruction alone, before normalization.
It does not measure cumulative mass error from QSS sampling.

## Reproduction

Variant names encode an optional refresh prefix, gross or net and the
two numeric settings LIMIT and BAL. Set REFRESH=1 to recompute the first
sample RHS on the reconstructed composition. Set NET_TOTALS=1 for net
to cancel opposing gains and losses on the aggregate variables before
QSS damping. Otherwise leave the corresponding environment variable unset.
Use the same three LIMIT and BAL pairs as shared_alpha.md with each of
the four flag combinations. Also test (16, 0.001), (64, 0.001) and
(16, 0.0001) on aprox13 without REFRESH.

The lowest mean half-L1 error across the 12 common cases occurred with
refreshnet-4-0.001. This is an exploratory selection on the same data.
The mean fell from 1.51% to 1.22% while RHS calls increased from
1,480,437 to 1,500,834. Calls exclude individual PE rate evaluations.
On macOS the median of five alternating whole-process CPU measurements
for aprox13 at 10 ms was 0.658 s for QSS and 0.678 s for this variant.
At 1 s the medians were 0.672 and 0.677 s. Startup is included.

For independent endpoint comparisons run
`python3 cluster_history.py VODE_DIR QSS_DIR PATCHED_DIR > cluster_history.csv`
with the three aprox13 burn_cell directories containing main3d.llvm.ex,
the deck and EOS table. Each burn starts from the same initial state.

The selected variant reduced composition error at all nine endpoints,
including seven additional stop times. It still underproduces Ni56 by
2.64 percentage points at 0.3 s. Keep this as a research patch until
it demonstrates a cost benefit and passes self-heating tests.

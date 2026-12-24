# Shared alpha experiment

The CPU research patch applies to 35e967e3, independently of the
single-capture PE prototype. Apply with git apply in a scratch checkout.
Build unit_test/burn_cell for QSS with LLVM and each of aprox13, aprox19
and aprox21. Use the unpatched revision as the control. This is an
experiment for these split-rate networks and fixed temperature only.

Use the four cases mott, relax, cool and warm in matrix.py, the network's
inputs file, tfirst=0, nsteps=1, integrator.call_eos_in_rhs=0,
integrator.burner_verbose=1, integrator.ode_max_steps=3000 and floating
point traps. Override temperature, density, tmax and all mass fractions
in network order. Save combined output in
`RUNS/variant/network/pr-case-1.log` including failed burns.
Run `python3 shared_alpha.py RUNS > report.csv` from this study directory.
The reference is the VODE row in matrix.jsonl. The CSV includes failures.

## Variants

Use diag for the control. For experimental runs the directory name is
a prefix followed by avg or shared and then -LIMIT-BAL. Set these two
environment variables to the numeric suffixes. Set AVERAGE=1 for avg.
Leave all unused flags unset. Test (4, 0.01), (100000, 0.01) and
(4, 0.001). LIMIT caps the sampling interval multiplier. BAL is the
initial relative flux mismatch threshold. Require at least ten relaxation
times and over 90% of gross turnover in eligible alpha captures together.
Hold the selected groups and restoration coefficients fixed for the
outer step, recomputing removed fluxes at each sampled state.

* No prefix restores after prediction, correction and extrapolation.
* end sets END_ONLY=1 to restore just at the outer endpoint.
* check sets END_ONLY=1 and CHECK=1 to enforce 1% residual balance.
* stagecheck sets CHECK=1 alone.

Only aprox13 was run with prefixes. The checks use (4, 0.01) only.
The default variant is shared-4-0.01. These are adaptations of the
restoration rule to the QSS sampler, not a reproduction of Guidry's
entire integration scheme. See https://arxiv.org/abs/1112.4738 section 6.

## Findings

For avg, each reaction predicts its own equilibrium extent from the
same composition. Average the proposed changes for each species and
renormalize. For shared, normalize the equilibrium weights within each
connected heavy chain at the current alpha abundance. Correct log alpha
to first order by dividing the missing bound alpha abundance by free
alpha abundance plus the sum of chain heavy abundance times chain index
variance. Apply the same linear correction to the heavy species.
No nonlinear iteration is used. The peak drift measures the absolute
sum of mass fraction changes from restoration alone before renormalizing,
including retries within accepted outer steps. It excludes QSS drift.

In aprox13 at 10 ms, the shared correction conserves mass to roundoff
but overproduces nickel even with the residual check. Both stage methods
improve the 1 s composition at higher cost. The final state alone misses
the inaccurate trajectory. Restoring only at outer endpoints often
exhausts the step budget. Keep ordinary QSS as the production candidate.

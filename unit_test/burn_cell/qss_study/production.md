# Standard QSS implementation

The [qss-adaptive branch](https://github.com/maximumcats/Microphysics/tree/qss-adaptive)
contains the replacement solver. Its base is development at 4b901ed5.
Keep this research branch on the old solver because study.py instruments
the original timestep loop by source substitution.

## CPU validation of 092bb5b1

Build burn_cell using COMP=llvm, INTEGRATOR_DIR=QSS, and NETWORK_DIR
set to each of aprox13, aprox19, aprox21 and iso7. The upstream-facing
branch includes check_qss.py for four aprox13 cases.

For the full comparison, use the corresponding inputs_NETWORK deck,
integrator.burner_verbose=1, integrator.call_eos_in_rhs=1,
integrator.ode_max_steps=3000 and unit_test.tfirst=0. Override the
initial state and EOS flag using the case definitions here. For each
network compare the printed final T, added energy, all new mass fractions
and sum of the reported RHS evaluations with these rows:

* matrix.jsonl, feedback, 11 cases from matrix.CASES, one call.
* short_burns.jsonl, quick, 11 cases from short_burns.TESTS, one call.
* repeated.jsonl, quick, three cases from repeated.CASES, 100 calls.

All 100 matched at printed precision. These comparisons establish
agreement with the research method. See the accompanying README for
accuracy against VODE, including the aprox21 electron fraction outlier.

## Multi-cell measurements

Build test_react with COMP=llvm, NETWORK_DIR=aprox13, USE_OMP=FALSE,
USE_MPI=FALSE and the selected integrator. Use inputs_aprox13 with
integrator.burner_verbose=0, integrator.ode_max_steps=3000 and the
following overrides. Use a distinct prefix per run. The old QSS build
used the original driver from 4b901ed5.

| n_cell | unit_test.dens_max | unit_test.temp_max | unit_test.tmax | QSS (s) | old QSS (s) | VODE (s) | max half L1 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 1e7 | 3e9 | 1e-7 | 0.0171 | 0.1301 | 0.0209 | 0.0000804 |
| 4 | 1e8 | 5e9 | 1e-5 | 0.1695 | failed | 0.0117 | 0.00750 |
| 16 | 1e8 | 5e9 | 1e-5 | 6.8266 | failed | 0.4735 | 0.01017 |

Times are the reaction kernel timer reported by test_react. First two
rows use medians of three successful runs. The last row is one run.
Old QSS failed on its first attempt in the two hotter configurations.
Compare Xnew fields in corresponding QSS and VODE plots cell by cell.
The sum of absolute rho_Hnuc differences divided by the sum of absolute
VODE rho_Hnuc was 0.000403, 0.000741 and 0.000365 respectively.
Cellwise relative heating errors can be large near zero. The final
implementation uses the corrector energy directly for very low turnover
single-pair burns to reduce mass subtraction noise.

These are CPU observations. The 18-stage sampling and extrapolation
arrays warrant GPU occupancy and stack testing. The hot grid and weak
reactions remain priorities.

## General network checks

See [general_networks.csv](general_networks.csv) for results on the
qss-adaptive implementation at 0da12cf1. These supersede the single-cell
results above. Use the same commands for the original 100 trajectories.
In addition, use burn_cell with the following network and input settings.

| NETWORK_DIR | Deck or overrides |
| --- | --- |
| ignition_simple | inputs_ignition |
| ignition_chamulak | inputs_ignition_chamulak |
| triple_alpha_plus_cago | inputs_triple |
| rprox | inputs_rprox |
| powerlaw | inputs_ignition with X1=0.8, X3=0.2, network.T_burn_ref=1e9, network.rho_burn_ref=1e9, network.f_act=0 and network.specific_q_burn=1e17 |
| general_null | NETWORK_INPUTS=aprox13.net and inputs_aprox13 |
| subch_simple and he-burn/he-burn-19am | inputs_subch_simple |
| CNO_He_burn | inputs_subch_simple with T=2e8 K, density=1e5, tmax=1 and initial mass fractions 0.70 H1, 0.28 He4, 0.02 C12 |

Use integrator.ode_max_steps=3000 and integrator.burner_verbose=1.
The native run uses one burner call. The fixed run sets
integrator.call_eos_in_rhs=0. The short run uses unit_test.tmax=1e-9.
The repeated run uses 100 calls over the native duration. The zero
run adds unit_test.skip_initial_normalization=1 to the short run.
All QSS runs enabled AMReX traps for invalid, zero and overflow.

The extension uses tighter VODE references with rtol_spec and rtol_enuc
of 1e-8, atol_spec of 1e-12 and ode_max_steps of 100000. Use the analytic
Jacobian for ignition_simple, where numerical differencing failed.
On the local LLVM build, VODE trapped for ignition_simple,
ignition_chamulak, powerlaw and triple_alpha_plus_cago. Their references
were run without traps. The smoke rows verify completion on exactly
absent species and zero heating for general_null. Empty error fields
indicate no comparison. Half L1 measures the full composition difference.

The weighted mass drift guard is empirical. Across the original 44
matrix rows it reduced the largest absolute electron-fraction error
from 0.0181 to 0.00136 at a cost of roughly 26% more RHS calls.
The largest error is now aprox21 warm. In the hydrogen-rich aprox21
deck alone, the error fell from 0.0181 to 0.00021. Direct stepping
alone failed the 3000-step limit on subch_simple. Adapting the forward
sampling window and carrying energy through the extrapolation recovered
that case. Stiff net-rate cases still require substantially more work
than VODE.

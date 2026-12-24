# Which parts of reaction progress damping matter?

[lean.patch](lean.patch) applies directly to 35e967e3 and leaves rhs.H alone. It retains the existing QSS implementation on networks with only net derivatives. The split path changes the [original experiment](progress.md) in two ways.

* Use the selected direction's own projected speed k in the Guidry factor. Drop the extra contribution to k from overlapping channels. Keep the projection that removes the fast coordinate from every remaining direction.
* Store up to six stoichiometric coefficients per reaction. Only the working directions need NumSpec entries. This saves (NumSpec − 6) reals per reaction on these four networks, excluding any alignment effects. The remaining dense workspace and the fallback code still need attention.

## Controlled comparisons

Under the same 3000-step budget per call, every variant completed the 44 short and 12 repeated cases. The main matrix distinguishes them.

| Variant | Completed | Sweeps across 44 cases | Worst half L1 | Worst absolute Ye error |
| --- | ---: | ---: | ---: | ---: |
| Original | 44 | 30,937 | 0.003446 | 0.001723 |
| Own speed | 44 | 35,291 | 0.002522 | 0.001261 |
| No direction update | 22 | incomplete | 0.017377 on completed cases | 0.000296 on completed cases |

The last row keeps the original extra damping estimate and skips only the subtraction of the selected direction from the remaining directions. All four one-second burns failed. This tests a specific change to the bounded sweep, without ruling out other explicit schemes. Dropping only the extra speed term using the original dense storage returned identical reported results to the compact implementation on all 100 cases. Short iso7 helium energy still differs by 5.21%.

## Reproduce

Use the build and timing instructions in progress.md, substituting lean.patch for progress.patch. Run progress_cases.py and progress_grid.py unchanged. For lean_independent.csv apply progress.patch alone and omit the statement that subtracts share times u from v. For the dense own-speed control omit only the line that increments combined. Use lean_clock.py with the additional timed build in CLOCK/NETWORK/lean.

For the extra network checks compile with -DCHECK_PROGRESS_RHS on the split path. With QSS and VODE executables in ROOT/NETWORK/METHOD run

    python3 lean_extra.py "$ROOT" ignition_simple ignition_chamulak triple_alpha_plus_cago powerlaw rprox general_null CNO_He_burn subch_simple he-burn/he-burn-19am

The output columns are network, case, QSS calls, VODE calls, half L1, relative temperature difference and relative energy difference. Null and zero-abundance smoke tests give only QSS calls and energy. Diagnostic split builds count the independent RHS check on every step, so those counts include an additional sweep per step. Net-only networks use the original code. A failed comparison lists each solver's status.

## Decision

Keep the speed contribution from overlapping reactions. With own-speed damping, 51/52 grid comparisons completed under the budget. The 5.5 GK, 10⁸ g/cm³ aprox21 burn needed 13,928 sweeps when retried with the step budget raised to 100,000 (lean_retry.csv). The original needed 1,276. The simpler version also used more CPU on the one-second aprox networks. The benchmarks ran under varying system load. Compare methods within lean_clock.csv and avoid comparing absolute times across sessions.

All nine extra networks completed their five tests. The self-heating ignition_chamulak deck missed 42.3% of energy release at the native endpoint, despite a fixed-temperature discrepancy of only 0.0113%. This motivates a separate explicit thermal feedback test. The net-only he-burn-19am and subch_simple runs remain expensive at over 100,000 calls for a native burn.

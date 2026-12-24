# Composition limits on self-heating burns

Keep the controller at d2f5f3ac. The largest single-cell savings came
from allowing larger trace species changes, but the worst composition
error rose on both the single-cell suite and the smooth aprox21 grid.
Temperature and ignition checks stayed in place throughout.

The first two metrics cover 80 burn_cell runs across iso7, aprox13,
aprox19 and aprox21. Error is half the sum of absolute mass fraction
differences from tight VODE. The last three columns cover 4096 hot
aprox13 cells. Warp steps average the longest accepted step count in
each consecutive group of 32 cells in x-fast order.

| Variant | Total RHS | Max error | RHS/cell | Retries/cell | Warp steps |
|---|---:|---:|---:|---:|---:|
| base | 32517 | .00340 | 619 | 3.1 | 756 |
| floor | 29404 | .00500 | 610 | 3.1 | 752 |
| total | 28607 | .00417 | 420 | 19.0 | 1744 |
| mid | 31798 | .00340 | 534 | 19.3 | 715 |
| both | 28674 | .00500 | 526 | 19.4 | 710 |

* floor raises the offset in the species limit from 0.0001 to 0.001.
  For aprox13 helium at 3 GK and 1e6 g/cm³ over 0.01 s, RHS calls
  fell from 245 to 154 and error rose from .000554 to .000559.
  Deck VODE used 166 calls. Smooth aprox21 maximum error rose from
  .00477 to .00756.
* total doubles the composition limit from .006 to .012. Hot aprox13
  step fill dropped from 64% to 21%.
* mid doubles that limit only for the midpoint correction. The predictor
  infers midpoint use from a nonempty reaction cache, an experimental
  shortcut that may miss empty sets. both combines mid and floor.

Warp steps exclude retries and per-step cost. These serial LLVM traces
cannot establish GPU speed. The three helium clock runs in heat_clock.csv
had variable host load. simple denotes base and native denotes deck VODE.
Next measure cost per accepted step with the baseline limits intact.

## Reproduction

Use separate copies of d2f5f3ac with AMReX 9f4dc561796f. From each
copy's root run `patch -p1 < /path/to/heat_floor.patch` or substitute
the corresponding patch. Apply floor then mid for both. Leave base intact.

Run progress_cases.py for each network and save each CSV under
ROOT/VARIANT/NETWORK.csv. Follow [the grid procedure](warp.md) with
warp_run.py for aprox13 and aprox21. For mid and both adjust the
midpoint M anchor in a copy of warp_instrument.py to match
`if (qss_trial(rates, start, state, dt, change, true)) {`.
Place traces at ROOT/VARIANT/GRID/NETWORK/QSS/lanes.txt and the shared
tight references at ROOT/ref/GRID/NETWORK/tight/lanes.txt.
Use deck, smooth and hot for GRID.

Run `python3 heat_limits.py ROOT > heat_limits.csv` with assertions
enabled. Fixed-temperature cases only check for unchanged results.
For timing use staged_clock.py with --helium and the method order
recorded in each run of heat_clock.csv.

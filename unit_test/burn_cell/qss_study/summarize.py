"""Validate the study output and compare each completed case to its VODE reference."""
import csv
import math
from pathlib import Path
import sys

from study import CASES, CONFIGS, HOLDOUT, SPECIES


def read(path):
    cases = {}
    with path.open() as source:
        for row in csv.DictReader(source):
            key = tuple(float(row[k]) for k in ("T", "rho", "t", "carbon"))
            case = cases.setdefault(key, {})
            name = row.pop("method")
            if name in case:
                raise ValueError(f"duplicate {key} {name}")
            case[name] = {k: float(v) if v else None for k, v in row.items()}
    return cases


def validate(name, row):
    if row["exit"] != 0:
        return
    if not math.isclose(row["reached"], row["t"]):
        raise ValueError(f"{name} ended early")
    if not math.isfinite(row["energy"]):
        raise ValueError(f"{name} invalid energy")
    if not all(math.isfinite(row[s]) and row[s] >= 0 for s in SPECIES):
        raise ValueError(f"{name} invalid composition")
    if abs(sum(row[s] for s in SPECIES) - 1) > 1.e-7:
        raise ValueError(f"{name} invalid abundance sum")
    if CONFIGS[name] is None:
        return
    if not 0 <= row["projected"] <= row["steps"] <= row["attempts"]:
        raise ValueError(f"{name} inconsistent step counts")
    if row["projected"] and not 0 < row["h_min"] <= row["h_max"]:
        raise ValueError(f"{name} invalid burst spacing")
    # One initialization, one turnover measurement per accepted interval,
    # and a predictor plus (if the predictor succeeded) a corrector per QSS step.
    stage_calls = row["calls"] - 1 - row["steps"]
    if not row["micro_steps"] <= stage_calls <= 2 * row["micro_steps"]:
        raise ValueError(f"{name} inconsistent RHS evaluation count")


def report(path):
    cases = read(path)
    validation = path.name == "holdout.csv"
    expected = HOLDOUT if validation else [(*case, .5) for case in CASES]
    methods = ("VODE", "QSS", "adaptive", "paired") if validation else tuple(CONFIGS)
    if set(cases) != set(expected) or any(set(c) != set(methods) for c in cases.values()):
        raise ValueError(f"incomplete or unexpected cases in {path}")
    print(path.name)
    print("method    finished   max TV   max |dNi|   max rel dE    steps   RHS calls (completed)")
    for name in methods:
        errors = []
        for key, case in cases.items():
            ref, row = case["VODE"], case[name]
            if ref["exit"]:
                raise ValueError(f"reference failed for {key}")
            validate(name, row)
            if row["exit"]:
                print(f"  {name} stopped at {row['reached']} for {key} after {row['calls']} calls")
                continue
            tv = sum(abs(row[s] - ref[s]) for s in SPECIES) / 2
            errors.append((tv, abs(row["Ni56"] - ref["Ni56"]),
                           abs(row["energy"] / ref["energy"] - 1), row["steps"], row["calls"]))
        if not errors:
            print(f"{name:10} 0/{len(cases)}")
            continue
        tv, ni, energy, steps, calls = zip(*errors)
        print(f"{name:10} {len(errors):2}/{len(cases)}  {max(tv):8.5g}  {max(ni):10.5g}"
              f"  {max(energy):11.5g}  {sum(steps):7.0f}  {sum(calls):10.0f}")


if __name__ == "__main__":
    directory = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent
    for filename in ("results.csv", "holdout.csv"):
        report(directory / filename)

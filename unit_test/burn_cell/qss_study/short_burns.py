"""Compare short self-heating burns with the native deck and tighter VODE."""
import csv
import json
import math
import sys
from pathlib import Path

from matrix import CO, HE, NETWORKS, compare, run

SHORT = {
    "carbon_step": (2.e9, 1.e7, 1.e-7, True, CO),
    "helium_step": (3.e9, 1.e6, 1.e-6, True, HE),
    "oxygen_step": (3.e9, 1.e7, 1.e-6, True, {"O16": 1.}),
    "mixed_step": (2.75e9, 3.e6, 1.e-7, True, {"C12": .3, "O16": .45, "He4": .25}),
    "hot_step": (5.e9, 1.e7, 1.e-9, True, CO),
}


EXTENDED = {name + str(scale): (t, rho, dt * scale, heat, x)
            for name, (t, rho, dt, heat, x) in SHORT.items()
            if name in ("carbon_step", "oxygen_step", "helium_step")
            for scale in (10, 100)}
TESTS = SHORT | EXTENDED


def experiment(work):
    with (work / "short_burns.jsonl").open("w") as output:
        for network in NETWORKS:
            for case in TESTS:
                labels = ["reference", "quick"]
                if case in SHORT:
                    labels.extend(["deck", "regular"])
                for label in labels:
                    method = "VODE" if label in ("reference", "deck") else "feedback"
                    row = run(work, network, method, case, quick=label == "quick",
                              timed=True, reference=label == "reference", cases=TESTS)
                    row["variant"] = label
                    output.write(json.dumps(row) + "\n")
                    output.flush()


def check(work):
    data = list(map(json.loads, (work / "short_burns.jsonl").read_text().splitlines()))
    rows = {(r["network"], r["case"], r["variant"]): r for r in data}
    results = []
    for n in NETWORKS:
        for c in TESTS:
            ref = rows.pop((n, c, "reference"))
            if ref["status"] != "ok":
                raise ValueError(ref)
            for label in (("quick", "regular", "deck") if c in SHORT else ("quick",)):
                trial = rows.pop((n, c, label))
                if trial["status"] != "ok":
                    raise ValueError(trial)
                m = compare(ref, trial)
                if label == "quick":
                    if (not math.isclose(trial["reached"], TESTS[c][2]) or
                            not m["tv"] < .001 or not abs(m["dE"]) < .05 or
                            not abs(m["dT"]) < .01):
                        raise ValueError(m)
                results.append(dict(network=n, case=c, variant=label, ns=trial["ns"],
                                    calls=m["calls"], tv=m["tv"], dE=m["dE"], dT=m["dT"]))
    if rows or len(data) != len(results) + len(TESTS) * len(NETWORKS):
        raise ValueError("Unexpected or duplicate measurements")
    quick = [r for r in results if r["variant"] == "quick"]
    print(len(quick), "burns,", sum(r["calls"] == 2 for r in quick), "two-call burns")
    for key in ("tv", "dE", "dT"):
        print(key, max(abs(r[key]) for r in quick))
    return results


if __name__ == "__main__":
    directory = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent
    if len(sys.argv) > 1:
        experiment(directory)
    report = check(directory)
    if len(sys.argv) > 1:
        with (directory / "short_burns.csv").open("w", newline="") as output:
            writer = csv.DictWriter(output, fieldnames=report[0])
            writer.writeheader()
            writer.writerows(report)

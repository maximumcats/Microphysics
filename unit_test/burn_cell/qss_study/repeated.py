"""Exercise evolving compositions over 100 successive burner calls."""
from pathlib import Path
import math
import json
import sys

from matrix import NETWORKS, run, compare
from short_burns import EXTENDED

CASES = {k: v for k, v in EXTENDED.items() if k.endswith("100")}


def experiment(work, network):
    with (work / network / "repeated.jsonl").open("w") as output:
        for case in CASES:
            for label in ("quick", "regular", "deck", "reference"):
                method = "VODE" if label in ("reference", "deck") else "feedback"
                row = run(work, network, method, case, quick=label == "quick", steps=100,
                          timed=True, reference=label == "reference", cases=CASES)
                row["variant"] = label
                output.write(json.dumps(row) + "\n")
                output.flush()


def check(path):
    data = list(map(json.loads, path.read_text().splitlines()))
    rows = {(r["network"], r["case"], r["variant"]): r for r in data}
    if len(data) != len(rows) or len(rows) != 4 * len(CASES) * len(NETWORKS):
        raise ValueError("Unexpected or duplicate repeated burns")
    for variant in ("quick", "regular", "deck"):
        trials = [rows[n, c, variant] for n in NETWORKS for c in CASES]
        errors = []
        for trial in trials:
            ref = rows[trial["network"], trial["case"], "reference"]
            if ref["status"] != "ok" or trial["status"] != "ok":
                raise ValueError(trial)
            metrics = compare(ref, trial)
            errors.append(abs(metrics["dE"]))
            if variant != "deck":
                if (not math.isclose(trial["reached"], CASES[trial["case"]][2]) or
                        not errors[-1] < .01 or not metrics["tv"] < .001):
                    raise ValueError(metrics)
        print(variant, sum(x["calls"] for x in trials), "RHS evaluations,",
              sum(x.get("two_call", 0) for x in trials), "two-call burns,",
              sum(x["ns"] for x in trials) / 1.e6, "ms, max energy error", max(errors))


if __name__ == "__main__":
    workdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent
    result = workdir / "repeated.jsonl"
    if len(sys.argv) > 1:
        for network in NETWORKS:
            experiment(workdir, network)
        result.write_text("".join((workdir / n / result.name).read_text() for n in NETWORKS))
    check(result)

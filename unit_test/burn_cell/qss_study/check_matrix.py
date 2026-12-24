"""Validate saved or fresh CPU research results without rebuilding."""
import json
import math
import sys
import tempfile
from pathlib import Path

from matrix import CASES, NETWORKS, species, summarize


def check(directory):
    rows = list(map(json.loads, (directory / "matrix.jsonl").read_text().splitlines()))
    expected = {(n, c, m) for n in NETWORKS for c in CASES
                for m in ("VODE", "paired", "feedback")}
    for r in rows:
        key = n, c, m = r["network"], r["case"], r["method"]
        expected.remove(key)
        if r["status"] != "ok":
            if m == "paired":
                continue
            raise ValueError((key, r["status"]))
        x = r["X"]
        if (set(x) != set(species(n)) or min(x.values()) < 0 or
                not math.isclose(sum(x.values()), 1., abs_tol=1.e-6) or
                not math.isfinite(r["energy"]) or not 0 < r["T"] < math.inf):
            raise ValueError((key, "invalid endpoint"))
        if m == "feedback":
            counts = [r[name] for name in ("direct", "ordinary", "wide")]
            if min(*counts, r["reused"]) < 0 or sum(counts) > r["micro"]:
                raise ValueError((key, "invalid sampling counts"))
        if m != "VODE":
            if CASES[c] and not math.isclose(r["reached"], CASES[c][2]):
                raise ValueError((key, "short burn"))
            extra = r["calls"] + r.get("saved_rhs", 0) - 1 - r["steps"]
            if not r["micro"] <= extra <= 2 * r["micro"]:
                raise ValueError((key, "RHS accounting"))
    if expected:
        raise ValueError(expected)
    with tempfile.TemporaryDirectory() as tmp:
        results = summarize(rows, Path(tmp))
        if (Path(tmp) / "matrix.csv").read_text() != (directory / "matrix.csv").read_text():
            raise ValueError("CSV differs from recomputed metrics")
    # Empirical regression limits for this sample, not solver tolerances.
    limits = dict(tv=.1, dNi=.08, dYe=.02, dT=.03, dE=.1)
    for r in results:
        if r["method"] == "feedback":
            for metric, limit in limits.items():
                if not abs(r[metric]) < limit:
                    raise ValueError((r["network"], r["case"], metric, r[metric]))


if __name__ == "__main__":
    check(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent)

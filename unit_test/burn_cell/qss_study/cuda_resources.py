"""Read cuobjdump resource records for the two test_react burn kernels."""

import csv
import re
import sys
from pathlib import Path

writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(
    ["network", "solver", "kernel", "registers", "stack_bytes", "shared_bytes"]
)
for arg in sys.argv[1:]:
    net, solver, file = arg.split(":", 2)
    lines = Path(file).read_text().split("arch = sm_80")[-1].splitlines()
    seen = set()
    for i, line in enumerate(lines):
        if (
            " Function _ZN5amrex13launch_global" not in line
            or "ValLocPairIi6burn_t" not in line
        ):
            continue
        match = re.search(r"eval_(mf|box)", line)
        if not match:
            continue
        usage = re.search(r"REG:(\d+) STACK:(\d+) SHARED:(\d+)", lines[i + 1])
        if not usage:
            continue
        kernel = match[0]
        if kernel in seen:
            raise ValueError(f"Multiple {kernel} kernels in {file}")
        seen.add(kernel)
        writer.writerow([net, solver, kernel, *usage.groups()])
    if len(seen) != 2:
        raise ValueError(f"Missing burn kernel in {file}")

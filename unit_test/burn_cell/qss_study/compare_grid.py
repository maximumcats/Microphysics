"""Compare serial, single-box aprox13 test_react plotfiles on little-endian CPUs."""
import argparse
from math import isfinite
from pathlib import Path
import struct


def read(path, cells):
    header = (path / "Header").read_text().splitlines()
    names = header[2:2 + int(header[1])]
    fields = {}
    unpack = struct.Struct(f"<{cells}d")
    with (path / "Level_0/Cell_D_00000").open("rb") as stream:
        stream.readline()
        for name in names:
            fields[name] = unpack.unpack(stream.read(unpack.size))
            if not all(map(isfinite, fields[name])):
                raise ValueError(f"Nonfinite {name} in {path}")
        if stream.read(1):
            raise ValueError(f"Check grid dimensions and box count in {path}")
    return fields


def compare(candidate, reference, n):
    cells = n**3
    a, b = (read(path, cells) for path in (candidate, reference))
    species = [k for k in a if k.startswith("Xnew_")]
    if len(species) != 13 or a.keys() != b.keys():
        raise ValueError("Expected matching aprox13 fields")
    for key in ["density", "temperature", *(k for k in a if k.startswith("Xold_"))]:
        if a[key] != b[key]:
            raise ValueError(f"Initial {key} differs")
    distances = []
    for i in range(cells):
        for data in (a, b):
            x = [data[k][i] for k in species]
            if min(x) < -1.e-10 or abs(sum(x) - 1) > 1.e-8:
                raise ValueError(f"Invalid composition in cell {i}")
        distances.append(sum(abs(a[k][i] - b[k][i]) for k in species) / 2)
    worst = distances.index(max(distances))
    heat = sum(abs(x - y) for x, y in zip(a["rho_Hnuc"], b["rho_Hnuc"]))
    print("half L1 mean", sum(distances) / cells, "max", distances[worst],
          "worst cell", worst, "relative L1 heating", heat / sum(map(abs, b["rho_Hnuc"])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("n", type=int, help="n_cell per dimension")
    compare(**vars(parser.parse_args()))

"""Compare sealed files without reporting any spectral value."""
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path


def require(ok):
    if not ok:
        raise ValueError("sealed comparison failed")


def close(a, b):
    return math.isfinite(a) and math.isfinite(b) and abs(a - b) <= 1e-9


def read(path):
    data = json.loads((path / "cold.sealed.json").read_text())
    require(data["N"] == 5 and data["g"] == 1)
    sectors = defaultdict(list)
    with (path / "cold.sealed.tsv").open() as source:
        rows = csv.reader(source, delimiter="\t")
        require(next(rows) == ["E", "L2", "C2", "PH_absolute", "PH_relative"])
        for energy, ll, cc, ph, rel in rows:
            sector = tuple(map(int, (ll, cc, ph, rel)))
            require(sector[2] * data["PH0"] == sector[3])
            sectors[sector].append(float(energy))
    require(sum(map(len, sectors.values())) == 2420)
    singlets = sorted(sectors[(0, 0, data["PH0"], 1)])
    require(close(singlets[0], data["E0"]) and close(singlets[1], data["E_S"]))
    require(close(data["E_S"] - data["E0"], data["S"]) and data["S"] > 1e-9)
    return data, sectors


def compare(reference, candidate):
    left, a = read(reference)
    right, b = read(candidate)
    require(left.keys() == right.keys() and a.keys() == b.keys())
    continuous = {"E0", "E_S", "E_J", "S", "J", "Delta", "ratio"}
    require(continuous <= left.keys())
    for key in left:
        require(close(left[key], right[key]) if key in continuous else left[key] == right[key])
    for sector in a:
        require(len(a[sector]) == len(b[sector]))
        require(all(close(u, v) for u, v in zip(sorted(a[sector]), sorted(b[sector]))))


if __name__ == "__main__":
    try:
        compare(*map(Path, sys.argv[1:]))
    except Exception:
        sys.exit("Sealed comparison failed. Retain all files for isolated diagnosis.")
    print(json.dumps({"reference": "43179", "absolute_tolerance": 1e-9,
                      "summary_match": True, "full_spectrum_by_sector_match": True}))

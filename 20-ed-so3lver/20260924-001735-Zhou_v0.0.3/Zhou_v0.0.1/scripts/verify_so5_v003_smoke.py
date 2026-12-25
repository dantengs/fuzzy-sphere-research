"""Verify the corrected Casimir and cache equivalence in small SO(5) runs."""

import csv
from pathlib import Path
import sys


def read_rows(path: str) -> dict[tuple[int, int, int], list[tuple[float, float, float]]]:
    blocks: dict[tuple[int, int, int], list[tuple[float, float, float]]] = {}
    with Path(path).open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = (int(row["sA"]), int(row["sB"]), int(row["L"]))
            value = (
                float(row["energy"]),
                float(row["C2_expectation"]),
                float(row["C2_residual"]),
            )
            blocks.setdefault(key, []).append(value)
    for rows in blocks.values():
        rows.sort(key=lambda value: value[0])
    return blocks


def main() -> None:
    if len(sys.argv) not in (2, 3):
        raise SystemExit("usage: verify_so5_v003_smoke.py CACHED.tsv [UNCACHED.tsv]")
    cached = read_rows(sys.argv[1])
    assert cached, "no spectrum rows"
    singlets = [
        row for key, rows in cached.items() if key[2] == 2
        for row in rows if abs(row[1]) < 1e-7 and row[2] < 1e-7
    ]
    assert singlets, "no verified L=2 SO(5) singlet in computed window"
    if len(sys.argv) == 3:
        uncached = read_rows(sys.argv[2])
        assert cached.keys() == uncached.keys(), "different nonempty blocks"
        for key in cached:
            assert len(cached[key]) == len(uncached[key]), f"different state count in {key}"
            for a, b in zip(cached[key], uncached[key]):
                assert abs(a[0] - b[0]) < 1e-8, f"energy mismatch in {key}"
                assert abs(a[1] - b[1]) < 1e-7, f"Casimir mismatch in {key}"
        print("N4 cached/uncached spectrum and corrected singlet: PASS")
    else:
        print("corrected L=2 singlet and Casimir residual: PASS")


if __name__ == "__main__":
    main()

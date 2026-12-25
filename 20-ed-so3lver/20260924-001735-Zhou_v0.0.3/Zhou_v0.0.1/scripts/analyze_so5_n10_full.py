"""Audit raw N=10 SO(5) spectrum from the restartable Zhou runner."""

import csv
import math
from pathlib import Path
import sys


def read_spectrum(path: Path) -> list[dict[str, float | int]]:
    with path.open(newline="") as stream:
        raw = list(csv.DictReader(stream, delimiter="\t"))
    rows = []
    for line in raw:
        row = {
            "E": float(line["energy"]),
            "L": int(line["L"]),
            "sA": int(line["sA"]),
            "sB": int(line["sB"]),
            "C2": float(line["C2_expectation"]),
            "rC": float(line["C2_residual"]),
            "rH": float(line["H_residual"]),
        }
        if not all(math.isfinite(row[name]) for name in ("E", "C2", "rC", "rH")):
            raise ValueError("Nonfinite energy, Casimir, or residual")
        rows.append(row)
    return rows


def lowest(rows: list[dict[str, float | int]], *, angular: int | None,
           casimir: float, tolerance: float = 1e-6) -> dict[str, float | int]:
    good = [r for r in rows if (angular is None or r["L"] == angular)
            and abs(r["C2"] - casimir) < tolerance
            and r["rC"] < tolerance and r["rH"] < tolerance]
    if not good:
        raise ValueError(f"No verified L={angular}, C2={casimir} state")
    return min(good, key=lambda r: r["E"])


def main() -> None:
    if len(sys.argv) != 3:
        raise SystemExit("usage: analyze_so5_n10_full.py raw_spectrum_h.tsv coverage_h.txt")
    spectrum, coverage = map(Path, sys.argv[1:])
    status = coverage.read_text()
    if "blocks_complete=18/18" not in status:
        raise SystemExit("FAIL: the 18-block spectrum is incomplete")
    rows = read_spectrum(spectrum)
    blocks = {(r["sA"], r["sB"], r["L"]) for r in rows}
    if len(blocks) != 18:
        raise SystemExit(f"FAIL: only {len(blocks)} nonempty blocks in raw spectrum")
    e0 = lowest(rows, angular=None, casimir=0)
    if abs(e0["E"] - min(r["E"] for r in rows)) >= 1e-7:
        raise SystemExit("FAIL: lowest verified SO(5) singlet is not the global lowest saved energy")
    current = lowest(rows, angular=1, casimir=3)
    stress = lowest(rows, angular=2, casimir=0)
    if current["E"] <= e0["E"]:
        raise SystemExit("FAIL: current gap is nonpositive")
    delta_t = 2 * (stress["E"] - e0["E"]) / (current["E"] - e0["E"])
    counts = [sum((r["sA"], r["sB"], r["L"]) == block for r in rows)
              for block in sorted(blocks)]
    print(f"blocks={len(blocks)} states={len(rows)} min/max states per block={min(counts)}/{max(counts)}")
    # The original N=10 receipt showed every one of these 18 block
    # dimensions exceeds 81,000, so fewer than 32 returned states cannot
    # be explained by a genuinely smaller block.
    short = [(block, n) for block, n in zip(sorted(blocks), counts) if n < 32]
    if short:
        raise SystemExit(f"FAIL: eigsolve returned fewer than 32 states in {short}")
    print(f"max H residual={max(r['rH'] for r in rows):.6g}")
    print(f"max C2 residual={max(r['rC'] for r in rows):.6g}")
    print(f"verified E0={e0['E']:.17g} block={(e0['sA'], e0['sB'], e0['L'])}")
    print(f"verified EJ={current['E']:.17g} block={(current['sA'], current['sB'], current['L'])}")
    print(f"verified ET={stress['E']:.17g} block={(stress['sA'], stress['sB'], stress['L'])}")
    print(f"Delta_T calibrated by J=2: {delta_t:.12g}; paper F(g)={delta_t-3:.12g}")
    if max(r["rH"] for r in rows) >= 1e-6:
        raise SystemExit("FAIL: at least one H eigenstate residual exceeds 1e-6")
    if max(r["rC"] for r in rows) >= 1e-6:
        raise SystemExit("FAIL: at least one state is not a resolved SO(5) Casimir eigenstate")


if __name__ == "__main__":
    main()

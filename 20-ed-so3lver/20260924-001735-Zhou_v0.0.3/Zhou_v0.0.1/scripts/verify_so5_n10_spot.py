"""Check the corrected N=10 (sA,sB,L)=(0,0,2) checkpoint spectrum."""

import csv
import math
from pathlib import Path
import sys


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit("usage: verify_so5_n10_spot.py raw_spectrum_h.tsv")
    with Path(sys.argv[1]).open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if not rows:
        raise SystemExit("FAIL: no saved N10 states")
    if any((int(r["sA"]), int(r["sB"]), int(r["L"])) != (0, 0, 2) for r in rows):
        raise SystemExit("FAIL: spot result includes an unexpected block")
    if len(rows) < 32:
        raise SystemExit(f"FAIL: solver returned only {len(rows)} of 32 requested states")
    parsed = []
    for row in rows:
        energy = float(row["energy"])
        casimir = float(row["C2_expectation"])
        rc = float(row["C2_residual"])
        rh = float(row["H_residual"])
        if not all(map(math.isfinite, (energy, casimir, rc, rh))):
            raise SystemExit("FAIL: nonfinite energy, Casimir, or residual")
        parsed.append((energy, casimir, rc, rh))
    targets = [r for r in parsed if abs(r[1]) < 1e-6 and r[2] < 1e-6 and r[3] < 1e-6]
    print(f"N10 spot states={len(parsed)}")
    print(f"maximum H residual={max(r[3] for r in parsed):.6g}")
    print(f"maximum C2 residual={max(r[2] for r in parsed):.6g}")
    if not targets:
        raise SystemExit("FAIL: no residual-verified L=2 SO(5) singlet in the saved window")
    target = min(targets)
    print(f"lowest verified singlet: E={target[0]:.17g}, C2={target[1]:.6g}, rC={target[2]:.6g}, rH={target[3]:.6g}")
    if max(r[3] for r in parsed) >= 1e-6:
        raise SystemExit("FAIL: at least one computed energy has a large H residual")
    print("N10 corrected-C2 spot: PASS")


if __name__ == "__main__":
    main()

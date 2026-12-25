#!/usr/bin/env python3
"""Check N11 integer channel parities and forbidden rank-zero density rows."""

import csv
import json
from pathlib import Path


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def main(root):
    root = Path(root)
    parity = {(int(r["L"]), int(r["index"])): r
              for r in read_csv(root / "parity_n11_s0_s0.csv")}
    expected = {(0, 1): (0, 1), (0, 2): (2, -1),
                (0, 3): (5, 1), (0, 5): (0, 1), (2, 2): (0, 1)}
    targets = {}
    for key, (casimir, sign) in expected.items():
        r = parity[key]
        if abs(float(r["C2"]) - casimir) > 1e-5:
            raise RuntimeError(f"C2 parity target mismatch {key}")
        if abs(float(r["exchange_expectation"]) - sign) > 1e-6:
            raise RuntimeError(f"exchange parity mismatch {key}")
        if float(r["exchange_residual"]) > 1e-6:
            raise RuntimeError(f"exchange residual gate failed {key}")
        targets[str(key)] = {"energy": float(r["energy"]),
                             "C2": float(r["C2"]),
                             "parity": float(r["exchange_expectation"]),
                             "residual": float(r["exchange_residual"])}
    max_forbidden = 0.0
    for r in read_csv(root / "edges" / "s0_s0_r0_L0_L0.csv"):
        source = parity[0, int(r["source_index"])]
        target = parity[0, int(r["target_index"])]
        ps = float(source["exchange_expectation"])
        pt = float(target["exchange_expectation"])
        rs = float(source["exchange_residual"])
        rt = float(target["exchange_residual"])
        if max(rs, rt) <= 1e-6 and max(abs(abs(ps)-1), abs(abs(pt)-1)) <= 1e-6:
            if ps*pt > 0:
                max_forbidden = max(max_forbidden, abs(float(r["reduced_matrix_element"])))
    if max_forbidden > 1e-7:
        raise RuntimeError(f"forbidden density element too large {max_forbidden}")
    result = {"status": "N11_integer_parity_gate_pass",
              "targets": targets, "max_forbidden_rank0_density": max_forbidden}
    path = root / "n11_parity_gate.json"
    if path.exists():
        raise RuntimeError(f"refusing to overwrite {path}")
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 2:
        raise SystemExit("usage: n11_parity_gate.py n11-archive-root")
    main(sys.argv[1])

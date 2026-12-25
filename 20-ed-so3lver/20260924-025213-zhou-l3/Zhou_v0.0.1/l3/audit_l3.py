"""Audit saved L=3 spectrum against the KK backend's per-C2 energy guards."""

import argparse
import csv
import json
from pathlib import Path


def load_tsv(path: Path):
    with path.open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--spectrum", type=Path, required=True)
    parser.add_argument("--requirements", type=Path, required=True)
    parser.add_argument("--pair", required=True, help="sA_sB, e.g. s2_s2")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    pair = args.pair
    sa, sb = map(int, (pair.split("_")[0][1:], pair.split("_")[1][1:]))
    rows = [row for row in load_tsv(args.spectrum)
            if int(row["sA"]) == sa and int(row["sB"]) == sb and int(row["L"]) == 3]
    assert rows, f"no L=3 rows for {pair}"
    quality = []
    by_c2: dict[int, list[float]] = {}
    for row in rows:
        e, c2 = float(row["energy"]), float(row["C2_expectation"])
        c2_int = round(c2)
        rh, rc, norm = (float(row[key]) for key in
                        ("H_residual", "C2_residual", "state_norm"))
        quality.append((abs(c2 - c2_int), rh, rc, abs(norm - 1)))
        if max(quality[-1]) <= 1e-6:
            by_c2.setdefault(c2_int, []).append(e)
    required = [row for row in load_tsv(args.requirements)
                if row["pair"] == pair and row["status"] == "needs_L3_same_C2"]
    assert required, f"no requirements for {pair}"
    guards = []
    for item in required:
        c2 = int(item["C2"])
        guard = float(item["requested_L3_same_C2_guard_energy"])
        energies = sorted(by_c2.get(c2, []))
        guards.append({"C2": c2, "required_guard_energy": guard,
                       "states": len(energies), "max_energy": energies[-1] if energies else None,
                       "closed": bool(energies and energies[-1] > guard + 1e-8)})
    result = {"pair": pair, "saved_rows": len(rows),
              "max_abs_C2_quantization_error": max(x[0] for x in quality),
              "max_H_residual": max(x[1] for x in quality),
              "max_C2_residual": max(x[2] for x in quality),
              "max_state_norm_error": max(x[3] for x in quality),
              "all_quality_pass": all(max(x) <= 1e-6 for x in quality),
              "all_guards_closed": all(g["closed"] for g in guards),
              "guards": guards}
    body = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(body, encoding="utf-8")
    print(body, end="")
    if not result["all_quality_pass"]:
        raise SystemExit(2)
    if not result["all_guards_closed"]:
        raise SystemExit(3)


if __name__ == "__main__":
    main()

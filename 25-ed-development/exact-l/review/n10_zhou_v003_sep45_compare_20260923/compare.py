"""Read-only N=10 Zhou v0.0.3 vs September 4/5 legacy spectrum audit."""

from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
NEW = ROOT / ".agent-worktrees/Zhou_v0.0.3/Zhou_v0.0.1/results/n10_v003_2861/raw_spectrum_h.tsv"
OLD = ROOT / "review/n10_physics_comparison_20260922/old/spectrum_sector_states.csv"
OUT = HERE / "candidate_spectrum_matches.csv"
SUMMARY = HERE / "summary.json"
ENERGY_TOL = 1e-7
C2_TOL = 1e-5
COMMON_LOW_ENERGY_CUTOFF = 23.15


def read_csv(path: Path, delimiter: str = ",") -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def main() -> None:
    new = read_csv(NEW, "\t")
    old = read_csv(OLD)
    by_l: dict[int, list[dict[str, str]]] = {}
    for state in old:
        by_l.setdefault(int(state["ell"]), []).append(state)

    rows: list[dict[str, object]] = []
    for state in new:
        energy = float(state["energy"])
        c2 = float(state["C2_expectation"])
        l = int(state["L"])
        # Numerical spectrum candidate only. The bases and good quantum
        # numbers differ, so no one-to-one eigenvector claim is made.
        candidate = min(
            by_l[l],
            key=lambda old_state: (
                abs(energy - float(old_state["energy"]))
                + abs(c2 - float(old_state["c2"])),
                abs(energy - float(old_state["energy"])),
            ),
        )
        energy_error = abs(energy - float(candidate["energy"]))
        c2_error = abs(c2 - float(candidate["c2"]))
        matched = energy_error < ENERGY_TOL and c2_error < C2_TOL
        rows.append(
            {
                "new_energy": state["energy"],
                "new_L": l,
                "new_sA": state["sA"],
                "new_sB": state["sB"],
                "new_C2": state["C2_expectation"],
                "new_H_residual": state["H_residual"],
                "new_C2_residual": state["C2_residual"],
                "candidate_found": int(matched),
                "old_raw_key": candidate["raw_key"] if matched else "",
                "old_sector": candidate["sector_index"] if matched else "",
                "old_energy": candidate["energy"] if matched else "",
                "old_C2": candidate["c2"] if matched else "",
                "old_H_residual": candidate["h_residual"] if matched else "",
                "absolute_energy_difference": energy_error if matched else "",
                "absolute_C2_difference": c2_error if matched else "",
            }
        )

    with OUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    matches = [row for row in rows if row["candidate_found"]]
    unmatched = [row for row in rows if not row["candidate_found"]]
    low = [row for row in rows if float(row["new_energy"]) < COMMON_LOW_ENERGY_CUTOFF]
    result = {
        "new_input": str(NEW),
        "old_input": str(OLD),
        "new_rows": len(new),
        "old_rows": len(old),
        "old_sector_counts": dict(sorted(Counter(state["sector_index"] for state in old).items(), key=lambda pair: int(pair[0]))),
        "candidate_match_rows": len(matches),
        "distinct_old_raw_keys_used": len({row["old_raw_key"] for row in matches}),
        "unmatched_new_rows": len(unmatched),
        "max_absolute_energy_difference_matched": max(float(row["absolute_energy_difference"]) for row in matches),
        "max_absolute_C2_difference_matched": max(float(row["absolute_C2_difference"]) for row in matches),
        "first_unmatched_new_energy": min(float(row["new_energy"]) for row in unmatched),
        "below_23_15": {"new_rows": len(low), "candidate_match_rows": sum(int(row["candidate_found"]) for row in low)},
        "by_L": {
            str(l): {
                "new_rows": sum(int(row["new_L"]) == l for row in rows),
                "candidate_match_rows": sum(int(row["new_L"]) == l for row in matches),
                "below_23_15_rows": sum(int(row["new_L"]) == l for row in low),
            }
            for l in (0, 1, 2)
        },
        "max_new_H_residual": max(float(row["new_H_residual"]) for row in rows),
        "max_old_H_residual": max(float(row["h_residual"]) for row in old),
        "max_new_C2_residual": max(float(row["new_C2_residual"]) for row in rows),
    }
    SUMMARY.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()

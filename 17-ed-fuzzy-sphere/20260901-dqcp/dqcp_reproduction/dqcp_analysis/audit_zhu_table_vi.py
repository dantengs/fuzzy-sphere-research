#!/usr/bin/env python3
"""Audit hard metadata and counting claims surrounding Zhu et al. Table VI."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

import score_so5_dqcp_vu_scan as score


def main() -> int:
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paper", type=Path, default=here.parent / "paper_reader" / "paper.md")
    parser.add_argument("--reference", type=Path, default=here / "reference" / "fuzzy_norb10_full_spectrum.csv")
    parser.add_argument("--out", type=Path, default=here / "results" / "zhu_table_vi_audit.csv")
    parser.add_argument("--residual-out", type=Path)
    args = parser.parse_args()

    text = args.paper.read_text(encoding="utf-8")
    with args.reference.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    counts = Counter(row["classification"] for row in rows)
    findings: list[dict[str, str]] = []

    body_claim = all(token in text for token in ("$N_\\mathrm{orb}=8$", "$V/U=0.8904$", "2691 states corresponding to 137 operators"))
    caption_claim = all(token in text for token in ("$N_\\mathrm{orb}=10$", "$V/U=0.9437$", "Table 6. 完整低能态"))
    findings.append({
        "severity": "hard_error" if body_claim and caption_claim else "check",
        "check_id": "body_caption_metadata_conflict",
        "status": "conflict" if body_claim and caption_claim else "not_detected",
        "evidence": "body: N=8,V/U=0.8904,2691 states/137 operators; caption: N=10,V/U=0.9437",
        "interpretation": "The body and Table VI caption describe the same table with incompatible run metadata.",
    })
    findings.append({
        "severity": "hard_error" if len(rows) != 137 else "pass",
        "check_id": "body_operator_count_vs_table_rows",
        "status": "conflict" if len(rows) != 137 else "pass",
        "evidence": f"body claims 137 operators; structured Table VI contains {len(rows)} rows",
        "interpretation": "The table row count is 129, not the 137 stated in the body text.",
    })
    expected = {"I": 1, "P": 23, "D": 76, "U": 29}
    findings.append({
        "severity": "pass" if dict(counts) == expected else "hard_error",
        "check_id": "classification_count_reconciliation",
        "status": "pass" if dict(counts) == expected else "conflict",
        "evidence": ";".join(f"{key}={counts.get(key, 0)}" for key in ("I", "P", "D", "U")),
        "interpretation": "The 129 rows internally reconcile as 1 vacuum + 23 primaries + 76 descendants + 29 unclassified.",
    })
    rounded_cutoff = [row for row in rows if float(row["delta"]) >= 5.5]
    findings.append({
        "severity": "ambiguity" if rounded_cutoff else "pass",
        "check_id": "strict_delta_cutoff_rounding",
        "status": "ambiguous" if rounded_cutoff else "pass",
        "evidence": f"caption says Delta<5.5; rows printed at or above cutoff={len(rounded_cutoff)}",
        "interpretation": "A value printed as 5.500 may be below the cutoff before rounding; unrounded data are needed.",
    })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["severity", "check_id", "status", "evidence", "interpretation"])
        writer.writeheader()
        writer.writerows(findings)

    normalized = [
        {
            "representation": score._canonical_representation(row["representation"]),
            "spin": int(row["spin"]),
            "parity": 1 if row["parity"] == "+" else -1,
            "delta": float(row["delta"]),
            "source_index": index,
        }
        for index, row in enumerate(rows, start=1)
    ]
    grouped = score.group_levels(normalized)
    residual_rows: list[dict[str, str]] = []
    for diagnostic in score.DIAGNOSTICS:
        child = score.select_level(grouped, diagnostic.child)
        parent = score.select_level(grouped, diagnostic.parent) if diagnostic.parent else None
        missing = child is None or (diagnostic.parent is not None and parent is None)
        value = None if missing else child if diagnostic.parent is None else child - parent
        residual = None if value is None else value - diagnostic.target
        absolute = None if residual is None else abs(residual)
        priority = (
            "missing" if missing else
            "review_priority" if absolute is not None and absolute >= 0.2 else
            "finite_size_deviation" if absolute is not None and absolute >= 0.1 else
            "consistent"
        )
        residual_rows.append({
            "name": diagnostic.name,
            "category": diagnostic.category,
            "target": score._fmt(diagnostic.target),
            "table_value": score._fmt(value),
            "residual": score._fmt(residual),
            "absolute_residual": score._fmt(absolute),
            "review_status": priority,
            "child_key": score.key_string(diagnostic.child),
            "parent_key": score.key_string(diagnostic.parent),
            "note": diagnostic.note,
        })
    residual_out = args.residual_out or args.out.with_name("zhu_table_vi_conformal_residuals.csv")
    residual_out.parent.mkdir(parents=True, exist_ok=True)
    with residual_out.open("w", newline="", encoding="utf-8") as handle:
        columns = [
            "name", "category", "target", "table_value", "residual",
            "absolute_residual", "review_status", "child_key", "parent_key", "note",
        ]
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(residual_rows)
    for finding in findings:
        print(f"{finding['severity']}: {finding['check_id']}: {finding['status']}")
    ranked = sorted(
        (row for row in residual_rows if row["absolute_residual"]),
        key=lambda row: float(row["absolute_residual"]),
        reverse=True,
    )
    for row in ranked[:3]:
        print(f"holdout_review: {row['name']} residual={row['residual']}")
    print(f"wrote {args.out}")
    print(f"wrote {residual_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

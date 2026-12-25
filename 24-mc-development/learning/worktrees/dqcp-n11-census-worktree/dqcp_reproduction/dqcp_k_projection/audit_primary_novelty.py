#!/usr/bin/env python3

"""Audit whether DQCP K-projected scalar primaries are absent from the legacy atlas."""

from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
REFERENCE = ROOT.parent / "dqcp_analysis" / "reference" / "fuzzy_norb10_full_spectrum.csv"
ATLAS = ROOT.parent / "dqcp_analysis" / "results" / "so5_ffk_atlas" / "spectrum_levels.csv"

FAMILIES = {
    "higher_vector_scalar_5": {
        "channel": "vector_5",
        "primary_mode": "2",
        "descendant_mode": "3",
        "table_vi_row": "30",
        "so5_rep": "5",
        "parity": "-",
        "ordinal": "3",
    },
    "higher_tensor_scalar_14": {
        "channel": "tensor_14",
        "primary_mode": "2",
        "descendant_mode": "3",
        "table_vi_row": "79",
        "so5_rep": "14",
        "parity": "+",
        "ordinal": "3",
    },
}


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def one(path: Path) -> dict[str, str]:
    values = rows(path)
    if len(values) != 1:
        raise ValueError(f"Expected one row in {path}, found {len(values)}")
    return values[0]


def write_csv(path: Path, values: list[dict[str, object]]) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(values[0]))
        writer.writeheader()
        writer.writerows(values)
    temporary.replace(path)


def main() -> None:
    reference = {row["row_index"]: row for row in rows(REFERENCE)}
    atlas = rows(ATLAS)
    output: list[dict[str, object]] = []

    for family, spec in FAMILIES.items():
        paper = reference[spec["table_vi_row"]]
        if paper["classification"] != "P":
            raise ValueError(f"Legacy Table-VI row {spec['table_vi_row']} is not primary")
        primary_values: list[float] = []
        descendant_values: list[float] = []
        for nm in range(5, 9):
            summary = one(RESULTS / f"nm{nm}_default" / "summary.csv")
            spectrum = rows(RESULTS / f"nm{nm}_default" / "k2_spectrum.csv")
            channel = [row for row in spectrum if row["channel"] == spec["channel"]]
            primary = next(row for row in channel if row["mode_index"] == spec["primary_mode"])
            descendant = next(row for row in channel if row["mode_index"] == spec["descendant_mode"])
            ground = next(
                row for row in spectrum
                if row["channel"] == "singlet_1" and row["mode_index"] == "1"
            )
            alpha = float(summary["alpha_current"])
            projected_delta = alpha * (float(primary["energy"]) - float(ground["energy"]))
            primary_k2 = float(primary["k2"])
            descendant_k2 = float(descendant["k2"])
            primary_values.append(primary_k2)
            descendant_values.append(descendant_k2)

            legacy_matches = [
                row for row in atlas
                if row["norb"] == str(nm)
                and row["spin"] == "0"
                and row["parity"] == spec["parity"]
                and row["so5_rep"] == spec["so5_rep"]
                and row["channel_ordinal"] == spec["ordinal"]
            ]
            if nm >= 6 and len(legacy_matches) != 1:
                raise ValueError(f"N={nm} {family}: expected one legacy atlas match")
            legacy = legacy_matches[0] if legacy_matches else None
            if legacy is not None and legacy["paper_classification"] != "P":
                raise ValueError(f"N={nm} {family}: legacy atlas label is not P")

            output.append(
                {
                    "norb": nm,
                    "candidate_family": family,
                    "so5_rep": spec["so5_rep"],
                    "spin": 0,
                    "parity": spec["parity"],
                    "projected_delta": projected_delta,
                    "primary_k2": primary_k2,
                    "descendant_k2": descendant_k2,
                    "dominant_raw_weight": float(primary["dominant_raw_weight"]),
                    "legacy_table_vi_row": int(spec["table_vi_row"]),
                    "legacy_table_vi_delta_n10": float(paper["delta"]),
                    "legacy_atlas_record": "" if legacy is None else legacy["record_id"],
                    "legacy_label": "P" if legacy is None else legacy["paper_classification"],
                    "novelty_status": "legacy_primary_confirmed_not_new",
                    "reason": (
                        "N=5 extends an existing Table-VI family"
                        if legacy is None
                        else "same quantum numbers and channel ordinal as legacy P label"
                    ),
                }
            )

        lower = max(primary_values)
        upper = min(descendant_values)
        if not lower < 0.25 < upper:
            raise ValueError(f"Baseline threshold is outside the stable window for {family}")
        for row in output[-4:]:
            row["common_threshold_lower_open"] = lower
            row["common_threshold_upper_open"] = upper

    write_csv(RESULTS / "primary_novelty_audit.csv", output)
    print(f"audited projected candidate rows: {len(output)}")
    print("genuinely new primary families: 0")
    for family in FAMILIES:
        family_rows = [row for row in output if row["candidate_family"] == family]
        print(
            f"{family}: stable threshold window "
            f"({family_rows[0]['common_threshold_lower_open']:.6g}, "
            f"{family_rows[0]['common_threshold_upper_open']:.6g})"
        )


if __name__ == "__main__":
    main()

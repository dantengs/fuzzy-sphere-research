#!/usr/bin/env python3
"""Build a zero-weight-sector plan for the DQCP K retest queue.

This is deliberately a provenance/planning step.  It does not infer any
primary labels.  For every (N, SO(5), spin, particle-hole) queue channel it
locates one exact zero-weight copy in the existing all-sector spectrum.  The
singlet l=1 generator preserves the SO(5)/particle-hole/discrete-flavour
labels and flips R_y, so the partner sector is then fixed.
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
ATLAS = ROOT / "dqcp_analysis" / "results" / "so5_ffk_atlas"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0])
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def default_sector_states(nm: int) -> Path:
    candidates = [
        ROOT / "dqcp_analysis" / "local_runs" / "20260901T171751_n6_spectrum"
        / "so5_nm6_spectrum_sector_states.csv",
        ROOT / "results" / "so5_nm7_spectrum_sector_states.csv",
        ROOT / "dqcp_analysis" / "local_runs" / "20260901T171905_n8_spectrum"
        / "so5_nm8_spectrum_sector_states.csv",
        ROOT / "dqcp_analysis" / "results" / f"so5_nm{nm}_spectrum_sector_states.csv",
    ]
    for path in candidates:
        if path.is_file() and f"nm{nm}" in path.name.lower():
            return path
    matches = list(ROOT.rglob(f"so5_nm{nm}_spectrum_sector_states.csv"))
    if not matches:
        raise FileNotFoundError(f"No all-sector spectrum found for N={nm}")
    return sorted(matches, key=lambda path: ("local_runs" not in str(path), len(str(path))))[0]


def parity_value(raw: str) -> int:
    return 1 if raw == "+" else -1


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--nm", type=int, required=True)
    parser.add_argument("--queue", type=Path, default=ATLAS / "dqcp_k_retest_queue.csv")
    parser.add_argument("--levels", type=Path, default=ATLAS / "spectrum_levels.csv")
    parser.add_argument("--sector-states", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    sector_path = args.sector_states or default_sector_states(args.nm)
    queue = [row for row in read_csv(args.queue) if int(row["norb"]) == args.nm]
    levels = {row["record_id"]: row for row in read_csv(args.levels)}
    sectors = read_csv(sector_path)

    grouped: dict[tuple[str, int, str], list[dict[str, str]]] = defaultdict(list)
    for row in queue:
        grouped[(row["so5_rep"], int(row["spin"]), row["parity"])].append(row)

    output: list[dict[str, object]] = []
    for (rep, spin, parity), rows in sorted(grouped.items(), key=lambda item: item[0]):
        channel_id = f"n{args.nm}_rep{rep.replace('=', '_').replace('.', 'p')}_l{spin}_p{'p' if parity == '+' else 'm'}"
        atlas_rows = [levels.get(row["record_id"]) for row in rows]
        if any(row is None for row in atlas_rows):
            output.append({
                "nm": args.nm, "channel_id": channel_id, "so5_rep": rep,
                "spin": spin, "parity": parity, "c2": "nan",
                "particle_hole": parity_value(parity), "cartan_x1": 0,
                "cartan_x2": 0, "exchange_x": 0, "source_ry": (-1) ** spin,
                "target_ry": -((-1) ** spin), "queue_count": len(rows),
                "source_basis_dimension": 0, "target_basis_dimension": 0,
                "plan_status": "unreachable_missing_atlas_record",
                "obstruction": "record_id absent from spectrum_levels",
                "sector_states_source": str(sector_path.resolve()),
            })
            continue

        c2 = sum(float(row["c2"]) for row in atlas_rows if row is not None) / len(atlas_rows)
        p = parity_value(parity)
        # Each queue state may occur in several zero-weight copies.  Intersect
        # those label sets, then choose the smallest source/target basis pair.
        label_sets: list[set[tuple[int, int, int, int, int]]] = []
        for atlas in atlas_rows:
            energy = float(atlas["energy"])
            matches = {
                (
                    int(state["particle_hole"]), int(state["cartan_x1"]),
                    int(state["cartan_x2"]), int(state["exchange_x"]),
                    int(state["rotation_y"]),
                )
                for state in sectors
                if abs(float(state["energy"]) - energy) <= 2e-6
                and int(state["ell"]) == spin
                and int(state["particle_hole"]) == p
                and abs(float(state["c2"]) - c2) <= 2e-4
            }
            label_sets.append(matches)
        common = set.intersection(*label_sets) if label_sets else set()
        common = {labels for labels in common if labels[4] == (-1) ** spin}
        if not common:
            output.append({
                "nm": args.nm, "channel_id": channel_id, "so5_rep": rep,
                "spin": spin, "parity": parity, "c2": f"{c2:.16g}",
                "particle_hole": p, "cartan_x1": 0, "cartan_x2": 0,
                "exchange_x": 0, "source_ry": (-1) ** spin,
                "target_ry": -((-1) ** spin), "queue_count": len(rows),
                "source_basis_dimension": 0, "target_basis_dimension": 0,
                "plan_status": "unreachable_no_common_zero_weight_copy",
                "obstruction": "queued levels do not share one resolved zero-weight discrete sector",
                "sector_states_source": str(sector_path.resolve()),
            })
            continue

        dimensions: dict[tuple[int, int, int, int, int], tuple[int, int]] = {}
        for labels in common:
            p0, z1, z2, x, ry = labels
            source_dims = [
                int(state["basis_dimension"]) for state in sectors
                if (int(state["particle_hole"]), int(state["cartan_x1"]),
                    int(state["cartan_x2"]), int(state["exchange_x"]),
                    int(state["rotation_y"])) == labels
            ]
            target_labels = (p0, z1, z2, x, -ry)
            target_dims = [
                int(state["basis_dimension"]) for state in sectors
                if (int(state["particle_hole"]), int(state["cartan_x1"]),
                    int(state["cartan_x2"]), int(state["exchange_x"]),
                    int(state["rotation_y"])) == target_labels
            ]
            if source_dims and target_dims:
                dimensions[labels] = (source_dims[0], target_dims[0])
        if not dimensions:
            output.append({
                "nm": args.nm, "channel_id": channel_id, "so5_rep": rep,
                "spin": spin, "parity": parity, "c2": f"{c2:.16g}",
                "particle_hole": p, "cartan_x1": 0, "cartan_x2": 0,
                "exchange_x": 0, "source_ry": (-1) ** spin,
                "target_ry": -((-1) ** spin), "queue_count": len(rows),
                "source_basis_dimension": 0, "target_basis_dimension": 0,
                "plan_status": "unreachable_missing_ry_partner_basis",
                "obstruction": "singlet l=1 generator requires same discrete labels and opposite R_y",
                "sector_states_source": str(sector_path.resolve()),
            })
            continue

        chosen = min(dimensions, key=lambda labels: sum(dimensions[labels]))
        source_dim, target_dim = dimensions[chosen]
        p0, z1, z2, x, ry = chosen
        output.append({
            "nm": args.nm, "channel_id": channel_id, "so5_rep": rep,
            "spin": spin, "parity": parity, "c2": f"{c2:.16g}",
            "particle_hole": p0, "cartan_x1": z1, "cartan_x2": z2,
            "exchange_x": x, "source_ry": ry, "target_ry": -ry,
            "queue_count": len(rows), "source_basis_dimension": source_dim,
            "target_basis_dimension": target_dim, "plan_status": "reachable",
            "obstruction": "none",
            "sector_states_source": str(sector_path.resolve()),
        })

    if not output:
        raise RuntimeError(f"Queue contains no rows for N={args.nm}")
    write_csv(args.out, output)
    reachable = sum(row["plan_status"] == "reachable" for row in output)
    print(f"N={args.nm}: {reachable}/{len(output)} channels reachable; wrote {args.out}")


if __name__ == "__main__":
    main()

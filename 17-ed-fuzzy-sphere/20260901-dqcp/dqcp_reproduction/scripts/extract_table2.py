#!/usr/bin/env python3
"""Extract the 12 Table-II operator levels at N_orb=6..10."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


# (display name, ell, parity, SO(5) rep, occurrence, paper Delta by N_orb)
TARGETS = [
    ("I", 0, +1, "1", 0, (0.000, 0.000, 0.000, 0.000, 0.000)),
    ("phi", 0, -1, "5", 0, (0.586, 0.583, 0.583, 0.584, 0.585)),
    ("T", 0, +1, "14", 0, (1.463, 1.455, 1.452, 1.454, 1.458)),
    ("J", 1, +1, "10", 0, (2.000, 2.000, 2.000, 2.000, 2.000)),
    ("M_6pi", 0, -1, "30", 0, (2.582, 2.567, 2.562, 2.565, 2.571)),
    ("S", 0, +1, "1", 1, (2.937, 2.894, 2.865, 2.845, 2.831)),
    ("stress", 2, +1, "1", 0, (3.000, 3.000, 3.000, 3.000, 3.000)),
    ("X_35", 1, -1, "35", 0, (3.037, 3.030, 3.028, 3.028, 3.031)),
    ("X_10", 1, +1, "10", 1, (3.183, 3.176, 3.171, 3.167, 3.164)),
    ("X_14", 2, +1, "14", 0, (3.283, 3.315, 3.325, 3.330, 3.333)),
    ("M_8pi", 0, +1, "55", 0, (3.908, 3.887, 3.881, 3.885, 3.895)),
    ("S_minus", 0, -1, "1", 0, (5.372, 5.373, 5.366, 5.354, 5.338)),
]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("spectrum_csv", type=Path)
    parser.add_argument("comparison_csv", type=Path)
    parser.add_argument("--norb", type=int)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()

    with args.spectrum_csv.open(encoding="utf-8", newline="") as handle:
        levels = list(csv.DictReader(handle))
    levels.sort(key=lambda row: float(row["delta"]))
    norb = args.norb if args.norb is not None else int(levels[0]["nm"])
    if norb not in range(6, 11):
        raise SystemExit(f"Table II contains N_orb=6..10, got {norb}")

    output = []
    for name, ell, parity, rep, occurrence, paper_values in TARGETS:
        paper_delta = paper_values[norb - 6]
        candidates = [
            row for row in levels
            if int(row["ell"]) == ell
            and int(row["particle_hole"]) == parity
            and row["so5_rep"] == rep
        ]
        if len(candidates) <= occurrence:
            raise SystemExit(f"Could not identify {name}: only {len(candidates)} candidates")
        state = candidates[occurrence]
        computed = float(state["delta"])
        output.append({
            "norb": norb,
            "operator": name,
            "ell": ell,
            "particle_hole": parity,
            "so5_rep": rep,
            "delta_computed": f"{computed:.9f}",
            "delta_paper": f"{paper_delta:.6f}",
            "difference": f"{computed - paper_delta:+.9f}",
            "absolute_error": f"{abs(computed - paper_delta):.9f}",
        })

    args.comparison_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.comparison_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=output[0].keys())
        writer.writeheader()
        writer.writerows(output)
    print(f"wrote {args.comparison_csv}")

    if args.plot:
        import matplotlib.pyplot as plt

        names = [row["operator"] for row in output]
        computed = [float(row["delta_computed"]) for row in output]
        paper = [float(row["delta_paper"]) for row in output]
        y = list(range(len(names)))
        fig, ax = plt.subplots(figsize=(8.6, 6.3), constrained_layout=True)
        for yi, x0, x1 in zip(y, paper, computed):
            ax.plot([x0, x1], [yi, yi], color="#9ca3af", linewidth=1.2, zorder=1)
        ax.scatter(paper, y, marker="x", s=52, linewidths=1.8, color="#dc2626", label="PRX Table II")
        ax.scatter(computed, y, marker="o", s=38, color="#2563eb", label="this reproduction")
        ax.set_yticks(y, names)
        ax.invert_yaxis()
        ax.set_xlabel("scaling dimension $\\Delta$")
        ax.set_title(f"SO(5) DQCP: N$_{{orb}}$={norb} Table-II reproduction")
        ax.grid(axis="x", alpha=0.2)
        ax.legend(frameon=False)
        args.plot.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(args.plot, dpi=180)
        plt.close(fig)
        print(f"wrote {args.plot}")


if __name__ == "__main__":
    main()

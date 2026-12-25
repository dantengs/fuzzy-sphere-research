#!/usr/bin/env python3
"""Create a dependency-free SVG spectrum plot from the Julia CSV output."""

from __future__ import annotations

import argparse
import csv
import html
from pathlib import Path


COLORS = {
    "1": "#111827",
    "5": "#2563eb",
    "10": "#dc2626",
    "14": "#059669",
    "30": "#7c3aed",
    "35": "#ea580c",
    "35prime": "#ca8a04",
    "55": "#0891b2",
}


def svg_circle(x: float, y: float, color: str, parity: int) -> str:
    fill = color if parity > 0 else "white"
    return (
        f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.2" fill="{fill}" '
        f'stroke="{color}" stroke-width="1.8"/>'
    )


def plot_png(rows: list[dict[str, str]], output: Path, max_delta: float) -> None:
    """Optional raster output when matplotlib is available."""
    import matplotlib.pyplot as plt

    reps = sorted({row["so5_rep"] for row in rows})
    offsets = {rep: (index - (len(reps) - 1) / 2) * 0.035 for index, rep in enumerate(reps)}
    fig, ax = plt.subplots(figsize=(9, 6.2), constrained_layout=True)
    for rep in reps:
        for parity, marker, face in ((1, "o", COLORS.get(rep, "#6b7280")), (-1, "o", "white")):
            selected = [row for row in rows if row["so5_rep"] == rep and int(row["particle_hole"]) == parity]
            if not selected:
                continue
            x = [int(row["ell"]) + offsets[rep] for row in selected]
            y = [float(row["delta"]) for row in selected]
            ax.scatter(x, y, s=38, marker=marker, facecolors=face,
                       edgecolors=COLORS.get(rep, "#6b7280"), linewidths=1.5,
                       label=f"SO(5) {rep}, P={parity:+d}")
    ax.set(xlabel="sphere spin $\\ell$", ylabel="scaled dimension $\\Delta$",
           ylim=(-0.08, max_delta), title="SO(5) DQCP fuzzy-sphere spectrum")
    ax.set_xticks(range(max(4, max(int(row["ell"]) for row in rows)) + 1))
    ax.grid(alpha=0.2)
    ax.legend(ncol=3, fontsize=8, frameon=False)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("csv_path", type=Path)
    parser.add_argument("svg_path", type=Path)
    parser.add_argument("--max-delta", type=float, default=6.0)
    args = parser.parse_args()

    with args.csv_path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    rows = [row for row in rows if float(row["delta"]) <= args.max_delta and int(row["ell"]) >= 0]
    if not rows:
        raise SystemExit("No states in requested Delta range")

    if args.svg_path.suffix.lower() == ".png":
        plot_png(rows, args.svg_path, args.max_delta)
        print(f"wrote {args.svg_path}")
        return

    width, height = 900, 620
    left, right, top, bottom = 85, 35, 45, 85
    plot_w, plot_h = width - left - right, height - top - bottom
    max_ell = max(4, max(int(row["ell"]) for row in rows))
    reps = sorted({row["so5_rep"] for row in rows}, key=lambda value: (int(value.replace("prime", "")) if value.replace("prime", "").isdigit() else 999, value))
    offsets = {rep: (index - (len(reps) - 1) / 2) * 0.035 for index, rep in enumerate(reps)}

    def sx(ell: int, rep: str) -> float:
        return left + (ell + offsets.get(rep, 0.0)) / max_ell * plot_w

    def sy(delta: float) -> float:
        return top + (args.max_delta - delta) / args.max_delta * plot_h

    chunks = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<style>text{font-family:Segoe UI,Arial,sans-serif;fill:#111827}.tick{font-size:13px}.label{font-size:17px}.title{font-size:21px;font-weight:600}.legend{font-size:12px}</style>',
        f'<text x="{width/2}" y="27" text-anchor="middle" class="title">SO(5) DQCP fuzzy-sphere spectrum</text>',
    ]

    for delta in range(int(args.max_delta) + 1):
        y = sy(float(delta))
        chunks.append(f'<line x1="{left}" y1="{y:.2f}" x2="{width-right}" y2="{y:.2f}" stroke="#e5e7eb"/>')
        chunks.append(f'<text x="{left-12}" y="{y+4:.2f}" text-anchor="end" class="tick">{delta}</text>')
    for ell in range(max_ell + 1):
        x = sx(ell, "1")
        chunks.append(f'<line x1="{x:.2f}" y1="{top}" x2="{x:.2f}" y2="{height-bottom}" stroke="#f3f4f6"/>')
        chunks.append(f'<text x="{x:.2f}" y="{height-bottom+25}" text-anchor="middle" class="tick">{ell}</text>')

    chunks.extend([
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{height-bottom}" stroke="#111827" stroke-width="1.4"/>',
        f'<line x1="{left}" y1="{height-bottom}" x2="{width-right}" y2="{height-bottom}" stroke="#111827" stroke-width="1.4"/>',
        f'<text x="{left + plot_w/2}" y="{height-25}" text-anchor="middle" class="label">sphere spin ell</text>',
        f'<text x="24" y="{top + plot_h/2}" text-anchor="middle" transform="rotate(-90 24 {top + plot_h/2})" class="label">scaled dimension Delta</text>',
    ])

    for row in rows:
        rep = row["so5_rep"]
        color = COLORS.get(rep, "#6b7280")
        chunks.append(svg_circle(sx(int(row["ell"]), rep), sy(float(row["delta"])), color, int(row["particle_hole"])))

    legend_x, legend_y = left + 8, top + 17
    for index, rep in enumerate(reps):
        x = legend_x + (index % 5) * 112
        y = legend_y + (index // 5) * 22
        color = COLORS.get(rep, "#6b7280")
        chunks.append(svg_circle(x, y - 4, color, 1))
        chunks.append(f'<text x="{x+9}" y="{y}" class="legend">SO(5) {html.escape(rep)}</text>')
    parity_x = width - 215
    chunks.append(svg_circle(parity_x, legend_y - 4, "#374151", 1))
    chunks.append(f'<text x="{parity_x+9}" y="{legend_y}" class="legend">P=+1</text>')
    chunks.append(svg_circle(parity_x + 78, legend_y - 4, "#374151", -1))
    chunks.append(f'<text x="{parity_x+87}" y="{legend_y}" class="legend">P=-1</text>')

    chunks.append('</svg>')
    args.svg_path.parent.mkdir(parents=True, exist_ok=True)
    args.svg_path.write_text("\n".join(chunks), encoding="utf-8")
    print(f"wrote {args.svg_path}")


if __name__ == "__main__":
    main()

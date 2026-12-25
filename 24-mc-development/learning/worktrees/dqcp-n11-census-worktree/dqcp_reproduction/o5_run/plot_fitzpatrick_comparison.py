#!/usr/bin/env python3
"""Publication comparison figure for the O(5) Fitzpatrick-generator run."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image


# Editable text in the vector exports is mandatory.
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams.update(
    {
        "font.size": 7.2,
        "axes.labelsize": 7.5,
        "axes.titlesize": 8.2,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 6.8,
        "ytick.labelsize": 6.8,
        "legend.fontsize": 6.5,
        "legend.frameon": False,
        "lines.linewidth": 1.5,
    }
)

RAW = "#767676"
RAW_LIGHT = "#CFCECE"
FIT = "#0F4D92"
FIT_LIGHT = "#8FB4D9"
N6 = "#0F4D92"
N7 = "#42949E"
GAIN = "#2E9E44"
DESC = "#B64342"
BLACK = "#272727"


def read_row(path: Path) -> dict[str, str]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 1:
        raise ValueError(f"Expected exactly one row in {path}, found {len(rows)}")
    return rows[0]


def f(row: dict[str, str], key: str) -> float:
    return float(row[key])


def seq(row: dict[str, str], key: str) -> np.ndarray:
    return np.asarray([float(value) for value in row[key].split(";")], dtype=float)


def add_panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(
        -0.10,
        1.04,
        label,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=9,
        fontweight="bold",
        color=BLACK,
    )


def grouped_bars(
    ax: plt.Axes,
    categories: list[str],
    raw: np.ndarray,
    fit: np.ndarray,
    *,
    ylabel: str,
    log: bool,
) -> None:
    x = np.arange(len(categories), dtype=float)
    width = 0.36
    bars_raw = ax.bar(
        x - width / 2,
        raw,
        width,
        color=RAW_LIGHT,
        edgecolor=RAW,
        linewidth=0.7,
        label="Raw Hamiltonian density",
        zorder=2,
    )
    bars_fit = ax.bar(
        x + width / 2,
        fit,
        width,
        color=FIT_LIGHT,
        edgecolor=FIT,
        linewidth=0.8,
        hatch="///",
        label="Three-anchor fit",
        zorder=3,
    )
    ax.set_xticks(x, categories)
    ax.set_ylabel(ylabel)
    if log:
        ax.set_yscale("log")
    ax.grid(axis="y", color="#E6E6E6", linewidth=0.6, zorder=0)
    ratios = raw / fit
    for bar, ratio in zip(bars_fit, ratios, strict=True):
        y = bar.get_height()
        ax.annotate(
            f"{ratio:.1f}×",
            (bar.get_x() + bar.get_width() / 2, y),
            xytext=(0, 3),
            textcoords="offset points",
            ha="center",
            va="bottom",
            color=GAIN,
            fontsize=6.1,
            fontweight="bold",
        )
    ax.margins(x=0.05)


def write_source_data(path: Path, rows: dict[int, dict[str, str]]) -> None:
    records: list[dict[str, object]] = []
    for n, row in rows.items():
        for irrep, stem in (("phi", "phi"), ("T2", "t2")):
            records.extend(
                [
                    {
                        "panel": "direction_error",
                        "N_orb": n,
                        "irrep": irrep,
                        "variant": "raw",
                        "value": 1.0 - f(row, f"fidelity_{stem}_raw"),
                    },
                    {
                        "panel": "direction_error",
                        "N_orb": n,
                        "irrep": irrep,
                        "variant": "fit",
                        "value": 1.0 - f(row, f"fidelity_{stem}_improved"),
                    },
                    {
                        "panel": "amplitude_error",
                        "N_orb": n,
                        "irrep": irrep,
                        "variant": "raw",
                        "value": f(row, f"amp_error_{stem}_raw"),
                    },
                    {
                        "panel": "amplitude_error",
                        "N_orb": n,
                        "irrep": irrep,
                        "variant": "fit",
                        "value": f(row, f"amp_error_{stem}_improved"),
                    },
                ]
            )
        for mode, value in enumerate(seq(row, "k2_spectrum_singlet"), start=1):
            records.append(
                {
                    "panel": "k2_spectrum",
                    "N_orb": n,
                    "irrep": f"singlet_mode_{mode}",
                    "variant": "fit",
                    "value": value,
                }
            )
        for operator, raw_key, fit_key in (
            ("S", "lambda_s_raw", "lambda_s_k"),
            ("T2", "lambda_t2_raw", "lambda_t2_k"),
        ):
            records.append(
                {
                    "panel": "ope",
                    "N_orb": n,
                    "irrep": operator,
                    "variant": "raw",
                    "value": f(row, raw_key),
                }
            )
            records.append(
                {
                    "panel": "ope",
                    "N_orb": n,
                    "irrep": operator,
                    "variant": "K-projected",
                    "value": f(row, fit_key),
                }
            )
        for variant, key in (
            ("raw mixed state 1", "lambda_sprime_raw_candidate"),
            ("raw mixed state 2", "lambda_sprime_raw_partner"),
            ("K-projected primary", "lambda_sprime_k_candidate"),
        ):
            records.append(
                {
                    "panel": "ope",
                    "N_orb": n,
                    "irrep": "Sprime",
                    "variant": variant,
                    "value": f(row, key),
                }
            )

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["panel", "N_orb", "irrep", "variant", "value"]
        )
        writer.writeheader()
        writer.writerows(records)


def build_figure(rows: dict[int, dict[str, str]], output_base: Path) -> None:
    fig = plt.figure(figsize=(7.2, 5.9), facecolor="white")
    grid = fig.add_gridspec(
        2,
        3,
        height_ratios=[1.18, 1.0],
        left=0.08,
        right=0.985,
        bottom=0.11,
        top=0.91,
        wspace=0.38,
        hspace=0.47,
    )
    ax_a = fig.add_subplot(grid[0, :])
    ax_b = fig.add_subplot(grid[1, 0])
    ax_c = fig.add_subplot(grid[1, 1])
    ax_d = fig.add_subplot(grid[1, 2])

    # a — hero: complete scalar-singlet K^dagger K spectrum.
    mode_x = np.arange(4)
    mode_labels = [r"$0$", r"$S$", r"$S'$", r"$\partial^2 S$"]
    floor = 5e-15
    ax_a.axhspan(floor, 0.8, color="#E8F2FA", alpha=0.85, zorder=0)
    ax_a.axhline(0.8, color=FIT, linestyle="--", linewidth=0.9, alpha=0.75)
    ax_a.text(
        3.05,
        0.64,
        r"analysis threshold $\kappa=0.8$",
        color=FIT,
        fontsize=6.3,
        ha="right",
        va="top",
    )
    for n, color, offset, marker in ((6, N6, -0.07, "o"), (7, N7, 0.07, "s")):
        values = np.maximum(np.abs(seq(rows[n], "k2_spectrum_singlet")), floor)
        ax_a.plot(
            mode_x + offset,
            values,
            color=color,
            marker=marker,
            markersize=5.2,
            markeredgecolor="white",
            markeredgewidth=0.6,
            label=fr"$N_{{\rm orb}}={n}$",
            zorder=4,
        )
        ax_a.scatter(
            mode_x[-1] + offset,
            values[-1],
            s=42,
            facecolor=DESC,
            edgecolor="white",
            linewidth=0.7,
            marker="D",
            zorder=5,
        )
    ax_a.set_yscale("log")
    ax_a.set_ylim(2e-15, 8)
    ax_a.set_xticks(mode_x, mode_labels)
    ax_a.set_ylabel(r"singlet eigenvalue $\kappa$ of $K^\dagger K$")
    ax_a.set_title(
        r"Three primary near-zero modes are separated from the $\partial^2S$ descendant",
        loc="left",
        pad=5,
        fontweight="bold",
    )
    ax_a.grid(axis="y", which="major", color="#E3E3E3", linewidth=0.6)
    ax_a.legend(loc="upper left", ncol=2, handletextpad=0.5, columnspacing=1.2)
    ax_a.text(
        0.995,
        0.03,
        r"Exact numerical zeros are displayed at $5\times10^{-15}$",
        transform=ax_a.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.0,
        color=RAW,
    )
    add_panel_label(ax_a, "a")

    # b — direction purity in two holdout irreps.
    categories = ["$\\phi$\nN=6", "$\\phi$\nN=7", "$T_2$\nN=6", "$T_2$\nN=7"]
    direction_raw = np.asarray(
        [
            1 - f(rows[6], "fidelity_phi_raw"),
            1 - f(rows[7], "fidelity_phi_raw"),
            1 - f(rows[6], "fidelity_t2_raw"),
            1 - f(rows[7], "fidelity_t2_raw"),
        ]
    )
    direction_fit = np.asarray(
        [
            1 - f(rows[6], "fidelity_phi_improved"),
            1 - f(rows[7], "fidelity_phi_improved"),
            1 - f(rows[6], "fidelity_t2_improved"),
            1 - f(rows[7], "fidelity_t2_improved"),
        ]
    )
    grouped_bars(
        ax_b,
        categories,
        direction_raw,
        direction_fit,
        ylabel=r"direction error $1-F$",
        log=True,
    )
    ax_b.set_title("Holdout direction", loc="left", fontweight="bold")
    add_panel_label(ax_b, "b")

    # c — Ward-amplitude normalization in the same holdout irreps.
    amplitude_raw = np.asarray(
        [
            f(rows[6], "amp_error_phi_raw"),
            f(rows[7], "amp_error_phi_raw"),
            f(rows[6], "amp_error_t2_raw"),
            f(rows[7], "amp_error_t2_raw"),
        ]
    )
    amplitude_fit = np.asarray(
        [
            f(rows[6], "amp_error_phi_improved"),
            f(rows[7], "amp_error_phi_improved"),
            f(rows[6], "amp_error_t2_improved"),
            f(rows[7], "amp_error_t2_improved"),
        ]
    )
    grouped_bars(
        ax_c,
        categories,
        amplitude_raw,
        amplitude_fit,
        ylabel=r"amplitude error $|A/\sqrt{2\Delta}-1|$",
        log=False,
    )
    ax_c.set_ylim(0, 0.145)
    ax_c.set_title("Holdout normalization", loc="left", fontweight="bold")
    add_panel_label(ax_c, "c")

    # d — lowest OPEs are invariant; the high singlet requires reconstruction.
    x_ops = np.arange(3, dtype=float)
    op_labels = [r"$S$", r"$T_2$", "$S'$ mixed\nwindow"]
    offsets = {6: -0.09, 7: 0.09}
    colors = {6: N6, 7: N7}
    markers = {6: "o", 7: "s"}
    for n in (6, 7):
        color = colors[n]
        offset = offsets[n]
        # Lowest operators: raw open symbol, projected filled symbol at same value.
        for xpos, raw_key, fit_key in (
            (0, "lambda_s_raw", "lambda_s_k"),
            (1, "lambda_t2_raw", "lambda_t2_k"),
        ):
            ax_d.scatter(
                xpos + offset,
                f(rows[n], raw_key),
                s=38,
                facecolor="white",
                edgecolor=RAW,
                linewidth=1.0,
                marker=markers[n],
                zorder=3,
            )
            ax_d.scatter(
                xpos + offset,
                f(rows[n], fit_key),
                s=13,
                facecolor=color,
                edgecolor=color,
                marker=markers[n],
                zorder=4,
            )
        raw_low = f(rows[n], "lambda_sprime_raw_candidate")
        raw_high = f(rows[n], "lambda_sprime_raw_partner")
        xsp = 2 + offset
        ax_d.plot([xsp, xsp], [raw_low, raw_high], color=RAW, linewidth=2.0, zorder=2)
        ax_d.scatter(
            [xsp, xsp],
            [raw_low, raw_high],
            s=20,
            facecolor="white",
            edgecolor=RAW,
            linewidth=0.8,
            marker=markers[n],
            zorder=3,
        )
        ax_d.scatter(
            xsp,
            f(rows[n], "lambda_sprime_k_candidate"),
            s=34,
            facecolor=color,
            edgecolor="white",
            linewidth=0.6,
            marker="D",
            zorder=5,
        )
    ax_d.set_yscale("log")
    ax_d.set_ylim(3e-4, 1.4)
    ax_d.set_xticks(x_ops, op_labels)
    ax_d.set_ylabel(r"OPE magnitude $|\lambda|$")
    ax_d.set_title("OPE consequence", loc="left", fontweight="bold")
    ax_d.grid(axis="y", which="major", color="#E6E6E6", linewidth=0.6)
    ax_d.text(
        0.47,
        0.91,
        "raw = K\n(lowest states)",
        transform=ax_d.transAxes,
        ha="center",
        va="top",
        fontsize=6.1,
        color=RAW,
    )
    ax_d.text(
        0.64,
        0.20,
        "grey span =\nraw mixed doublet",
        transform=ax_d.transAxes,
        ha="center",
        va="bottom",
        fontsize=5.9,
        color=RAW,
    )
    add_panel_label(ax_d, "d")

    fig.text(
        0.50,
        0.475,
        "Encoding: raw = grey/open; three-anchor fit = blue hatched; "
        r"$K^\dagger K$ primary = colored diamond; descendant = red diamond",
        ha="center",
        va="center",
        fontsize=6.2,
        color=RAW,
    )
    fig.suptitle(
        r"O(5) fuzzy sphere: conformal-generator improvement at $N_{\rm orb}=6,7$",
        x=0.08,
        y=0.985,
        ha="left",
        fontsize=10,
        fontweight="bold",
        color=BLACK,
    )
    fig.text(
        0.08,
        0.025,
        "Deterministic exact-diagonalization point estimates; no stochastic error bars. "
        "Only N=6,7 are shown; the S′ raw span is state mixing, not an uncertainty interval.",
        ha="left",
        va="bottom",
        fontsize=6.1,
        color=RAW,
    )

    output_base.parent.mkdir(parents=True, exist_ok=True)
    svg_path = output_base.with_suffix(".svg")
    fig.savefig(svg_path, bbox_inches="tight")
    # Matplotlib emits trailing spaces in multi-line SVG path data.  Removing
    # them keeps repository whitespace checks clean without changing geometry.
    svg_lines = svg_path.read_text(encoding="utf-8").splitlines()
    svg_path.write_text(
        "\n".join(line.rstrip() for line in svg_lines) + "\n", encoding="utf-8"
    )
    fig.savefig(output_base.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(output_base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(
        output_base.with_suffix(".tiff"),
        dpi=600,
        bbox_inches="tight",
        pil_kwargs={"compression": "tiff_lzw"},
    )
    plt.close(fig)


def main() -> None:
    root = Path(__file__).resolve().parent
    rows = {
        6: read_row(
            root
            / "results_fitzpatrick_final"
            / "n6"
            / "generator_ope_comparison.csv"
        ),
        7: read_row(
            root
            / "results_fitzpatrick_final"
            / "n7"
            / "generator_ope_comparison.csv"
        ),
    }
    if not all(row["generator_fit_accepted"].lower() == "true" for row in rows.values()):
        raise RuntimeError("Refusing to plot an unaccepted generator fit")

    out_dir = root / "figures_fitzpatrick"
    out_dir.mkdir(parents=True, exist_ok=True)
    output_base = out_dir / "o5_fitzpatrick_comparison"
    write_source_data(out_dir / "o5_fitzpatrick_comparison_source_data.csv", rows)
    build_figure(rows, output_base)

    png = output_base.with_suffix(".png")
    with Image.open(png) as image:
        print(f"preview={png}")
        print(f"preview_pixels={image.width}x{image.height}")
    svg_text = output_base.with_suffix(".svg").read_text(encoding="utf-8")
    print(f"svg_text_nodes={svg_text.count('<text')}")
    for suffix in (".svg", ".pdf", ".png", ".tiff"):
        path = output_base.with_suffix(suffix)
        print(f"export={path} bytes={path.stat().st_size}")


if __name__ == "__main__":
    main()

"""Render the measured thread scaling and independent three-worker checks."""
import csv
from pathlib import Path
import sys

from placement import CHANNELS, METHOD, need
from figures import BLUE, GREEN, GREY, NAVY, ORANGE, finish, mpl, plt, settings
from matplotlib.ticker import PercentFormatter


def read(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def plot(folder, out):
    trials = [r for r in read(folder/"performance.csv") if r["N"] == "12" and
              r["method"] == METHOD[r["group"]]]
    batches = read(folder/"concurrent.csv")
    need(all(r["matched"] == r["scaling_ok"] == "True" for r in trials), "unmatched precision")
    need([r["budget"] for r in batches] == ["48", "96"], "missing three-worker timings")
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 6.), gridspec_kw={"width_ratios":[1.,1.,.92]})
    fig.subplots_adjust(left=.065, right=.963, top=.70, bottom=.267, wspace=.29)
    fig.text(.041, .913, "N = 12    EPYC 9755 上的一次往返", fontsize=19, weight="bold")
    fig.text(.041, .836, "同一起点、相同键维和停止阈值。整程包含状态恢复、两次单向扫和物理读数。每个物理核只用一个硬件线程。",
             color=GREY)
    left, middle, right = axes
    for a, title in zip(axes, ("相对单核的整程加速比", "整程并行效率", "三路同时运行的实测用时")):
        a.set_title(title, loc="left")
        a.grid(axis="x", visible=False)
    for key, label, color, marker in zip(CHANNELS, ("真空与 S", "J", "T"), (GREEN, BLUE, ORANGE), ("s","o","^")):
        group = sorted((r for r in trials if r["group"] == key and int(r["threads"]) >= 8),
                       key=lambda r: int(r["threads"]))
        x = [int(r["threads"]) for r in group]
        need(x == ([8,16,32] if key=="pair" else [8,16,32,64]), key)
        for ax, metric in ((left,"elapsed_speedup"), (middle,"elapsed_efficiency")):
            y = [float(r[metric]) for r in group]
            ax.plot(x, y, marker=marker, color=color, linewidth=1.8, markersize=6.5, markeredgewidth=.7,
                    markeredgecolor="white", label=label)
    for ax in (left, middle):
        ax.set_xscale("log", base=2)
        ax.set_xticks([8,16,32,64], ["8","16","32","64"])
        ax.set_xlim(7,74)
        ax.set_xlabel("每路物理核数")
    left.set_ylim(0,16)
    left.set_yticks([0,4,8,12,16], ["0","4×","8×","12×","16×"])
    middle.set_ylim(0,.8)
    middle.set_yticks([0,.2,.4,.6,.8])
    middle.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    times = [float(r["wall_s"]) for r in batches]
    costs = [float(r["worker_core_h"]) for r in batches]
    bars = right.bar([0,1], times, width=.55, color=(NAVY, BLUE))
    right.set_xticks([0,1], ["3 × 16 核", "3 × 32 核"])
    right.set_ylabel("三路历时（秒）")
    right.set_ylim(0, max(times)*1.2)
    for i, rect in enumerate(bars):
        right.text(i, times[i]+7, f"{times[i]:.1f} 秒", ha="center", weight="bold")
        right.text(i, .45*times[i], f"{costs[i]:.2f}\n物理核时", ha="center", va="center", color="white")
    fig.legend(*left.get_legend_handles_labels(), loc="lower center", bbox_to_anchor=(.326,.093), ncol=3)
    fig.text(.041,.045,"真空与 S 共用键维 3000，J、T 各用 4000。效率等于加速比除以物理核数。右图按进程起止时刻计，核时按各路实际占用相加。",
             fontsize=10, color=GREY)
    finish(fig, out/"scaling.png", "Measured N=12 two-sweep strong scaling and independent concurrent timings.")


if __name__ == "__main__":
    out = Path(sys.argv[-1])
    out.mkdir(exist_ok=True, parents=True)
    with mpl.rc_context(settings()):
        plot(Path(sys.argv[1]), out)

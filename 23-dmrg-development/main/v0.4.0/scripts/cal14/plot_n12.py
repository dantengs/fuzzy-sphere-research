"""Plot only N=12 DMRG measurements and their stored solver RSS samples, without running solvers."""
import csv
from pathlib import Path
import sys

import numpy as np

from scalar import need, pair_functions
from figures import BLUE, GREEN, GREY, NAVY, ORANGE, finish, mpl, plt, settings
from resources import load, summarize, trace
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter, MaxNLocator


def table(path, labels):
    with path.open(encoding="utf-8") as source:
        return [{k: float(v) if k in labels else v for k, v in row.items()}
                for row in csv.DictReader(source) if row["N"] == "12"]


def memory(folder, points, out):
    series = table(folder/"memory.csv", {"g", "concurrent_sample_gib", "concurrent_stage_bound_gib"})
    rows = [r for r in series if r["scope"] in ("standard", "raised")]
    rows.sort(key=lambda r: (r["scope"] == "raised", r["g"]))
    candidate = points["final"]
    source = {r[0]["job"]: r for r in load(folder/"dmrg")}
    jobs = [source[candidate[k+"_job"]] for k in ("pair", "current", "stress")]
    check = summarize(jobs)
    peak = check["concurrent_sample_gib"]
    need(all(len(r[-1]) == 1 and r[-1][0]["stage"] == "solve" for r in jobs), "unexpected stage")
    stages = [r[-1][0] for r in jobs]
    t, total, _, _ = np.array(list(trace(stages))).T
    stack = []
    for s in stages:
        times, rss, _, _ = np.array(list(trace([s]))).T
        i = np.searchsorted(times, t, side="right")-1
        stack.append(np.where(i >= 0, rss[i], 0)/2**20)
    need(abs(max(total)/2**20-peak) < 1e-8 and abs(max(np.sum(stack, axis=0))-peak) < 1e-8,
         "simultaneous RSS sample mismatch")
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 5.9))
    fig.subplots_adjust(left=.126, right=.965, top=.714, bottom=.242, wspace=.315)
    fig.text(.04, .915, "N = 12   各耦合点的并发内存峰值", fontsize=19, weight="bold")
    fig.text(.04, .842, "按同一时刻的进程常驻内存（RSS）相加，约每秒采样一次。只计对应耦合的生产求解进程。", color=GREY)
    a.set_title("各次扫描与加精，按耦合和键维分组", loc="left")
    a.grid(axis="y", visible=False)
    colors = [BLUE if r["scope"] == "standard" else ORANGE for r in rows]
    values = [r["concurrent_sample_gib"] for r in rows]
    a.barh(range(len(rows)), values, height=.54, color=colors)
    a.set_yticks(range(len(rows)), [f'{r["g"]:.8f}' for r in rows])
    a.invert_yaxis()
    a.set_xlim(0, max(values)*1.23)
    for i, val in enumerate(values):
        a.annotate(f"{val:.2f}", (val, i), xytext=(5, 0), textcoords="offset points", va="center", fontsize=10)
    a.set_xlabel("并发峰值（GiB）")
    a.xaxis.set_major_locator(MaxNLocator(nbins=5))
    a.legend(handles=[Line2D([], [], color=c, lw=7, label=l) for c, l in (
        (BLUE, "初筛及标准档"), (ORANGE, "升档复查"))], loc="upper right", fontsize=9)
    b.set_title(f'候选点 g = {candidate["g"]:.8f} 的标准档', loc="left")
    x = (t-min(t))/60
    b.stackplot(x, stack, step="post", colors=[GREEN, BLUE, "#A7CFE3"], labels=["真空与 S", "J", "T"])
    i = np.argmax(total)
    b.scatter([x[i]], [peak], s=35, color=ORANGE, zorder=10, edgecolors="white", linewidths=.8)
    b.annotate(f"{peak:.2f} GiB", (x[i], peak), xytext=(6, 7), textcoords="offset points",
               color=ORANGE, weight="bold", fontsize=11)
    b.set_ylim(0, peak*1.25)
    b.set_xlim(0, max(x))
    b.set_ylabel("并发 RSS（GiB）")
    b.set_xlabel("自首个求解进程启动以来的时间（分钟）")
    b.legend(loc="upper right", ncol=3, handlelength=1.1, columnspacing=1., fontsize=9)
    fig.text(.04, .081, "标准档包含同一 g 的初筛和加精。真空与 S 共用双根，键维上限为 3000，J 与 T 为 8000。升档对应 4500 和 12000。", fontsize=10, color=GREY)
    fig.text(.04, .037, "跨时刻的单路峰值不直接相加。未计入节点文件缓存、其他作业或并行性能试验。", fontsize=10, color=GREY)
    finish(fig, out/"memory.png", "Observed concurrent solver RSS by g and the three standard confirmation workers.")



def spectra(points, out):
    from match import interpolate
    from scipy.interpolate import CubicHermiteSpline
    ends = [points[t] for t in ("high1", "high3")]
    anchor = points["final"]
    need(all(p["stable"] == p["labels"] == "True" for p in ends+[anchor, points["high2"]]),
         "unverified spectrum")
    need(abs(interpolate(ends)["root"]-anchor["g"]) < 1e-12, "wrong Hermite root")
    x = np.linspace(ends[0]["g"], ends[1]["g"], 201)
    f = CubicHermiteSpline(*[[q[k] for q in ends] for k in ("g", "F", "dF")], extrapolate=False)
    response = pair_functions(*ends)
    coarse = [points["coarse"+str(i)] for i in range(4)]
    raised = [r for r in points.values() if r["M_pair"] > 3000 and r["stable"] == r["labels"] == "True"]
    styles = [(coarse, "x", GREY, "初筛，未过筛查"), (ends, "o", BLUE, "拟合端点"),
              ([points["high2"]], "s", GREEN, "留出点"), ([anchor], "D", ORANGE, "候选点实算")]
    if raised:
        styles.append((raised, "^", "#7F4D8A", "升档实算"))
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.9))
    fig.subplots_adjust(left=.087, right=.97, top=.70, bottom=.27, wspace=.285)
    fig.text(.04, .914, "N = 12   从耦合扫描到独立复算", fontsize=19, weight="bold")
    fig.text(.04, .837, "曲线只使用两个标准档端点的数值与斜率。标量维数不参与定标，初筛点保留作截断误差对照。", color=GREY)
    for a, k, y, title in zip(axes, ("F", "Delta_S"), (f(x), [response(g)[1] for g in x]),
            ("能级组合   $F = E_0 - 3E_J + 2E_T$", r"标量标度维数   $\Delta_S = 2(E_S-E_0)/(E_J-E_0)$")):
        label, formula = title.split("   ")
        a.set_title(label, loc="left")
        a.set_title(formula, loc="right", fontsize=13)
        a.axvline(anchor["g"], ls=":", lw=1.3, color=GREY, zorder=1)
        if k == "F":
            a.axhline(0, color=NAVY, lw=.9, zorder=1)
        a.plot(x, y, lw=1.7, color=BLUE, label="两端 Hermite 插值")
        for rows, marker, color, label in styles:
            a.scatter([r["g"] for r in rows], [r[k] for r in rows], marker=marker, s=55, color=color,
                      linewidths=1.4 if marker == "x" else .85, zorder=4, label=label,
                      **({} if marker == "x" else {"edgecolors": "white"}))
        a.margins(.06, .13)
        a.set_xlabel("耦合  g = V/U")
        a.set_xticks([.98, .99, 1., 1.01, 1.02])
        a.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        a.yaxis.set_major_locator(MaxNLocator(nbins=6))
        a.yaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.5, .09), ncol=len(styles)+1, columnspacing=1.25)
    fig.text(.04, .041, f'标准档候选 g = {anchor["g"]:.10f}。实算 ΔS = {anchor["Delta_S"]:.7f}，'
             f'与同一 g 的插值相差 {abs(response(anchor["g"])[1]-anchor["Delta_S"]):.2e}。'
             '邻近点可能重叠，完整数据见 measured.csv。', color=GREY, fontsize=10)
    finish(fig, out/"spectra.png", "End-point Hermite interpolation with held-out and measured spectra.")


def main(folder, out):
    vals = {"g", "F", "dF", "Delta_S", "dDelta_S", "M_pair"}
    rows = table(folder/"measured.csv", vals)
    points = {r["tag"]:r for r in rows}
    need(len(points) == len(rows), "duplicate tag")
    out.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context(settings()):
        memory(folder, points, out)
        spectra(points, out)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[-1]))

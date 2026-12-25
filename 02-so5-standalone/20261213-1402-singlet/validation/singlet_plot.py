"""S1 singlet point checks and signed field contributions. No fitting or selection by value."""
import argparse
import csv
from hashlib import sha256
from io import StringIO
import json
from math import isfinite
from pathlib import Path

import numpy as np

from frontend import protocol


MODES = {"base": (.25, "o", "#006597"), "off": (0, "s", "#AD4700"),
         "strong": (4, "^", "#784287")}
SMALL = ("value", "se", "discrete", "continuous")
LARGE = ("c", "se", "weighted_two", "disc", "top_chain_share", "top_field_share",
         "neg_mass", "pos_mass")
INK = "#19374B"


def _number(s, key):
    if key in ("se", "top_chain_share", "top_field_share") and s.strip().lower() in ("", "none", "null", "nan"):
        return None
    x = float(s)
    if not isfinite(x) or (key == "se" and x < 0):
        raise ValueError(f"invalid {key}")
    return x


def points(small, large):
    """Filter only the fixed S1 coordinates. Reject duplicate, missing or inconsistent rows."""
    data = {}
    for kind, raw in (("small", small), ("large", large)):
        for r in csv.DictReader(StringIO(raw.decode("utf-8-sig"))):
            if kind == "small":
                if r["quantity"] != "connected" or int(r["n"]) != 3 or int(r["k"]) or int(r["l"]):
                    continue
                mode, keys = r["mode"], SMALL
            else:
                if int(r["slices"]) != 384 or int(r["k"]) or int(r["n"]) not in (8, 12):
                    continue
                mode, keys = "base", LARGE
            n, length, j = (int(r[key]) for key in ("n", "slices", "j"))
            idx = n, length, mode, j
            if idx in data:
                raise ValueError(f"duplicate S1 coordinate {idx}")
            d = {key: _number(r[key], key) for key in keys}
            if kind == "large":
                a, b = d["neg_mass"], d["pos_mass"]
                if a > 0 or b < 0 or abs(a+b-d["c"]) > 1e-10*max(1., abs(a), abs(b)):
                    raise ValueError(f"inconsistent signed components {idx}")
            data[idx] = dict(n=n, slices=length, mode=mode, j=j, tau=j*.08, k=0, l=0,
                             quantity="connected", **d)
    arms = [(3, 192, "base"), *((3, 384, m) for m in MODES), (8, 384, "base"), (12, 384, "base")]
    expected = [(*arm, j) for arm in arms for j in range(17)]
    if set(data) != set(expected):
        raise ValueError("expected six S1 series, each with j=0,...,16")
    for mode in ("off", "strong"):
        for j in range(17):
            for key in ("discrete", "continuous"):
                if not np.isclose(data[3, 384, mode, j][key], data[3, 384, "base", j][key],
                                  rtol=1e-11, atol=1e-14):
                    raise ValueError("bridge modes have inconsistent references")
    return [data[idx] for idx in expected]


def _errors(ax, x, y, rows, mode):
    alpha, symbol, color = MODES[mode]
    err = np.array([d["se"] for d in rows], dtype=float)
    ok = np.isfinite(err)
    ax.errorbar(x[ok], y[ok], yerr=err[ok], fmt=symbol, ms=4.7, color=color,
                capsize=2, lw=1, label=f"桥系数 {alpha:g}", zorder=3)
    ax.plot(x[~ok], y[~ok], "x", color=color, mew=2, ms=7, zorder=4)


def render(rows, out, font):
    import matplotlib as mpl
    from matplotlib.figure import Figure
    from matplotlib.font_manager import findfont
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    findfont(font, fallback_to_default=False)

    def series(n, length, mode="base"):
        return [r for r in rows if (r["n"], r["slices"], r["mode"]) == (n, length, mode)]

    with mpl.rc_context({"font.family": font, "font.size": 11, "axes.unicode_minus": False,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
                         "axes.edgecolor": "#8496A3", "xtick.color": INK, "ytick.color": INK,
                         "axes.labelcolor": INK, "pdf.fonttype": 42, "text.color": INK}):
        fig = Figure(figsize=(15, 11))
        axes = fig.subplots(3, 2, sharex=True)
        fig.subplots_adjust(left=.096, right=.969, top=.810, bottom=.154, hspace=.55, wspace=.26)
        fig.text(.044, .944, "SO(5) 单态   |   小系统逐点校准与大系统正负贡献", fontsize=20, weight="bold")
        fig.text(.044, .904, "相对角动量 k = 0 的连通对角元 C = 加权二点函数 − 两端加权均值之积。"
                 "总投影长度用 Θ 表示，时间间隔 τ = 0.08j，各图纵轴独立。", fontsize=12)
        j = np.arange(17)
        for col, (length, n) in enumerate(((192, 8), (384, 12))):
            top, mid, bottom = axes[:, col]
            for ax in (top, mid, bottom):
                ax.set_axisbelow(True)
                ax.grid(axis="y", color="#DAE3E9", lw=.7)
                ax.axhline(0., lw=1, color="#728B9C")
                ax.yaxis.set_major_locator(MaxNLocator(5))
                ax.yaxis.set_major_formatter(StrMethodFormatter("{x:.3g}"))
                ax.margins(y=.13)
                ax.set_xlim(-.6, 16.6)
            tag = "A" if col == 0 else "B"
            top.set_title(f"{tag}    N = 3     Θ = {length*.04:g}    |    估计减离散参考", loc="left", weight="bold")
            ref = series(3, length)
            top.plot(j, [r["continuous"]-r["discrete"] for r in ref], "--", lw=1.5,
                     color="#26343D", label="连续参考减离散参考")
            modes = (("base", 0),) if col == 0 else (("base", 0), ("off", -.22), ("strong", .22))
            for mode, dx in modes:
                obs = series(3, length, mode)
                delta = np.array([r["value"]-r["discrete"] for r in obs])
                _errors(top, j+dx, delta, obs, mode)

            obs = series(n, 384)
            tag = "C" if col == 0 else "D"
            mid.set_title(f"{tag}    N = {n}     Θ = 15.36    |    连通元 C", loc="left", weight="bold")
            _errors(mid, j, np.array([r["c"] for r in obs]), obs, "base")
            tag = "E" if col == 0 else "F"
            bottom.set_title(f"{tag}    N = {n}     Θ = 15.36    |    正负两项相加得到 C", loc="left", weight="bold")
            bottom.bar(j, [r["pos_mass"] for r in obs], width=.68, color="#007C75", label="正贡献")
            bottom.bar(j, [r["neg_mass"] for r in obs], width=.68, color="#BC5316", label="负贡献")
            bottom.set_xticks(j[::2], [f"{t*.08:.2f}" for t in j[::2]])
            bottom.set_xlabel("时间间隔 τ")
        handles, labels = [], []
        for ax in (axes[0, 1], axes[2, 1]):
            h, l = ax.get_legend_handles_labels()
            handles.extend(h)
            labels.extend(l)
        fig.legend(handles, labels, ncols=len(labels), frameon=False, loc="center",
                   bbox_to_anchor=(.5, .863), columnspacing=2.4)
        fig.text(.044, .068, "上排零线对应离散参考。桥系数 0.25、0、4 分别使用 96、64、64 条链，B 图点位左右微移以分辨重叠。"
                 "误差棒为删一整链的 1 个标准误，叉号为误差缺失。")
        fig.text(.044, .035, "中、下排每个尺寸均用 384 条链，桥系数 0.25。下排按中心化单场贡献的符号拆分，已含桥重权。"
                 "正负项共用零线，中排单独显示相消后的净值。")
        for ext in ("png", "pdf"):
            fig.savefig(out/f"singlet.{ext}", dpi=160, facecolor="white")
    return mpl.__version__


def publish(small, large, output, font="Microsoft YaHei"):
    raw = [(small/"compare.csv").read_bytes(), (large/"points.csv").read_bytes()]
    rows = points(*raw)

    def write(stage):
        with (stage/"singlet.csv").open("x", newline="", encoding="utf8") as f:
            cols = list(dict.fromkeys(k for row in rows for k in row))
            writer = csv.DictWriter(f, fieldnames=cols)
            writer.writeheader()
            writer.writerows(rows)
        version = render(rows, stage, font)
        manifest = dict(font=font, matplotlib=version, numpy=np.__version__,
                        inputs={k: sha256(v).hexdigest() for k, v in zip(("compare.csv", "points.csv"), raw)},
                        files={p.name: sha256(p.read_bytes()).hexdigest() for p in sorted(stage.iterdir())})
        (stage/"manifest.json").write_text(json.dumps(manifest, indent=2)+"\n", encoding="utf8")

    protocol.publish(output, write, small.resolve(), large.resolve())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("small", type=Path)
    parser.add_argument("large", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--font", default="Microsoft YaHei")
    publish(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()

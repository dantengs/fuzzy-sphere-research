"""Plot a pinned LQ1 result package without reading any measurements or refitting."""
import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path

from .physical_plot import _read


STARTS = (1, 3, 5, 7, 9)
STYLES = (("#00668B", "o"), ("#AD4700", "s"))
INK = "#19374B"


def points(root, pin):
    """Retain every weight, failed point, and K=1 comparison in the export."""
    report = _read(root/"report.json", pin)
    if (report["schema"] != "lqcd-t/1" or (root/"COMPLETE").read_bytes() != pin.encode()
            or bool(report["depth"]) != bool(report["seal"])):
        raise ValueError("not a complete LQ1 package")
    sides = {"long": (15.36, 256)}
    if report["depth"]:
        sides["short"] = (7.68, 16)
    for n in (8, 12):
        name = f"n{n}_fits.json"
        fits = _read(root/name, report["files"][name])
        central = fits[0]
        if (len(fits) != 3+16*(1+len(sides)) or central["deleted"] is not None
                or central["shrink"] != .5 or central["train"]["n"] != 128):
            raise ValueError("unexpected LQ1 cases")
        summary = report["sizes"][str(n)]
        for side, (theta, chains) in sides.items():
            if central[side]["n"] != chains:
                raise ValueError("unexpected holdout size")
            for key in ("drift.pp5", "drift.pp8", "drift.avg", "all.k1", "all.k2", "all.k3", "all.avg"):
                d = summary[side][key]
                if d["value"] != central[side]["values"][key] or (d["failed_deletes"] and d["se"] is not None):
                    raise ValueError("inconsistent fit summary")
                near_zero = False
                if key.startswith("all.k") and d["value"] is not None:
                    model = central[side]["models"]["all.1."+key[-1]]
                    near_zero = ("boundary" in model["warnings"] and
                                 -math.expm1(-.08*d["value"]) <= math.sqrt(math.ulp(1.)))
                yield dict(n=n, role=side, theta=theta, chains=chains, key=key, value=d["value"],
                           se=d["se"], failed_deletes=d["failed_deletes"], lower_boundary=near_zero)
        weights = central["train"]["weights"]["all"]
        if set(weights) != {f"all.{j}.{k}" for j in STARTS for k in (1, 2, 3)}:
            raise ValueError("unexpected full-band models")
        for key, value in sorted(weights.items()):
            yield dict(n=n, role="train", theta=15.36, chains=128, key=key, value=value,
                       se=None, failed_deletes=None, lower_boundary=None)


def _intervals(ax, lookup, groups, keys):
    """Horizontal intervals. Missing SE uses a cross, missing value has no marker."""
    for i, (key, method) in enumerate(keys):
        for r, (n, role, label) in enumerate(groups):
            y = 2-i+(.19 if r == 0 else -.19)*(len(groups)-1)
            color, marker = STYLES[r]
            d = lookup[n, role, key]
            val, se = d["value"], d["se"]
            if val is None:
                text = "估计缺失"
            elif d["lower_boundary"]:
                text = "贴近零边界"
                ax.plot(val, y, marker="D", mfc="none", mec=color, mew=1.7, ms=7)
            elif se is None:
                text = f"{val:.3f}   缺误差"
                ax.plot(val, y, marker="x", color=color, mew=2, ms=8)
            else:
                text = f"{val:.3f} ± {se:.3f}"
                ax.errorbar(val, y, xerr=se, fmt=marker, color=color, lw=1.6, ms=6, capsize=3)
            ax.text(-.035, y, f"{method}   {label}".strip(), ha="right", va="center",
                    transform=ax.get_yaxis_transform(), color=color)
            ax.text(1.035, y, text, va="center", transform=ax.get_yaxis_transform(), color=color)
    ax.set(ylim=(-.53, 2.53), yticks=[])
    ax.grid(axis="x", color="#D9E3E8", lw=.75)
    ax.set_axisbelow(True)
    ax.margins(x=.10)
    for y in (.5, 1.5):
        ax.axhline(y, color="#E4EBEF", lw=.8)


def _weights(ax, lookup):
    from matplotlib.patches import Rectangle
    ax.set(xlim=(-1.5, 5), ylim=(6, -1))
    ax.set_axis_off()
    for i, j in enumerate(STARTS):
        ax.text(i+.5, -.5, f"j = {j}", va="center", ha="center", weight="bold")
        for g, n in enumerate((8, 12)):
            for k in (1, 2, 3):
                y = 3*g+k-1
                value = lookup[n, "train", f"all.{j}.{k}"]["value"]
                if i == 0:
                    ax.text(-.1, y+.5, f"N={n}   K={k}", va="center", ha="right")
                if value is None:
                    s = "缺失"
                else:
                    ax.add_patch(Rectangle((i, y), 1, 1, facecolor="#00668B",
                                           alpha=.055+.945*value))
                    s = "0" if value == 0 else (f"{100*value:.3f}" if value >= 1e-5
                                               else f"{100*value:.1e}")
                ax.text(i+.5, y+.5, s, va="center", ha="center",
                        color="white" if value and value > .60 else INK)
    ax.axhline(3, lw=2.5, color="white")


def render(data, out, font):
    import matplotlib as mpl
    from matplotlib.figure import Figure
    from matplotlib.font_manager import findfont

    findfont(font, fallback_to_default=False)
    lookup = {(r["n"], r["role"], r["key"]): r for r in data}
    both = (8, "short", "all.avg") in lookup
    with mpl.rc_context({"font.family": font, "font.size": 11, "axes.unicode_minus": False,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
                         "axes.edgecolor": "#8096A3", "xtick.color": INK, "pdf.fonttype": 42,
                         "text.color": INK}):
        fig = Figure(figsize=(15.6, 9.6))
        fig.text(.035, .934, "T 通道   |   相关多态拟合与窗口平均", fontsize=21, weight="bold")
        fig.text(.958, .934, "T 为 SO(5) 内部对称无迹张量，空间角动量 L = 0", ha="right", fontsize=12)
        note = "每个尺寸用 128 条长投影链训练。长投影 Θ = 15.36 留出 256 条链"
        note += "，短投影 Θ = 7.68 独立测量 16 条链。" if both else "。"
        fig.text(.036, .890, note+"   Θ 为总投影长度，能量单位为 "+r"$V_0$。", fontsize=12)
        for x, y, text in ((.035, .818, "A   长投影的早晚漂移   ·   晚窗减早窗"),
                           (.525, .818, "B   全域训练权重（%）   ·   起点 j，态数 K"),
                           (.035, .444, "C   N = 8   |   全域留出最低指数"),
                           (.525, .444, "D   N = 12   |   全域留出最低指数")):
            fig.text(x, y, text, fontsize=14, weight="bold")
        a = fig.add_axes([.132, .542, .262, .25])
        a.axvline(0, color="#728A99", ls="--", lw=1.25)
        _intervals(a, lookup, [(8, "long", "N=8"), (12, "long", "N=12")],
                   [("drift.pp5", "五点"), ("drift.pp8", "八点"), ("drift.avg", "平均")])
        _weights(fig.add_axes([.525, .514, .435, .28]), lookup)
        totals = []
        for n in (8, 12):
            w = [lookup[n, "train", f"all.1.{k}"]["value"] for k in (1, 2, 3)]
            totals.append("缺失" if None in w else f"{100*sum(w):.3f}%")
        fig.text(.958, .818, "j=1 合计   " + "  /  ".join(totals), ha="right", color="#00668B")
        shared = None
        for n, x in ((8, .132), (12, .622)):
            ax = fig.add_axes([x, .181, .262, .235], sharex=shared)
            groups = [(n, "long", "长"), (n, "short", "短")] if both else [(n, "long", "")]
            _intervals(ax, lookup, groups, [("all.k2", "K=2"), ("all.k3", "K=3"), ("all.avg", "平均")])
            shared = ax
        fig.text(.035, .085, "各组按整链做 16 组删除。误差棒为 1 个标准误，叉号表示缺标准误，空心菱形表示拟合贴近零边界。稳定性判断见报告中的多重比较校正区间。")
        fig.text(.035, .045, "全域候选窗均止于第 16 点。固定 K=2、3 从第 1 点起，仅对照多态法，单态另见 CSV。平均含全部候选。有限投影指数不代表已确定的物理能隙。")
        for suffix in ("png", "pdf"):
            fig.savefig(out/f"overview.{suffix}", dpi=160, facecolor="white")
    return mpl.__version__


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("pin", help="registered SHA-256 of report.json")
    parser.add_argument("output", type=Path)
    parser.add_argument("--font", default="Microsoft YaHei")
    args = parser.parse_args()
    rows = list(points(args.results, args.pin))
    out = args.output
    if args.results.resolve() in out.resolve().parents:
        raise ValueError("choose a separate plot directory")
    out.mkdir()
    with (out/"overview.csv").open("x", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    version = render(rows, out, args.font)
    manifest = dict(report=args.pin, font=args.font, matplotlib=version,
                    files={p.name: sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir())})
    (out/"manifest.json").write_text(json.dumps(manifest, indent=2)+"\n", encoding="utf8")


if __name__ == "__main__":
    main()

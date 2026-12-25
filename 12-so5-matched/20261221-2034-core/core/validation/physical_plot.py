"""Render fixed PP1 comparisons from the published report. No fit or training."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


# Black / blue / orange, with different markers and line styles in grayscale.
STYLES = (("#192834", "o", "-"), ("#005F8E", "s", "--"), ("#CF5F00", "^", "-."))
METHODS = {"dJ": ("0", "snr01", "snr0123"), "tensor_T": ("0", "gevp01", "gevp012")}


def _read(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest()!=digest:
        raise ValueError(f"changed {path.name}")
    return json.loads(data)


def points(root, digest):
    """Keep all scheduled times and failed windows. SE for SNR exists only at j=8."""
    report = _read(root/"report.json", digest)
    if (report["status"]!="PP1_PAIRED_FINITE_TIME_ONLY" or
            (root/"COMPLETE").read_text(encoding="ascii")!=digest):
        raise ValueError("not a published PP1 report")
    for n in (8, 12):
        for channel, methods in METHODS.items():
            name = f"n{n}_{channel}.json"
            case = _read(root/name, report["files"][name])
            if (case["primary"]!=methods[-1] or
                    (case["train"], case["hold"], case["bootstrap"])!=(128, 256, 8192)):
                raise ValueError("unexpected study design")
            for key in methods:
                r = case["rows"][key]
                if len(r["conditional_snr"])!=17 or len(r["windows"])!=12:
                    raise ValueError("unexpected time grid")
                if channel=="dJ":
                    values = [(j, x, r["snr"] if j==8 else {}) for j,x in
                              enumerate(r["conditional_snr"])]
                else:
                    values = [(j+3, w["value"], w) for j,w in enumerate(r["windows"])]
                for j,v,stat in values:
                    yield dict(n=n, channel=channel, method=key, j=j, tau=j*.08,
                               value=v, bootstrap_se=stat.get("se"),
                               failed_boot=stat.get("failed_boot"),
                               failed_delete=stat.get("failed_deletes"))


def _draw(ax, data, style):
    color, marker, ls = style
    xx = np.array([p["tau"] for p in data])
    yy = np.array([p["value"] for p in data],float)
    err = np.array([p["bootstrap_se"] for p in data],float)
    fail = np.array([bool(p["failed_boot"] or p["failed_delete"]) for p in data])
    ok = np.isfinite(yy)
    line, = ax.plot(xx, yy, color=color, ls=ls, marker=marker, ms=5.8, mfc="none",
                    mew=1.35, lw=1.6, label=data[0]["method"])
    bars = np.isfinite(err) & ok
    ax.errorbar(xx[bars], yy[bars], yerr=err[bars], color=color,
                capsize=2.8, lw=1.15, fmt="none")
    if not ok.all():
        ax.scatter(xx[~ok], np.full((~ok).sum(), .05), color=color, marker="x",
                   transform=ax.get_xaxis_transform(), zorder=4)
    if np.any(ok & fail):
        ax.scatter(xx[ok & fail], yy[ok & fail], color=color, marker="x", zorder=4)
    return line


def render(data, folder, font):
    import matplotlib as mpl
    from matplotlib.figure import Figure
    from matplotlib.font_manager import findfont

    findfont(font, fallback_to_default=False)
    with mpl.rc_context({"font.family":font, "font.size":11, "axes.unicode_minus":False,
                         "axes.spines.top":False, "axes.spines.right":False,
                         "pdf.fonttype":42, "axes.edgecolor":"#73808A", "text.color":"#192834",
                         "axes.labelcolor":"#192834", "xtick.color":"#314454",
                         "ytick.color":"#314454"}):
        fig = Figure(figsize=(11.4,8.4))
        axes = fig.subplots(2,2,sharey="row")
        fig.subplots_adjust(left=.094, right=.976, top=.85, bottom=.162, wspace=.095, hspace=.54)
        fig.text(.054,.965,"同场重放   |   留出样本的信噪比与有限时间斜率",
                 fontsize=18, va="top", weight="bold")
        fig.text(.055,.912,"PP1    每个尺寸固定 128 条训练链、256 条留出链。全程沿用登记的时间格与五点窗口。",
                 fontsize=11, va="top")
        for i,(channel, methods) in enumerate(METHODS.items()):
            for col,n in enumerate((8,12)):
                ax = axes[i,col]
                ax.set_axisbelow(True)
                ax.grid(axis="y", color="#D9DFE4", lw=.65)
                ax.margins(x=.042, y=.12)
                if i==0:
                    ax.set_xticks(np.arange(0,17,2)*.08)
                    ax.set_xlabel(r"时间间隔   $\tau$  ($V_0^{-1}$)")
                    ax.axvline(.64, color="#798995", ls=":", lw=1.1)
                else:
                    ax.set_xticks(np.arange(3,15)*.08)
                    ax.tick_params(axis="x",labelsize=9.5)
                    ax.set_xlabel(r"五点窗口中心   $\tau$  ($V_0^{-1}$)")
                if col==0:
                    ax.set_ylabel((r"$\partial J$   条件信噪比", r"$T$   有效能量  ($V_0$)")[i])
                ax.set_title(f"({chr(97+2*i+col)})    N = {n}", loc="left", fontsize=12,
                             weight="bold", pad=10)
                lines = []
                for method,style in zip(methods,STYLES):
                    rows = [p for p in data if (p["n"],p["channel"],p["method"])==(n,channel,method)]
                    lines.append(_draw(ax,rows,style))
                if col==1:
                    ax.legend(handles=lines, frameon=False, fontsize=10, ncols=3,
                              loc="lower right", bbox_to_anchor=(1,1), handlelength=2,
                              handletextpad=.45, columnspacing=1.3, borderaxespad=0)
        fig.text(.055,.070,"上排只在预定中点 0.64 画误差棒，下排覆盖全部窗口。误差棒为 8192 次分组整链重抽、重训后的 1 个标准误。",fontsize=10)
        fig.text(.055,.037,"缺值处断线并在底部标 ×。有重抽或删链失败的点标 ×。各点彼此相关，优劣按配对差的校正区间判断。",fontsize=10)
        for ext in ("png","pdf"):
            fig.savefig(folder/f"curves.{ext}",dpi=180,facecolor="white")
        return mpl.__version__


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("digest")
    p.add_argument("output",type=Path)
    p.add_argument("--font",default="Microsoft YaHei")
    args = p.parse_args()
    data = list(points(args.results,args.digest))
    out = args.output
    if args.results.resolve() in out.resolve().parents:
        raise ValueError("choose a separate plot directory")
    out.mkdir()
    with (out/"curves.csv").open("x",encoding="utf8",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)
    version = render(data, out, args.font)
    manifest = dict(report=args.digest, matplotlib=version, numpy=np.__version__, font=args.font,
                    files={p.name:sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir())})
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    main()

"""Output formats for the predeclared finite-size reports. No solver imports."""
import csv
from hashlib import sha256
from io import BytesIO, StringIO
import json
from math import isfinite
from pathlib import Path
import re
import zipfile


def need(value):
    if not value:
        raise ValueError("report validation")


def digest(data):
    return sha256(data).hexdigest()


def canonical(data):
    return json.dumps(data,sort_keys=True,separators=(",",":"),allow_nan=False).encode("ascii")


def pretty(data):
    return (json.dumps(data,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+"\n").encode()


def csv_data(rows):
    output = StringIO(newline="")
    dst = csv.writer(output,lineterminator="\n")
    for row in rows:
        need(len(row)==len(rows[0]))
        dst.writerow(row)
    return output.getvalue().encode("utf-8-sig")


def f(x,digits=6):
    if x is None:
        return "—"
    need(isfinite(float(x)))
    return format(float(x),"."+str(digits)+"g")


def markdown(headers,rows):
    def line(values):
        need(len(values)==len(headers))
        return "| "+" | ".join(map(str,values))+" |"
    return "\n".join([line(headers),line(["---:"]*len(headers)),*map(line,rows)])


def source_hashes(root,git,paths):
    hashes = {}
    for path in paths:
        p = Path(path).relative_to(root).as_posix()
        data = Path(path).read_bytes()
        need(data==git("cat-file","blob","HEAD:"+p))
        hashes[p] = digest(data)
    return hashes


def bundle(dest,out,title,sources,files,groups):
    need(not dest.exists() and not out.exists())
    dest.mkdir(exist_ok=False)
    files = dict(files)
    names = sorted(files)
    need("sources.json" not in names and all(re.fullmatch(r"[A-Za-z0-9_./-]+",name) and
         ".." not in name and not name.startswith("/") for name in names))
    manifest = dict(schema="so3-publication/2",sources=sources,groups=groups,
                    files={name:digest(files[name]) for name in names})
    files["sources.json"] = pretty(manifest)
    for name,data in sorted(files.items()):
        target = dest/name
        target.parent.mkdir(parents=True,exist_ok=True)
        with target.open("xb") as h:
            h.write(data)
    archive = dest/title
    with zipfile.ZipFile(archive,"x") as z:
        for name,raw in sorted(files.items()):
            info = zipfile.ZipInfo(name)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            z.writestr(info,raw)
    with zipfile.ZipFile(archive) as z:
        need(sorted(files)==z.namelist() and z.testzip() is None)
        for name in files:
            need(z.read(name)==(dest/name).read_bytes()==files[name])
    receipt = dict(schema="so3-publication-receipt/2",ticket=dest.name,
                   archive=title,sha256=digest(archive.read_bytes()),
                   sources=digest(files["sources.json"]),count=len(files))
    with out.open("xb") as h:
        h.write(pretty(receipt))
    return receipt["sha256"]


def chart(prefix,panels,heading,subtitle,note):
    """Plot predeclared series, record exact plotted coordinates and omissions.

    The first two panels compare normalizations. The bottom panels show
    method sensitivity. No curves, implied physical error bars or fitted lines.
    """
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    ink,grey = "#132F43","#425D70"
    colors = ("#005A96","#B44714","#10725D","#7D50A2","#916410")
    marks = ("o","s","^","D","v")
    style = {"font.family":"DejaVu Sans","font.size":10,"text.color":ink,
             "axes.spines.top":False,"axes.spines.right":False,
             "axes.edgecolor":"#8094A2","axes.labelcolor":ink,
             "pdf.fonttype":42,"xtick.color":grey,"ytick.color":grey,
             "figure.facecolor":"white"}
    result,record = {},[]
    with mpl.rc_context(style):
        fig,axes = plt.subplots(2,2,figsize=(12.4,8.8))
        fig.subplots_adjust(left=.085,right=.975,bottom=.132,top=.793,wspace=.24,hspace=.64)
        fig.text(.044,.937,heading,fontsize=18,weight="bold")
        fig.text(.96,.942,"SO(3)    /    2.0.0",color=grey,ha="right",fontsize=10)
        fig.text(.044,.895,subtitle,color=grey,fontsize=10.6)
        fig.text(.044,.041,note,fontsize=9.4,color=grey)
        for i,(ax,spec) in enumerate(zip(axes.flat,panels)):
            title,xlabel,ylabel,xticks,baseline,series = spec
            ax.set_title("ABCD"[i]+"     "+title,loc="left",fontsize=11.7,weight="bold",pad=33)
            ax.set_axisbelow(True)
            ax.grid(axis="y",color="#DDE5EA",linewidth=.85)
            ax.set_xticks(xticks)
            ax.set_xlabel(xlabel)
            ax.set_ylabel(ylabel,labelpad=5)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=5,min_n_ticks=3))
            if baseline:
                ax.axhline(1.,ls=(0,(5,3)),linewidth=1.15,color=colors[1],zorder=1)
            if prefix=="block":
                ax.axvline(12,ls=(0,(2,2)),linewidth=1,color="#8196A1",zorder=1)
                ax.get_xticklabels()[-1].set_color(ink)
                ax.get_xticklabels()[-1].set_weight("bold")
            shown = []
            for j,(label,data) in enumerate(series):
                coords = [(x,float(y)) for x,y in data if y is not None]
                blank = [x for x,y in data if y is None]
                need(all(isfinite(v) for pair in coords for v in pair))
                size = (5,7,9,7,8)[j]
                art, = ax.plot([x for x,y in coords],[y for x,y in coords],ls="none",
                    label=label,marker=marks[j],markersize=size,
                    markerfacecolor=colors[j] if j==0 else "none",markeredgewidth=1.3,color=colors[j])
                need(list(zip(art.get_xdata(),art.get_ydata()))==coords)
                shown.append(dict(series=label,points=coords,missing=blank))
            ax.margins(y=.14)
            ax.set_xlim(min(xticks)-.055*(max(xticks)-min(xticks)),
                        max(xticks)+.055*(max(xticks)-min(xticks)))
            ax.legend(loc="lower left",bbox_to_anchor=(0,1.005),borderaxespad=0,
                      ncol=len(series),frameon=False,fontsize=9.3,columnspacing=1.1,
                      handletextpad=.32,handlelength=1.25)
            record.append(dict(series=shown,title=title))
        fig.canvas.draw()
        for ax,plane in zip(axes.flat,record):
            x0,y0,x1,y1 = ax.get_position().extents
            plane.update(bounds=[float(t) for t in (x0,y0,x1,y1)],
                         xlim=list(map(float,ax.get_xlim())),ylim=list(map(float,ax.get_ylim())))
            for group in plane["series"]:
                for x,y in group["points"]:
                    need(plane["xlim"][0]<x<plane["xlim"][1] and plane["ylim"][0]<y<plane["ylim"][1])
        for ext in ("png","pdf"):
            stream = BytesIO()
            meta = dict(CreationDate=None,ModDate=None,Title=heading) if ext=="pdf" else dict(Title=heading)
            fig.savefig(stream,format=ext,metadata=meta,dpi=200)
            result[prefix+"."+ext] = stream.getvalue()
        plt.close(fig)
        result[prefix+"-points.json"] = pretty(record)
    return result

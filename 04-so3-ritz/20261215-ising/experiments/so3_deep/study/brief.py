"""Three-page reader's guide to an already authenticated deterministic release."""
from __future__ import annotations
import csv
from hashlib import sha256
from io import BytesIO, StringIO
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import warnings
from zipfile import ZipFile

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from PyPDF2 import PdfReader, PdfWriter

ROOT = Path(__file__).resolve().parents[3]
STUDY = Path(__file__).resolve().parent
DIR = ROOT / "scratch/so3_deep"
TITLE = "S-scaling-2.1.0"
W, H = 914.4, 655.2
M = 42
INK, MUTED, BLUE, ORANGE = "#132F41", "#415C6F", "#005E9F", "#AA4412"
TEAL, RED, RULE, PALE = "#006D5C", "#973257", "#C2D2DA", "#F2F6F8"
FONT = [FontProperties(fname="C:/Windows/Fonts/msyh"+s+".ttc") for s in ("","bd")]


def digest(b):
    return sha256(b).hexdigest()


def git(*args):
    return subprocess.run(["git","--no-replace-objects",*args],cwd=ROOT,check=True,
                          timeout=30,capture_output=True).stdout


def pinned(name):
    path = STUDY/name
    assert path.resolve(strict=True) == path
    blob = path.read_bytes()
    assert git("cat-file","blob","HEAD:"+path.relative_to(ROOT).as_posix()) == blob
    return blob


def inputs():
    data = pinned("final1.json")
    proof = json.loads(data)
    assert proof["ticket"]=="final1" and proof["archive"]==TITLE+".zip"
    p = DIR/"final1"/proof["archive"]
    assert p.resolve(strict=True) == p
    raw = p.read_bytes()
    assert digest(raw) == proof["sha256"]
    with ZipFile(BytesIO(raw)) as z:
        manifest = z.read("sources.json")
        assert digest(manifest) == proof["sources"]
        chk = json.loads(manifest)["files"]
        assert z.namelist() == sorted([*chk,"sources.json"])
        def item(name):
            b = z.read(name)
            assert digest(b) == chk[name]
            return b
        def table(name):
            rows = list(csv.DictReader(StringIO(item(name).decode("utf-8-sig"))))
            assert [int(r["N"]) for r in rows] == list(range(3,13))
            return rows
        rows = table("DeltaS.csv")
        trace = csv.DictReader(StringIO(item("retention/depth.csv").decode("utf-8-sig")))
        event, = [v for v in trace if v["leg"]=="0" and v["N"]=="12" and
                  v["depth"]=="8" and float(v["cut"])==1.e-8 and
                  v["sector"]=="S" and v["root"]=="0"]
        # This specific sentence asserts a positive difference, stricter than the
        # 1.e-7 numerical allowance of the separately completed retention check.
        assert event["flag"]=="1" and float(event["rise"])>1.e-7 and float(event["margin"])>0
        assert "S_NONNESTED_0" in rows[-1]["d8_flags"].split("|")
        issues=table("contact.csv")
        for r,t in zip(rows,issues,strict=True):
            assert all(r[key]==t[key] for key in ("N","verified_low_modes","flags"))
        return rows,issues,item("DeltaS.pdf"),digest(raw)


def num(r,k,precision=4,scale=1):
    if r[k]=="":
        return "—"
    x = float(r[k])*scale
    assert math.isfinite(x)
    return f"{x:.{precision}f}"


def page(head,number):
    fig = plt.figure(figsize=(W/72,H/72),dpi=144,facecolor="white")
    def text(x,y,s,sz=10.5,color=INK,bold=False,align="left",span=None):
        artist = fig.text(x/W,1-y/H,s,ha=align,va="center",color=color,
                          fontsize=sz,fontproperties=FONT[int(bold)],parse_math=False)
        if span is not None:
            artist._range_check = span
    def line(y):
        fig.add_artist(Line2D([M/W,1-M/W],[1-y/H,1-y/H],
                              color=RULE,linewidth=.67,transform=fig.transFigure,zorder=1))
    def row(y,h):
        fig.add_artist(Rectangle((M/W,1-(y+h/2)/H),1-2*M/W,h/H,fc=PALE,ec="none",
                                 transform=fig.transFigure,zorder=0))
    text(M,30,"模糊球    /    SO(3) 态算符对应",9.8,TEAL,True)
    text(W-M,30,"2.1.0      ·      g = V0 = 1      ·      "+number+" / 03",9.6,MUTED,False,"right")
    line(47)
    text(M,75,head,20,INK,True)
    line(611)
    return fig,text,line,row


def table_at(fig,text,line,shade,columns,body,y,height,failed):
    assert len(body) == 10
    x = M
    for i,(width,name,color) in enumerate(columns):
        x0 = x+width/2
        span=(x+2,x+width-2)
        text(x0,y,name,10,color,True,"center",span)
        for j,items in enumerate(body):
            assert len(items)==len(columns)
            highlight = i==0 or i in (1,2) and j==9
            shade_color = RED if (j,i) in failed else color
            text(x0,y+(j+1)*height+3,items[i],10.5,shade_color,highlight,"center",span)
        x += width
    assert abs(x+M-W)<.01
    line(y+height*.54)
    for j in range(0,10,2):
        shade(y+(j+1)*height+3,height)
    line(y+10.5*height+3)


def done(fig):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes=[]
    for a in fig.texts:
        b = a.get_window_extent(renderer)
        lo,hi = getattr(a,"_range_check",(M-1,W-M+1))
        assert lo-.01 <= b.x0*72/fig.dpi and b.x1*72/fig.dpi <= hi+.01
        assert b.y0>0 and b.y1<fig.bbox.height
        assert not any(b.overlaps(other) for other in boxes)
        boxes.append(b)
    out=BytesIO()
    fig.savefig(out,format="pdf",metadata={"Creator":"SO(3) 2.1.0","CreationDate":None,"ModDate":None})
    plt.close(fig)
    return out.getvalue()


def front(rows,checksum):
    fig,put,line,shade=page("标量 S 的有限尺寸标度维数","01")
    put(W-M,76,"半填充    ·    每味 N 个轨道    ·    共 2N 个费米子",10.3,MUTED,False,"right")
    n=rows[-1]
    for x,k,name,c in [(M,"d8_DeltaS_J","守恒流定标    ΔS(J) = 2s/j",BLUE),
                       (330,"d8_DeltaS_T","应力张量定标    ΔS(T) = 3s/t",ORANGE),
                       (618,"d8_ratio","两种能量单位之比    ρ = 2t/(3j)",TEAL)]:
        put(x,111,"N = 12    /    "+name,10.3,c,True)
        put(x,141,num(n,k),24,c,True)
    put(M,177,"用同一变分真空作差，得到标量、流和应力张量的候选能隙 s、j、t。若球面态算符对应成立，后两者的保护维数为 2 和 3。")
    put(M,197,"S 取总角动量 ℓ = 0、SO(5) 单态、粒子空穴偶扇区的首个非真空态。主行固定在第 8 层，相对度量阈值为 1e−8。")
    columns=[(52,"N",INK),(100,"ΔS(J)",BLUE),(100,"ΔS(T)",ORANGE),(79,"ρ",TEAL),
             (85,"r0/s",INK),(85,"rS/s",INK),(100,"显式 ΔS(J)",INK),(100,"显式 ΔS(T)",INK),
             (129.4,"显式低态核验",INK)]
    body,failed=[],set()
    for i,r in enumerate(rows):
        label={"True":"通过","False":"未通过","":"—"}[r["verified_low_modes"]]
        if label=="未通过":
            failed.update((i,j) for j in (6,7,8))
        body.append([r["N"],*[num(r,k) for k in ("d8_DeltaS_J","d8_DeltaS_T","d8_ratio",
                    "r0_over_s","rS_over_s","explicit_DeltaS_J","explicit_DeltaS_T")],label])
    table_at(fig,put,line,shade,columns,body,230,22,failed)
    put(M,493,"如何读这张表",11.8,TEAL,True)
    put(M,518,"r 是完整哈密顿量的能量残差范数。r0 和 rS 分别对应真空和标量激发。因舍入等原因出现负平方时留空，原值见 DeltaS.csv。",10.1)
    put(M,539,"显式列用完整中性基底从解析试探态求谱，另算低能谱做封存后对照。未通过的行仅供诊断。破折号表示未计算或缺失。",10.1)
    put(M,565,"两套定标共用真空和 S，差值不能当作统计误差。目前的截断与有限尺寸效应尚未分离，无法判断连续极限的 ΔS 是否大于 3。",10.4,INK,True)
    put(M,587,"共形定标依据见 D. Simmons-Duffin, The Conformal Bootstrap, arXiv:1602.07982。全部数值来自确定性变分计算。",9.5,MUTED)
    put(M,630,"数据包    "+TITLE+".zip       /       SHA-256    "+checksum,8.9,MUTED)
    return done(fig)


def back(rows,contacts):
    fig,put,line,shade=page("截断和算符归属如何影响判断","03")
    put(M,111,"用调节耦合的接触算符 V = −∂H/∂g 检查 S。记 y = (V − 〈V〉0)|0〉，m = |〈S|y〉|，b = ‖y‖。权重 w = m²/b² 表示 S 占连通信号的比例。",10.2)
    put(M,132,"显式列采用完整中性基底中的试探态。两列变换定标用同一组原始矩改变试探空间，检验有限截断的影响，不能作为误差界。",10.2)
    columns=[(48,"N",INK),(80,"m",INK),(80,"b",INK),(90,"w (%)",TEAL),(86,"r0/b",INK),
             (99,"显式 m",INK),(113,"显式 w (%)",INK),(116,"变换 ΔS(J)",BLUE),(118.4,"变换 ΔS(T)",ORANGE)]
    body,failed=[],set()
    for i,(r,v) in enumerate(zip(rows,contacts,strict=True)):
        assert r["N"]==v["N"] and r["verified_low_modes"]==v["verified_low_modes"]
        if r["verified_low_modes"]=="False":
            failed.update((i,j) for j in (5,6))
        body.append([r["N"],num(v,"m"),num(v,"connected"),num(v,"weight",2,100),
                     num(v,"r0_over_connected"),num(v,"explicit_m"),num(v,"explicit_weight",2,100),
                     num(v,"transformed_DeltaS_J"),num(v,"transformed_DeltaS_T")])
    table_at(fig,put,line,shade,columns,body,166,20.5,failed)
    n,v=rows[-1],contacts[-1]
    put(M,416,"N = 12 的证据边界",12,TEAL,True)
    put(M,440,"s = {}，j = {}，t = {}。流和应力张量的相对残差 rJ/j、rT/t 分别为 {} 和 {}。".format(
            *[num(n,k,5) for k in ("d8_s","d8_j","d8_t","rJ_over_j","rT_over_t")]))
    put(M,461,"第 7 层的两种定标是 {} 和 {}。加深一层仍保留相同的激发数上限，不能据此证明全空间收敛。".format(
            num(n,"d7_DeltaS_J"),num(n,"d7_DeltaS_T")))
    put(M,482,"接触权重为 {}%。微观算符可能耦合多个能级，变分真空也有残差。仅凭量子数和权重无法唯一认定最低标量初级场。".format(
            num(v,"weight",2,100)))
    put(M,513,"保留的诊断",11.8,TEAL,True)
    put(M,537,"相对阈值会筛掉旧方向。第 8 层真空能量略升。旧真空投影到新空间并归一化后，其能量仍高于新真空能量，保留原标记。",10.2)
    put(M,558,"显式权重标红的行沿用原核验状态。Cartan.csv 另列简并流子空间的总权重。显式低态核验的具体标记见 explicit.csv。",10.2)
    put(M,580,"S、T 的试探方向至多含四次味翻转，J 至多三次。内部投影和能量、方差测量保留完整作用。没有蒙卡统计误差。",10.2)
    put(M,630,"复查    DeltaS.csv    /    contact.csv    /    Cartan.csv    /    retention/depth.csv    /    Signal.md    /    readback.py",9.1,MUTED)
    return done(fig)


def merge(parts):
    writer=PdfWriter()
    for raw in parts:
        reader=PdfReader(BytesIO(raw),strict=True)
        assert len(reader.pages)==1
        page=reader.pages[0]
        assert abs(float(page.mediabox.width)-W)<.01 and abs(float(page.mediabox.height)-H)<.01
        writer.add_page(page)
    writer.add_metadata({"/Title":"标量 S 的有限尺寸标度维数","/Author":"SO(3) 2.1.0"})
    output=BytesIO()
    writer.write(output)
    return output.getvalue()


def format_pages(rows,contacts,chart,checksum):
    with warnings.catch_warnings(),mpl.rc_context({"pdf.fonttype":42,"text.usetex":False,
                                                   "figure.autolayout":False,"savefig.bbox":None}):
        warnings.filterwarnings("error",message="Glyph .*")
        return merge([front(rows,checksum),chart,back(rows,contacts)])


def main(ticket):
    assert re.fullmatch(r"brief[1-9][0-9]*",ticket)
    assert git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc"
    dest=DIR/ticket
    receipt=STUDY/(ticket+".json")
    assert not dest.exists() and not receipt.exists()
    names=["final1.json","brief.py","verify_brief.py","verify_render.py","reviews/verified-final1.md"]
    src={k:digest(pinned(k)) for k in names}
    first,second,plot,sha=inputs()
    raw=format_pages(first,second,plot,sha)
    assert src=={k:digest(pinned(k)) for k in names}
    data=dict(ticket=ticket,pdf=TITLE+".pdf",sha256=digest(raw),archive=sha,sources=src)
    dest.mkdir(exist_ok=False)
    with (dest/data["pdf"]).open("xb") as h:
        h.write(raw)
    with receipt.open("xb") as h:
        h.write((json.dumps(data,sort_keys=True,indent=2)+"\n").encode())
    print("SEALED",ticket,digest(raw))


if __name__=="__main__":
    try:
        if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
            raise RuntimeError
        main(*sys.argv[1:])
    except BaseException as exc:
        import traceback
        print("BLOCKED",type(exc).__name__,[(Path(f.filename).name,f.lineno) for f in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)

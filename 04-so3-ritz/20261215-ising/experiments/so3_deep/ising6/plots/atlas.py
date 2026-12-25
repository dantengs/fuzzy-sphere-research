"""Post-release charts only. Re-render with "python -I -B .../plots/atlas.py" after release.

Source: the complete published levels.csv file in ../tables.
Blind readers must not use this program, its input, or figures for future work.
The chart presents central relative errors and a paired block jackknife SE,
not the simultaneous interval or the decision flags. The locked table retains
the latter, degeneracies and missing states. Rank is one-based inside (l,X).
No sort, fit, smoothing, cutoff on energies or nearest-neighbor matching.
The integer bin edges only control ink. Never use them as acceptance tests.
Visual workflow: scientific-visualization (Kassis, Agarwal, He, Patel &
Brueckner, 2026, https://doi.org/10.48550/arXiv.2609.00065).
"""
import csv
import hashlib
import json
import math
from pathlib import Path
import platform

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from matplotlib import font_manager
from PIL import Image

ROOT = Path(__file__).resolve().parent
NOTE = {
    'g': '能隙 = 能量 − 本解真空能量。每个尺寸用两个独立随机种子、共 128 块。两档均按原始能谱作图。',
    'D': '有效维数 = 能隙 / 本解的 σ 一级间距。每个尺寸用两个独立随机种子、共 128 块。两档均未用 KK 替换能级。',
}

INPUT=ROOT.parent/'tables'/'levels.csv'
PIN='08e52d9eb590543325b57fe8cf3bbf96107d4066c78819b79409849ffd4c24a5'

def load_records():
    with INPUT.open(encoding='utf-8-sig',newline='') as f:
        raw=list(csv.DictReader(f))
    rows=[]
    dims={}
    keys=set()
    for row in raw:
        key=(int(row['N']),row['depth'],int(row['ell']),int(row['X']))
        k=int(row['rank'])
        assert key+(k,) not in keys
        keys.add(key+(k,))
        dims[key]=max(dims.get(key,0),k)
    assert len(dims)==70 and sum(dims.values())==len(keys)
    for row in raw:
        n,a,l,p,k=int(row['N']),row['depth'],int(row['ell']),int(row['X']),int(row['rank'])
        status=row['covered'].lower()
        assert status in ('true','false','1','0')
        if status in ('false','0'):
            continue
        rec=dict(N=n,depth=a,l=l,p=p,k=k,dim=dims[n,a,l,p])
        assert int(row['multiplicity'])==rec['dim'] and k<=int(row['width'])
        for name in ('g','D'):
            rec[name]=float(row[name+'_mc'])
            rec['ed'+name]=float(row[name+'_ed'])
            rec['se'+name]=float(row[name+'_se'])
        rows.append(rec)
    return rows

# Input records are keyed on (N, ell, spin exchange parity, one-based rank).
def make_page(records, depth, quantity):
    # Same scale, boundaries and layout on every page. Read data from the
    # released table only. No channel rescales, matching by nearest, or fitting.
    label = {"g":"能隙", "D":"有效维数"}[quantity]
    bw, bh = 1520, 1890
    fig = plt.figure(figsize=(bw/120, bh/120), facecolor="#ffffff", dpi=120)
    ax = fig.add_axes((0,0,1,1))
    ax.set(xlim=(0,bw),ylim=(bh,0))
    ax.axis("off")
    ink, muted, accent = "#112E42","#475C6C","#006C69"
    def txt(x,y,s,px=17,col=ink,align='left',bold=False,font='Microsoft YaHei'):
        ax.text(x,y,s,ha=align,va='center',color=col,fontsize=px*72/120,
                fontfamily=font, fontweight='bold' if bold else 'normal')
    def rect(x,y,w,h,c):
        ax.add_patch(Rectangle((x,y),w,h,facecolor=c,edgecolor='none'))
    grp = [r for r in records if r['depth']==depth]
    assert len(set((r['N'], r['l'], r['p'], r['k']) for r in grp))==len(grp)
    count = max(r['k'] for r in records)
    left,right=205,1352
    dx=(right-left)/count
    def color(err):
        if abs(err)<1:
            return '#E8F0F3',ink
        palette=(('#FBE5C1',ink),('#F0B079',ink),('#B84B1D','white'),('#792B18','white')) if err>0 else (
            ('#DAE9FC',ink),('#ABCBEA',ink),('#225E9C','white'),('#133762','white'))
        return palette[sum(abs(err)>=v for v in (5,10,20))]
    txt(42,39, '模糊球  ISING     /     全谱盲测     •     N = 4 – 8',19,accent,bold=True)
    txt(bw-42,39,('主档 B' if depth=='B' else '诊断档 A')+'     /     独立精确对角化对照',19,muted,'right')
    txt(41,92, f'同一扇区内逐根比较{label}偏差',37,bold=True)
    txt(42,141,'每格上行为 (MC − ED) / ED 的百分比，下行为 ±1 个抽样标准误（百分点）。橙色偏高，蓝色偏低。',20,muted)
    # Labels are independent of color. The bins are for display only.
    for a,(err,name) in enumerate(((-21,'≤ −20'),(-12,'−20 到 −10'),(-7,'−10 到 −5'),(-2,'−5 到 −1'),(0,'绝对值 < 1'),(3,'1 到 5'),(6,'5 到 10'),(13,'10 到 20'),(24,'≥ 20%'))):
        x=41+a*159.8
        bg,fg=color(err)
        rect(x,169,157.8,32,bg)
        txt(x+79,185,name,16,fg,'center',True)
    txt(72,231,'N',18,muted,'center',True)
    txt(147,231,'(ℓ, X)',18,muted,'center',True,'DejaVu Sans')
    for j in range(count):
        txt(left+dx*(j+.5),231,f'{j+1}',17,muted,'center',True,'DejaVu Sans')
    txt(1419,231,'已求 / ED',17,muted,'center',True)
    def fmt(v,signed):
        if v==0: return '0'
        a=abs(v)
        sign=('+' if v>0 else '−') if signed else ''
        if a<0.01:
            mantissa,power=f'{a:.0e}'.split('e')
            return sign+mantissa+'e'+str(int(power)).replace('-','−')
        return sign+(f'{a:.2f}' if a<1 else f'{a:.1f}' if a<100 else f'{a:.0f}')
    seq=((0,1),(0,-1),(1,1),(1,-1),(2,1),(2,-1),(3,1))
    consumed=0
    for n in range(4,9):
        y0=251+(n-4)*302
        rect(40,y0,1440,7*41,'#F6F8FA')
        rect(40,y0,60,7*41,'#E0F2EE')
        txt(70,y0+143,str(n),28,accent,'center',True,'DejaVu Sans')
        for row,(ell,x) in enumerate(seq):
            y=y0+row*41
            txt(149,y+20,'('+str(ell)+', '+('+' if x>0 else '−')+')',18,ink,'center',True,'DejaVu Sans')
            subset=sorted([r for r in grp if (r['N'],r['l'],r['p'])==(n,ell,x)],key=lambda r:r['k'])
            assert subset and len(set(r['dim'] for r in subset))==1
            assert [r['k'] for r in subset]==list(range(1,len(subset)+1))
            dim=subset[0]['dim']
            assert dim>=len(subset)
            txt(1419,y+20,f'{len(subset)} / {dim}',17,ink,'center',False,'DejaVu Sans')
            for i,r in enumerate(subset):
                consumed+=1
                xl=left+dx*i
                xm=xl+dx/2
                if ell==0 and x==1 and i==0:
                    rect(xl,y,dx-2,39,'#DBE0E6')
                    txt(xm,y+19,'真空',16,muted,'center')
                    continue
                ref=r['ed'+quantity]
                assert ref>0
                err=100*(r[quantity]-ref)/ref
                unc=100*r['se'+quantity]/abs(ref)
                assert math.isfinite(err) and math.isfinite(unc) and unc>=0
                bg,fg=color(err)
                rect(xl,y,dx-2,39,bg)
                txt(xm,y+11,fmt(err,True),16,fg,'center',True,'DejaVu Sans')
                txt(xm,y+29,'±'+fmt(unc,False),13,fg,'center',False,'DejaVu Sans')
    assert consumed==len(grp)
    txt(41,1781,'横向按能量从低到高编号。每行标明角动量与自旋交换宇称，相同序号不保证物理身份相同。',18,ink)
    txt(41,1816,'空白处无 MC 根，右列为已求根数 / ED 总重数。标准误不含变分截断误差，色阶只表示点估计。',18,muted)
    txt(41,1852,NOTE[quantity],18,muted)
    return fig

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    assert sha(INPUT)==PIN, 'released input mismatch'
    records=load_records()
    for k in ('Microsoft YaHei','DejaVu Sans'):
        font_manager.findfont(k,fallback_to_default=False)
    out = ROOT / 'spectrum.pdf'
    files=[out]
    with mpl.rc_context({'pdf.fonttype':42, 'axes.unicode_minus':True, 'savefig.facecolor':'white'}):
        with PdfPages(out, metadata={'Title':'Ising 6 • 同扇区逐根误差', 'CreationDate':None, 'ModDate':None}) as pdf:
            for depth in ('B','A'):
                for quantity in ('g','D'):
                    fig=make_page(records, depth, quantity)
                    pdf.savefig(fig)
                    if depth=='B':
                        fn=ROOT/('gaps.png' if quantity=='g' else 'dimensions.png')
                        fig.savefig(fn, dpi=120, facecolor='white')
                        with Image.open(fn) as im:
                            assert im.size==(1520,1890) and im.getchannel('A').getextrema()==(255,255)
                        files.append(fn)
                    plt.close(fig)
    (ROOT/'atlas.json').write_text(json.dumps(dict(
        input=INPUT.name, source_sha256=PIN, python=platform.python_version(), matplotlib=mpl.__version__,
        script_sha256=sha(Path(__file__)), files={f.name:sha(f) for f in files},
        roots={s:sum(1 for r in records if r['depth']==s) for s in ('A','B')},
        pages=['B gaps', 'B dimensions', 'A gaps', 'A dimensions'],
        scale='100*(MC-ED)/ED, SE in percentage points; ED is treated as deterministic',
        exclusions='Only the vacuum relative error is undefined. Blank cells are uncomputed or outside the sector. See levels.csv for all flags and ED-only ranks.'
    ),ensure_ascii=False,indent=2)+'\n', encoding='utf8')

if __name__ == '__main__':
    main()

"""Reproduce the adopted Fig.3 from bundled measurements; Python only.
No cluster access, skill installation, raw-data merge, or external file tree is needed.
"""
from pathlib import Path
import argparse,csv,json,hashlib
from decimal import Decimal,localcontext
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator
import scienceplots
BASE=Path(__file__).resolve().parents[1]
OUT=BASE/"reproduced"


GRID=[i/10 for i in range(21)]

COMMON=sorted(GRID+[.885,.895,.905])

COLORS={5:'#3C5488',6:'#42867A',7:'#839B45',8:'#B7A146',9:'#D3834B',10:'#B94F55',11:'#7853A5',12:'#555555'}

MARKERS={5:'o',6:'^',7:'s',8:'v',9:'D',10:'*',11:'P',12:'X'}

METHOD={'m2_component':('#3C5488','o',r'$\langle m_i^2\rangle$'),
        'A_phi':('#D3834B','^',r'$|\langle\phi|m_i|0\rangle|$')}

WINDOWS={'N5-9':range(5,10),'N6-9':range(6,10),'N7-9':range(7,10),
         'N5-12':range(5,13),'N6-12':range(6,13),'N7-12':range(7,13),
         'N8-12':range(8,13),'N9-12':range(9,13)}

def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def write(p,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys,quoting=csv.QUOTE_ALL);w.writeheader();w.writerows(rows)

def fit(rows,g,obs,window):
    ns=list(WINDOWS[window]);rs=[next(r for r in rows if int(r['N'])==n and float(r['g'])==g) for n in ns]
    x=np.log(ns);y=np.log([float(r[obs]) for r in rs]);xc=x-x.mean()
    slope=float(np.dot(xc,y-y.mean())/np.dot(xc,xc));intercept=float(y.mean()-slope*x.mean())
    delta=slope*(-1 if obs=='m2_component' else -2);res=y-intercept-slope*x
    # Independent 60-digit arithmetic, with a distinct implementation.
    with localcontext() as ctx:
        ctx.prec=60
        xd=[Decimal(n).ln() for n in ns];yd=[Decimal(r[obs]).ln() for r in rs]
        count=Decimal(len(ns));sx=sum(xd);sy=sum(yd)
        sd=(count*sum(a*b for a,b in zip(xd,yd))-sx*sy)/(count*sum(a*a for a in xd)-sx*sx)
        independent=float(sd*(-1 if obs=='m2_component' else -2))
    assert abs(delta-independent)<1e-12
    return {'g':g,'observable':obs,'window':window,'Ns':';'.join(map(str,ns)),
            'n_points':len(ns),'residual_df':len(ns)-2,'Delta_effective':delta,
            'log_intercept':intercept,'log_slope':slope,'rms_log_residual':float(np.sqrt(np.mean(res**2))),
            'max_relative_residual':float(np.max(np.abs(np.expm1(res)))),
            'Decimal60_difference':abs(delta-independent),'weighting':'equal in ln(observable)',
            'interpretation':'finite-window exponent; deterministic residuals are not statistical uncertainty'}

def point(ax,x,y,n,ms=None):
    return ax.plot(x,y,ls='none',color=COLORS[n],marker=MARKERS[n],
        ms=ms or (4.6 if n==10 else 3.8 if n==12 else 3.2),mec=COLORS[n],mew=.5,zorder=3)[0]

def legend(ax):
    handles=[Line2D([],[],ls='none',color=COLORS[n],marker=MARKERS[n],ms=4 if n==10 else 3.3,label=str(n)) for n in range(5,13)]
    ax.legend(handles=handles,title=r'$N_{\rm orb}$',title_fontsize=7,ncol=2,fontsize=6.8,
              loc='upper right',columnspacing=.85,handlelength=.9,handletextpad=.35,borderaxespad=.5,labelspacing=.3)

def decorate(ax,label):
    ax.set_xlabel(r'$V/U$',labelpad=3);ax.set_ylabel(label,labelpad=3)
    ax.xaxis.set_minor_locator(AutoMinorLocator(2));ax.yaxis.set_minor_locator(AutoMinorLocator(2))

def geometry(fig):
    fig.canvas.draw();renderer=fig.canvas.get_renderer();bad=[]
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_visible() and t.get_text():
            b=t.get_window_extent(renderer)
            if b.x0 < -1 or b.y0 < -1 or b.x1>fig.bbox.width+1 or b.y1>fig.bbox.height+1:bad.append(t.get_text())
    assert not bad,bad

def series(fits,obs,window):return sorted([r for r in fits if r['observable']==obs and r['window']==window],key=lambda r:r['g'])

def main_plot(rows,fits,provenance,zoom=False):
    fig,axes=plt.subplots(1,3,figsize=(178/25.4,74/25.4))
    fig.subplots_adjust(left=.074,right=.989,bottom=.205,top=.90,wspace=.38)
    for j,(ax,power,obs,lab) in enumerate(zip(axes[:2],[.5,.25],METHOD,
            [r'$N_{\rm orb}^{1/2}\langle m_i^2\rangle$',r'$N_{\rm orb}^{1/4}|\langle\phi|m_i|0\rangle|$'])):
        for n in range(5,13):
            rs=[r for r in rows if int(r['N'])==n];grid=[r for r in rs if float(r['g']) in COMMON]
            ax.plot([float(r['g']) for r in grid],[n**power*float(r[obs]) for r in grid],color=COLORS[n],lw=.65,zorder=1)
            for r in rs:
                g=float(r['g'])
                if not zoom or .8<=g<=1.1:point(ax,g,n**power*float(r[obs]),n,ms=None if g in GRID else 2.2)
        decorate(ax,lab);ax.set_title(f'({chr(97+j)})',loc='left',fontweight='bold',pad=5)
        ax.set_xlim((.8,1.1) if zoom else (-.025,2.025));ax.set_xticks([.8,.9,1,1.1] if zoom else [0,.5,1,1.5,2])
        if zoom:
            vals=[int(r['N'])**power*float(r[obs]) for r in rows if .8<=float(r['g'])<=1.1]
            lo,hi=min(vals),max(vals);ax.set_ylim(lo-.14*(hi-lo),hi+.60*(hi-lo))
        else:
            lo,hi=ax.get_ylim();ax.set_ylim(lo,hi+.10*(hi-lo))
    legend(axes[0])
    ax=axes[2]
    for obs,(col,mk,label) in METHOD.items():
        fs=series(fits,obs,'N5-12')
        ax.plot([r['g'] for r in fs],[r['Delta_effective'] for r in fs],color=col,marker=mk,ms=3.1,lw=.8,label=label,markevery=[i for i,r in enumerate(fs) if r['g'] in GRID])
    decorate(ax,r'$\Delta_\phi^{\rm eff}$');ax.set_title('(c)',loc='left',fontweight='bold',pad=5)
    ax.set_xlim((.8,1.1) if zoom else (-.025,2.025));ax.set_xticks([.8,.9,1,1.1] if zoom else [0,.5,1,1.5,2])
    ax.set_ylim((.55,.64) if zoom else (.30,.73))
    ax.legend(loc='lower right',fontsize=6.6,handlelength=1.3,handletextpad=.4)
    ax.text(.04,.95,r'$N_{\rm orb}=5$–$12$',transform=ax.transAxes,va='top',fontsize=7)
    emit(fig,'Fig03abc_wide_N5_12_zoom' if zoom else 'Fig03abc_wide_N5_12',provenance)

def emit(fig,stem,provenance):
    geometry(fig)
    stem="Fig03_zoom" if stem.endswith("_zoom") else "Fig03"
    for ext in ["pdf","svg","png"]:
        fig.savefig(OUT/(stem+"."+ext),dpi=400,bbox_inches=None,facecolor="white")
    (OUT/(stem+"_provenance.json")).write_text(json.dumps(provenance,indent=2),encoding="utf-8")
    plt.close(fig)

def main():
    global OUT
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,default=BASE/"data/source_data_211_points.csv")
    parser.add_argument("--output-dir",type=Path,default=BASE/"reproduced")
    parser.add_argument("--zoom",action="store_true",help="Also export the existing 0.8-1.1 zoom")
    args=parser.parse_args();OUT=args.output_dir.resolve();OUT.mkdir(parents=True,exist_ok=True)
    rows=read(args.source)
    assert len(rows)==211 and len({(int(r["N"]),float(r["g"])) for r in rows})==211
    assert all(r["status"]=="ok" for r in rows)
    for n in range(5,13):
        assert all(any(int(r["N"])==n and float(r["g"])==g for r in rows) for g in COMMON)
    fits=[fit(rows,g,obs,win) for g in COMMON for obs in METHOD for win in WINDOWS]
    write(OUT/"FSS_all_windows.csv",fits)
    provenance={"source_sha256":hashlib.sha256(args.source.read_bytes()).hexdigest(),
        "points":211,"common_grid_points":192,"primary_window":"N5-12", "gstar_highlights":False,
        "y3_reference_line":False,"uncertainty":"finite-window sensitivity; no statistical error bars"}
    rc={'font.family':'serif','font.serif':['STIXGeneral'],'mathtext.fontset':'stix','font.size':8,
        'axes.labelsize':9,'axes.titlesize':8.5,'xtick.labelsize':7.2,'ytick.labelsize':7.2,
        'axes.linewidth':.6,'legend.frameon':False,'savefig.bbox':None,'pdf.fonttype':42,'svg.fonttype':'none'}
    with plt.style.context(["science","no-latex"]),matplotlib.rc_context(rc):
        main_plot(rows,fits,provenance)
        if args.zoom:main_plot(rows,fits,provenance,zoom=True)
    print("Reproduced Fig03; 211 measurements, 384 checked fits:",OUT)
if __name__=="__main__":main()

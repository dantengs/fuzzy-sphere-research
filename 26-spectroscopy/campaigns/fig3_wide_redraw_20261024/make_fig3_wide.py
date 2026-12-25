"""Validate/merge local Fig.3 measurements and redraw the complete wide grid.

Uses no network, cluster monitoring, eigenstate solves, or paper numerical points.
"""
from pathlib import Path
import csv, json, hashlib, sys, math, struct, shutil, importlib.metadata
from collections import Counter
from decimal import Decimal, localcontext
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator, NullFormatter, ScalarFormatter
import scienceplots

ROOT=Path(__file__).resolve().parent
DATA=ROOT.parent/'fig3_m2_submit_20261023'
OUT=ROOT/'outputs'
GRID=[i/10 for i in range(21)]
COMMON=sorted(GRID+[.885,.895,.905])
COLORS={5:'#3C5488',6:'#42867A',7:'#839B45',8:'#B7A146',9:'#D3834B',10:'#B94F55',11:'#7853A5',12:'#555555'}
MARKERS={5:'o',6:'^',7:'s',8:'v',9:'D',10:'*',11:'P',12:'X'}
METHOD={'m2_component':('#3C5488','o',r'$\langle m_i^2\rangle$'),
        'A_phi':('#D3834B','^',r'$|\langle\phi|m_i|0\rangle|$')}
WINDOWS={'N5-9':range(5,10),'N6-9':range(6,10),'N7-9':range(7,10),
         'N5-12':range(5,13),'N6-12':range(6,13),'N7-12':range(7,13),
         'N8-12':range(8,13),'N9-12':range(9,13)}

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys,quoting=csv.QUOTE_ALL);w.writeheader();w.writerows(rows)
def dump(p,obj):Path(p).write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')

def merge_validate():
    inputs=[DATA/'results_N5_12_all.csv']+[DATA/'results_wide'/f'N{n}'/'results.csv' for n in range(5,13)]
    merged={};duplicates=[];receipts=[];raw_rows=[]
    for p in inputs:
        rs=read(p);receipts.append({'file':str(p.relative_to(ROOT.parent)),'rows':len(rs),'sha256':sha(p)})
        for source in rs:
            r=dict(source);n=int(r['N']);g=float(r['g']);key=(n,g.hex());raw_rows.append(r)
            assert r['status']=='ok' and 5<=n<=12 and 0<=g<=2
            assert float.fromhex(r['g_hex'])==g
            bits=f'{struct.unpack(">Q",struct.pack(">d",g))[0]:064b}'
            assert int(r['g_bits'],2)==int(bits,2)
            r['g_bits']=bits
            for field in ['ground_H_res','phi_H_res','ground_C2_res','phi_C2_res']:
                assert math.isfinite(float(r[field])) and float(r[field])<1e-9
            for field in ['ground_norm','phi_norm']:assert abs(float(r[field])-1)<1e-10
            assert abs(float(r['ground_C2']))<1e-9 and abs(float(r['phi_C2'])-2)<1e-9
            assert r['phi_P_phys']=='-1'
            a=float(r['A_phi']);m=float(r['m2_component'])
            assert a>0 and m>0 and a*a<=m+1e-10
            assert abs(a-abs(float(r['Q_amp_raw']))/n)<1e-10
            assert abs(a-math.sqrt(4*math.pi)*abs(float(r['Gamma0_amp'])))<1e-10
            assert abs(m-4*math.pi*float(r['Gamma0_norm2']))<1e-10
            assert abs(5*m-float(r['m2_SO5sum']))<1e-10
            if r.get('runner')=='v3':
                assert int(r['ground_multiplicity'])==int(r['phi_multiplicity'])==1
            if g==0:
                assert r.get('runner')=='v3'
                assert abs(m-4*(n+4)/(5*n))<1e-10 and abs(a*a-m)<1e-10
                assert abs(float(r['gap_phi']))<1e-9
            r['source_csv']=str(p.relative_to(ROOT.parent))
            if key in merged:
                old=merged[key]
                diff=max(abs(float(r[k])-float(old[k])) for k in ['A_phi','m2_component'])
                assert diff<1e-10
                duplicates.append({'N':n,'g':g,'max_observable_difference':diff,'retained':old['source_csv'],'repeat':r['source_csv']})
            else:merged[key]=r
    rows=sorted(merged.values(),key=lambda r:(int(r['N']),float(r['g'])))
    assert len(rows)==211
    for n in range(5,13):
        assert all((n,g.hex()) in merged for g in COMMON)
    write(OUT/'source_data_211_points.csv',rows);write(OUT/'duplicate_controls.csv',duplicates)
    # Preserve original merged file, including the pre-N12 state, once per redraw.
    snapshot=ROOT/'history'/'results_all_merged_before_N12.csv';snapshot.parent.mkdir(exist_ok=True)
    if not snapshot.exists():shutil.copy2(DATA/'results_all_merged.csv',snapshot)
    temporary=DATA/'results_all_merged.csv.tmp';write(temporary,rows);temporary.replace(DATA/'results_all_merged.csv')
    qa={'inputs':receipts,'input_rows':len(raw_rows),'unique_points':len(rows),
        'duplicate_controls':len(duplicates),'maximum_duplicate_observable_difference':max(r['max_observable_difference'] for r in duplicates),
        'regular_grid_points':168,'common_grid_including_local_refinement':192,'other_actual_points':19,
        'per_N_counts':dict(Counter(int(r['N']) for r in rows)),
        'g_zero_analytic_checks':'all eight passed; C2/P-resolved v3 multiplicity one',
        'N12_csv_sha256':sha(DATA/'results_wide'/'N12'/'results.csv'),
        'source_csvs_modified':False,'merged_summary_updated':True,
        'backup_monitored':False,'new_cluster_jobs':0,'new_eigensolves':0}
    dump(OUT/'VALIDATION.json',qa)
    return rows,qa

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
def emit(fig,stem,provenance):
    geometry(fig)
    from figure_export import export_figure
    export_figure(fig,OUT/stem,formats=['pdf','svg','png'],dpi=400,bbox_inches=None,
                  overwrite=True,font_mode='truetype',facecolor='white',write_manifest=True,provenance=provenance)
    plt.close(fig)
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

def diagnostics(rows,fits,provenance):
    fig,axes=plt.subplots(1,2,figsize=(178/25.4,78/25.4))
    fig.subplots_adjust(left=.08,right=.985,bottom=.18,top=.81,wspace=.28)
    styles=[('N5-9',':',.85),('N5-12','-',1.1),('N7-12','--',.85),('N9-12','-.',.85)]
    for ax,obs in zip(axes,METHOD):
        color,marker,label=METHOD[obs]
        for win,ls,lw in styles:
            fs=series(fits,obs,win)
            ax.plot([r['g'] for r in fs],[r['Delta_effective'] for r in fs],ls=ls,lw=lw,color=color,label=win)
        decorate(ax,r'$\Delta_\phi^{\rm eff}$');ax.set_xlim(0,2);ax.set_xticks([0,.5,1,1.5,2]);ax.set_ylim(.25,.73)
        ax.set_title(('(a) ' if obs=='m2_component' else '(b) ')+label,pad=6)
    hs,ls=axes[0].get_legend_handles_labels();fig.legend(hs,ls,loc='upper center',ncol=4,fontsize=7,bbox_to_anchor=(.53,.995))
    emit(fig,'Fig03c_size_window_comparison',provenance)

    fig,axes=plt.subplots(2,2,figsize=(178/25.4,124/25.4),gridspec_kw={'height_ratios':[1.6,1]})
    fig.subplots_adjust(left=.10,right=.985,bottom=.11,top=.91,hspace=.26,wspace=.30)
    residuals=[]
    for j,obs in enumerate(METHOD):
        ax=axes[0,j];lo=axes[1,j]
        for win,ls in [('N5-9','--'),('N5-12','-')]:
            f=next(f for f in fits if f['g']==.9 and f['observable']==obs and f['window']==win)
            domain=np.linspace(5,12,100);pred=np.exp(f['log_intercept']+f['log_slope']*np.log(domain))
            ax.plot(domain,pred,color='.55' if win=='N5-9' else METHOD[obs][0],ls=ls,lw=.8,label=win)
            vals=[]
            for n in range(5,13):
                r=next(r for r in rows if int(r['N'])==n and float(r['g'])==.9);v=float(r[obs])
                rel=100*np.expm1(np.log(v)-f['log_intercept']-f['log_slope']*np.log(n));vals.append(rel)
                if win=='N5-12':point(ax,n,v,n)
                residuals.append({'g':.9,'observable':obs,'window':win,'N':n,'relative_residual_percent':rel,'in_fit':n in WINDOWS[win]})
            lo.plot(range(5,13),vals,color='.55' if win=='N5-9' else METHOD[obs][0],ls=ls,marker='o' if win=='N5-12' else None,ms=2.5,lw=.8)
        ax.set_xscale('log');ax.set_yscale('log');lo.axhline(0,color='.75',lw=.6)
        ax.set_ylabel(METHOD[obs][2]);lo.set_ylabel('Residual (%)');lo.set_xlabel(r'$N_{\rm orb}$')
        for a in [ax,lo]:a.set_xlim(4.7,12.4);a.set_xticks(range(5,13),[str(n) for n in range(5,13)]);a.xaxis.set_minor_formatter(NullFormatter())
        ax.set_ylim((.75,1.45) if obs=='m2_component' else (.82,1.2))
        ax.set_yticks([.8,1.,1.2,1.4] if obs=='m2_component' else [.9,1.,1.1])
        ax.yaxis.set_major_formatter(ScalarFormatter());ax.yaxis.set_minor_formatter(NullFormatter());ax.set_title(r'$V/U=0.9$');ax.legend(fontsize=7)
    emit(fig,'FSS_g090_largeN_fits_residuals',provenance);write(OUT/'FSS_g090_residuals.csv',residuals)

def main():
    OUT.mkdir(exist_ok=True);sys.path.insert(0,str(Path.home()/'.codex/skills/scientific-visualization/scripts'))
    rows,qa=merge_validate();fits=[fit(rows,g,obs,win) for g in COMMON for obs in METHOD for win in WINDOWS]
    optimized=[{'N':int(r['N']),'gstar':float(r['g']),
        'scaled_m2_at_gstar':int(r['N'])**.5*float(r['m2_component']),
        'mark':'not specially highlighted in current figure; actual measurement retained'}
        for r in rows if r['is_gstar'].lower()=='true']
    assert [r['N'] for r in optimized]==list(range(5,13))
    write(OUT/'gstar_marks_panel_a.csv',optimized)
    write(OUT/'FSS_all_windows.csv',fits)
    sensitivity=[]
    for g in COMMON:
        for obs in METHOD:
            lookup={r['window']:r['Delta_effective'] for r in fits if r['g']==g and r['observable']==obs}
            old=[lookup[f'N{n}-9'] for n in [5,6,7]];new=[lookup[f'N{n}-12'] for n in [5,6,7]]
            sensitivity.append({'g':g,'observable':obs,'old_N5_9':lookup['N5-9'],'new_N5_12':lookup['N5-12'],
                'shift':lookup['N5-12']-lookup['N5-9'],'old_Nmin5_6_7_span':max(old)-min(old),
                'new_Nmin5_6_7_span':max(new)-min(new),'span_ratio_new_over_old':(max(new)-min(new))/(max(old)-min(old)),
                'meaning':'same three Nmin choices; sensitivity range, not statistical error'})
    write(OUT/'FSS_window_stability.csv',sensitivity)
    provenance={'source_sha256':sha(OUT/'source_data_211_points.csv'),'operator':'m_i=Q_i/N, one SO5 component',
        'common_g':COMMON,'sizes':list(range(5,13)),'primary_FSS':'equal-weight log fit, N5-12, two parameters',
        'uncertainty':'no statistical intervals; size-window comparison exported separately',
        'g_zero':'v3 degeneracy resolution plus analytic check','points':211}
    rc={'font.family':'serif','font.serif':['STIXGeneral'],'mathtext.fontset':'stix','font.size':8,
        'axes.labelsize':9,'axes.titlesize':8.5,'xtick.labelsize':7.2,'ytick.labelsize':7.2,
        'axes.linewidth':.6,'legend.frameon':False,'savefig.bbox':None,'pdf.fonttype':42,'svg.fonttype':'none'}
    with plt.style.context(['science','no-latex']),matplotlib.rc_context(rc):
        main_plot(rows,fits,provenance);main_plot(rows,fits,provenance,zoom=True);diagnostics(rows,fits,provenance)
    qa.update({'all_fits':len(fits),'primary_fits':48,'Decimal60_max_difference':max(r['Decimal60_difference'] for r in fits),
        'python':sys.version,'numpy':np.__version__,'matplotlib':matplotlib.__version__,'SciencePlots':importlib.metadata.version('SciencePlots'),
        'statistical_error_bars':False,'visual_review':'pending','g090_comparison':[r for r in sensitivity if r['g']==.9],
        'gstar_coordinates_retained':optimized,'panel_a_gstar_marks':False,'panel_a_y3_reference_line':False})
    dump(OUT/'QA.json',qa);print(json.dumps(qa,ensure_ascii=False,indent=2))

if __name__=='__main__':main()

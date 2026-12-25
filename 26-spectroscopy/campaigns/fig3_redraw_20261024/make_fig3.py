"""Replot new m=Q/N measurements; fixed-g FSS never uses g*(N) controls.

python make_fig3.py
Requires numpy, matplotlib, SciencePlots, and installed scientific-visualization.
"""
from pathlib import Path
import sys,csv,json,hashlib,importlib.metadata
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator,MultipleLocator,NullFormatter,ScalarFormatter
import scienceplots

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'outputs'
SOURCE=ROOT/'validation'/'validated_points.csv'
COMMON=[.885,.895,.9,.905]
COLORS={5:'#3C5488',6:'#42867A',7:'#839B45',8:'#B7A146',9:'#D3834B',10:'#B94F55',11:'#7853A5',12:'#555555'}
MARKERS={5:'o',6:'^',7:'s',8:'v',9:'D',10:'*',11:'P',12:'X'}
METHOD={'m2_component':('#3C5488','o',r'$\langle m_i^2\rangle$'),
        'A_phi':('#D3834B','^',r'$|\langle\phi|m_i|0\rangle|$')}
WINS=[('N5-9',[5,6,7,8,9]),('N6-9',[6,7,8,9]),('N7-9',[7,8,9])]

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
    with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),quoting=csv.QUOTE_ALL);w.writeheader();w.writerows(rows)

def points():
    rows=[]
    for r in read(SOURCE):
        n=int(r['N']);g=float(r['g']);a=float(r['A_phi']);m=float(r['m2_component'])
        rows.append({'N':n,'g':g,'g_hex':r['g_hex'],'g_bits':r['g_bits'],'is_gstar':r['is_gstar'].lower()=='true',
                     'A_phi':a,'m2_component':m,'m2_SO5sum':float(r['m2_SO5sum']),
                     'scaled_m2':n**.5*m,'scaled_A':n**.25*a,'phi_fraction_A2_over_m2':a*a/m,
                     'source_job_id':r['source_job_id'],'basis_sha':r['basis_sha'],'status':r['status']})
    assert len(rows)==40 and len({(r['N'],r['g'].hex()) for r in rows})==40
    assert all(r['status']=='ok' and len(r['g_bits'])==64 for r in rows)
    return rows

def fit(rows,g,ns,observable,window):
    selected=sorted([r for r in rows if r['g']==g and r['N'] in ns],key=lambda r:r['N'])
    assert [r['N'] for r in selected]==ns
    x=np.log([r['N'] for r in selected]);y=np.log([r[observable] for r in selected])
    xc=x-x.mean();slope=float(np.dot(xc,y-y.mean())/np.dot(xc,xc));intercept=float(y.mean()-slope*x.mean())
    factor=-1 if observable=='m2_component' else -2
    pred=intercept+slope*x;res=y-pred
    return {'g':g,'observable':observable,'window':window,'Ns':';'.join(map(str,ns)),
            'n_points':len(ns),'n_parameters':2,'residual_df':len(ns)-2,
            'Delta_effective':factor*slope,'log_intercept':intercept,'log_slope':slope,
            'rms_log_residual':float(np.sqrt(np.mean(res**2))),
            'max_relative_residual':float(np.max(np.abs(np.expm1(res)))),
            'weighting':'equal weight in natural-log observation',
            'interpretation':'finite-window effective exponent; deterministic residuals are not statistical uncertainty'}

def point(ax,x,y,n,*,hollow=False):
    return ax.plot(x,y,color=COLORS[n],marker=MARKERS[n],ls='none',mfc='white' if hollow else COLORS[n],
                   mec=COLORS[n],ms=3.6 if n not in [10,12] else 5.1 if n==10 else 4.1,mew=.65,zorder=4)[0]

def size_legend(ax,ns,loc='upper right',**kwargs):
    hs=[Line2D([],[],color=COLORS[n],marker=MARKERS[n],ls='none',ms=3.5 if n!=10 else 5.2,label=str(n)) for n in ns]
    return ax.legend(handles=hs,title=r'$N_{\rm orb}$',title_fontsize=7,ncol=2,fontsize=6.7,loc=loc,
                     columnspacing=.75,handletextpad=.35,handlelength=.9,borderaxespad=.5,labelspacing=.25,**kwargs)

def geometry(fig):
    fig.canvas.draw();renderer=fig.canvas.get_renderer();outside=[]
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_visible() and t.get_text():
            b=t.get_window_extent(renderer)
            if b.x0<-1 or b.y0<-1 or b.x1>fig.bbox.width+1 or b.y1>fig.bbox.height+1:outside.append(t.get_text())
    assert not outside,f'Clipped text: {outside}'

def emit(fig,stem,export_figure,provenance):
    geometry(fig)
    export_figure(fig,OUT/stem,formats=['pdf','svg','png'],dpi=400,bbox_inches=None,overwrite=True,
                  font_mode='truetype',facecolor='white',write_manifest=True,provenance=provenance)
    plt.close(fig)

def plot_observables(ax,rows,key,*,common_only=False):
    for n in sorted({r['N'] for r in rows}):
        rs=sorted([r for r in rows if r['N']==n and (not common_only or r['g'] in COMMON)],key=lambda r:r['g'])
        if not rs:continue
        # Four explicitly computed common-grid values are connected. Other points remain isolated.
        grid=[r for r in rs if r['g'] in COMMON]
        if len(grid)==4:
            ax.plot([r['g'] for r in grid],[r[key] for r in grid],color=COLORS[n],lw=.75,zorder=1)
        if n==12 and not common_only:
            ax.plot([r['g'] for r in rs],[r[key] for r in rs],color=COLORS[n],lw=.65,ls='--',zorder=1)
        for r in rs:point(ax,r['g'],r[key],n)
    ax.set_xlabel(r'$g=V/U$',labelpad=4)
    ax.xaxis.set_minor_locator(AutoMinorLocator(2));ax.yaxis.set_minor_locator(AutoMinorLocator(2))

def main():
    sys.path.insert(0,str(Path.home()/'.codex'/'skills'/'scientific-visualization'/'scripts'))
    from figure_export import export_figure
    OUT.mkdir(exist_ok=True);rows=points();fits=[]
    for g in COMMON:
        for window,ns in WINS:
            for obs in METHOD:fits.append(fit(rows,g,ns,obs,window))
    for obs in METHOD:fits.append(fit(rows,.9,[5,6,7,8,9,11],obs,'N5-9+11'))
    write(OUT/'source_data_40_points.csv',rows);write(OUT/'FSS_fit_results.csv',fits)
    pairs=[]
    for g,ns in [(.9437,[10,11]),(.9753477137817606,[11,12])]:
        for obs in METHOD:pairs.append(fit(rows,g,ns,obs,'two-size-only'))
    write(OUT/'two_size_diagnostics_not_main_FSS.csv',pairs)
    ranges=[]
    for g in COMMON:
        for obs in METHOD:
            fs=[f for f in fits if f['g']==g and f['observable']==obs and f['window']!='N5-9+11']
            vals=[f['Delta_effective'] for f in fs]
            ranges.append({'g':g,'observable':obs,'main_window':'N5-9',
                           'Delta_main':next(f['Delta_effective'] for f in fs if f['window']=='N5-9'),
                           'Delta_min_windows':min(vals),'Delta_max_windows':max(vals),
                           'window_span':max(vals)-min(vals),'interpretation':'window sensitivity, not 1sigma; N7-9 has df=1'})
    write(OUT/'FSS_window_sensitivity.csv',ranges)
    controls=[r for r in rows if r['is_gstar']];assert len(controls)==8
    write(OUT/'gstar_controls_8_points.csv',controls)
    provenance={'validated_source_sha256':sha(SOURCE),'jobs':[5355,5363,5364,5365],
                'operator':'m_i=Q_i/N; one SO5 vector component',
                'points':40,'FSS':'equal-weight 2parameter log fit at fixed g; N5-9 primary window',
                'uncertainty':'no statistical intervals; window sensitivity separately recorded',
                'gstar_controls_not_used_as_fixed_g_series':True}
    rc={'font.family':'serif','font.serif':['STIXGeneral'],'mathtext.fontset':'stix','font.size':8,
        'axes.labelsize':9,'axes.titlesize':8.5,'xtick.labelsize':7.4,'ytick.labelsize':7.4,
        'axes.linewidth':.6,'legend.frameon':False,'savefig.bbox':None,'pdf.fonttype':42,'svg.fonttype':'none'}
    with plt.style.context(['science','no-latex']),matplotlib.rc_context(rc):
        fig,axes=plt.subplots(1,3,figsize=(178/25.4,74/25.4))
        fig.subplots_adjust(left=.075,right=.992,bottom=.22,top=.87,wspace=.36)
        for ax,key in zip(axes[:2],['scaled_m2','scaled_A']):
            plot_observables(ax,rows,key);ax.set_xlim(.855,1.016);ax.set_xticks([.86,.90,.94,.98,1.02])
        axes[0].set_ylabel(r'$N_{\rm orb}^{1/2}\langle m_i^2\rangle$')
        axes[1].set_ylabel(r'$N_{\rm orb}^{1/4}|\langle\phi|m_i|0\rangle|$')
        axes[0].set_title('(a) Order-parameter variance');axes[1].set_title('(b) Transition amplitude')
        size_legend(axes[0],list(range(5,13)))
        ax=axes[2]
        for obs,(color,marker,label) in METHOD.items():
            fs=sorted([f for f in fits if f['window']=='N5-9' and f['observable']==obs],key=lambda f:f['g'])
            ax.plot([f['g'] for f in fs],[f['Delta_effective'] for f in fs],color=color,marker=marker,lw=.85,ms=3.5,label=label)
        ax.set_xlim(.882,.908);ax.set_xticks([.885,.895,.905]);ax.set_ylim(.58,.618)
        ax.set_xlabel(r'$g=V/U$',labelpad=4);ax.set_ylabel(r'$\Delta_\phi^{\rm eff}$')
        ax.set_title('(c) Fixed-$g$ FSS, $N=5$–$9$');ax.legend(loc='upper left',fontsize=6.3,handlelength=1.3,borderaxespad=.4)
        ax.xaxis.set_minor_locator(AutoMinorLocator(2));ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        emit(fig,'Fig03abc_completed_measurements',export_figure,provenance)

        fig,axes=plt.subplots(1,2,figsize=(178/25.4,72/25.4))
        fig.subplots_adjust(left=.085,right=.985,bottom=.22,top=.86,wspace=.32)
        for ax,key,label,title in zip(axes,['scaled_m2','scaled_A'],[r'$N^{1/2}\langle m_i^2\rangle$',r'$N^{1/4}A_\phi$'],['(a) Common-grid variance','(b) Common-grid amplitude']):
            plot_observables(ax,[r for r in rows if r['N']<=9 and r['g'] in COMMON],key,common_only=True)
            ax.set_xlim(.883,.907);ax.set_xticks(COMMON);ax.set_ylabel(label);ax.set_title(title)
        size_legend(axes[0],list(range(5,10)),loc='center right',bbox_to_anchor=(.99,.78))
        emit(fig,'Fig03ab_common_grid_zoom',export_figure,provenance)

        fig,axes=plt.subplots(1,2,figsize=(178/25.4,72/25.4))
        fig.subplots_adjust(left=.085,right=.985,bottom=.22,top=.84,wspace=.32)
        styles=[('N5-9','#3C5488','o','-'),('N6-9','#42867A','s','--'),('N7-9','#D3834B','^',':')]
        for ax,obs in zip(axes,METHOD):
            for win,col,mk,ls in styles:
                fs=sorted([f for f in fits if f['observable']==obs and f['window']==win],key=lambda f:f['g'])
                ax.plot([f['g'] for f in fs],[f['Delta_effective'] for f in fs],color=col,marker=mk,ls=ls,lw=.8,ms=3.5,label=win)
            ext=next(f for f in fits if f['observable']==obs and f['window']=='N5-9+11')
            ax.plot(.9,ext['Delta_effective'],marker='P',ls='none',color=COLORS[11],ms=5,mfc='white',label='N5–9 + N11, only $g=.9$')
            ax.set_xlim(.882,.908);ax.set_xticks(COMMON);ax.set_xlabel(r'$g=V/U$');ax.set_ylabel(r'$\Delta_\phi^{\rm eff}$')
            ax.set_title('(a) From '+r'$\langle m_i^2\rangle$' if obs=='m2_component' else '(b) From '+r'$A_\phi$')
            ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        handles,labels=axes[0].get_legend_handles_labels()
        fig.legend(handles,labels,loc='upper center',bbox_to_anchor=(.53,.99),ncol=4,fontsize=6.6,
                   columnspacing=1.0,handlelength=1.4,handletextpad=.35)
        emit(fig,'Fig03c_window_sensitivity',export_figure,provenance)

        fig,axes=plt.subplots(2,2,figsize=(178/25.4,128/25.4),gridspec_kw={'height_ratios':[1.5,1]})
        fig.subplots_adjust(left=.10,right=.985,bottom=.10,top=.92,hspace=.28,wspace=.30)
        diagnostic=[]
        for j,obs in enumerate(METHOD):
            f=next(f for f in fits if f['g']==.9 and f['window']=='N5-9' and f['observable']==obs)
            series=sorted([r for r in rows if r['g']==.9],key=lambda r:r['N'])
            ax=axes[0,j];lo=axes[1,j]
            for domain,ls in [(np.linspace(5,9,100),'-'),(np.linspace(9,11.2,60),'--')]:
                pred=np.exp(f['log_intercept']+f['log_slope']*np.log(domain));ax.plot(domain,pred,color='#8794A7',lw=.9,ls=ls,zorder=0)
            for r in series:
                n=r['N'];y=r[obs];p=np.exp(f['log_intercept']+f['log_slope']*np.log(n));rel=(y/p-1)*100
                point(ax,n,y,n,hollow=n==11);point(lo,n,rel,n,hollow=n==11)
                diagnostic.append({'g':.9,'observable':obs,'N':n,'value':y,'fit_N5_9':p,'relative_residual_percent':rel,'in_fit_window':n<=9})
            ax.set_xscale('log');ax.set_yscale('log');lo.set_xscale('log')
            for a in [ax,lo]:
                a.set_xlim(4.7,11.5);a.set_xticks([5,6,7,8,9,11],['5','6','7','8','9','11']);a.xaxis.set_minor_formatter(NullFormatter())
            ax.set_title(fr'$g=0.900$, $\Delta_\phi^{{\rm eff}}={f["Delta_effective"]:.6f}$')
            if obs=='m2_component':
                ax.set_yticks([.8,1.,1.2,1.4]);ax.set_ylim(.78,1.42)
            else:
                ax.set_yticks([.9,1.,1.1]);ax.set_ylim(.87,1.18)
            ax.set_ylabel(METHOD[obs][2]);ax.yaxis.set_major_formatter(ScalarFormatter());ax.yaxis.set_minor_formatter(NullFormatter())
            lo.axhline(0,color='.65',lw=.7);lo.set_xlabel(r'$N_{\rm orb}$');lo.set_ylabel('Residual (%)')
        size_legend(axes[0,0],[5,6,7,8,9,11],loc='upper right')
        emit(fig,'FSS_g090_fit_and_residuals',export_figure,provenance)
        write(OUT/'FSS_g090_diagnostic_data.csv',diagnostic)

        fig,axes=plt.subplots(1,2,figsize=(178/25.4,72/25.4))
        fig.subplots_adjust(left=.085,right=.985,bottom=.24,top=.86,wspace=.32)
        controls.sort(key=lambda r:r['N'])
        for ax,obs,label in zip(axes,METHOD,[r'$\langle m_i^2\rangle$',r'$A_\phi$']):
            ax.plot([r['N'] for r in controls],[r[obs] for r in controls],color='#AAAAAA',lw=.7,zorder=0)
            for r in controls:point(ax,r['N'],r[obs],r['N'])
            ax.set_xlabel(r'$N_{\rm orb}$');ax.set_ylabel(label);ax.set_xticks(range(5,13));ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        axes[0].set_title('(a) Along actual $g_*(N)$');axes[1].set_title('(b) Along actual $g_*(N)$')
        fig.text(.085,.045,'Each size uses a different tuned coupling. These curves are not fixed-g FSS fits.',fontsize=7)
        emit(fig,'gstar_path_observables_not_fixed_g_FSS',export_figure,provenance)
    qa={'source_sha256':sha(SOURCE),'points':40,'primary_FSS_points':20,'primary_fixed_g':COMMON,'primary_sizes':list(range(5,10)),
        'main_FSS_fits':8,'all_window_fits':len(fits),'two_size_diagnostic_fits':len(pairs),
        'gstar_points':8,'gstar_points_used_as_one_fixed_g_sequence':False,
        'SO5_sum_rule':'5 times one component, assumes singlet isotropy; not five explicit measurements',
        'phi_fraction_range':[min(r['phi_fraction_A2_over_m2'] for r in rows),max(r['phi_fraction_A2_over_m2'] for r in rows)],
        'statistical_errorbars':False,'window_sensitivity_not_sigma':True,'new_cluster_jobs':0,'new_eigensolves':0,
        'python_plotting_only':True,'scienceplots_version':importlib.metadata.version('SciencePlots'),
        'visual_review':'pending','output_sha256':{p.name:sha(p) for p in OUT.iterdir() if p.suffix in ['.pdf','.svg','.png','.csv']}}
    (OUT/'QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({'points':len(rows),'fits':len(fits),'ranges':ranges},indent=2))

if __name__=='__main__':main()

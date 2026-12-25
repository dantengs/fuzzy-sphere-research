"""Reanalyse published three-decimal SO(5) spectrum table values.

N5 comes from Table II of arXiv:2306.16435v1 (2023-06-28, PDF page8).
N6--10 come from Table II of v2 (2023-11-27, PDF page9).
The selected rows agree at the common sizes N6--9. These are published table
values, not a full-precision raw dataset. T is the internal SO(5) tensor.
Requires Python, NumPy, SciPy and Matplotlib.
"""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import minimize_scalar,linprog
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT=Path(__file__).resolve().parent
N=np.arange(5.,11.)
PAPER={'v':np.array([.593,.586,.583,.583,.584,.585]),
       'S':np.array([2.998,2.937,2.894,2.865,2.845,2.831]),
       'T':np.array([1.482,1.463,1.455,1.452,1.454,1.458])}
REFERENCE={'v':np.array([.5932029960819807,.5863970441957015,.5834175116395576,.5827767708182602,.5835534851011519,.5852195871959974]),
           'S':np.array([2.997724109709216,2.936458656366019,2.894458871819606,2.865410693432356,2.845236196220189,2.831338018927524]),
           'T':np.array([1.4818168609510292,1.4631620720196197,1.4545601384703108,1.452202416037559,1.453695847190896,1.4576554404704103])}
V_OVER_U=[.8644,.8617,.8717,.8904,.9150,.9437]
ROUNDING=.0005

def design(n,p):
    x=8/np.asarray(n);l=np.log(x)
    if abs(p)<1e-7:h=x-1-l
    elif abs(p-1)<1e-7:h=x*l-x+1
    else:h=(np.expm1(p*l)-p*(x-1))/(p*(p-1))
    return np.column_stack([np.ones(len(n)),x,h])

def profile(n,y,p):
    X=design(n,p);s=np.linalg.norm(X,axis=0)
    beta=np.linalg.lstsq(X/s,y,rcond=None)[0]/s
    r=X@beta-y
    return float(r@r),beta

def fit(n,y):
    grid=np.linspace(-30,30,12001)
    scores=np.array([profile(n,y,p)[0] for p in grid]);j=int(np.argmin(scores))
    if j<2 or j>=len(grid)-2:raise RuntimeError('Expand exponent profile domain')
    opt=minimize_scalar(lambda p:profile(n,y,p)[0],bounds=(grid[j-2],grid[j+2]),method='bounded',options={'xatol':1e-12})
    p=float(opt.x);sse,beta=profile(n,y,p)
    if abs(p)<1e-7 or abs(p-1)<1e-7:raise RuntimeError('Degenerate limiting basis')
    a=float(beta[0]+beta[2]/p);b=float(8*(beta[1]-beta[2]/(p-1)));c=float(8**p*beta[2]/(p*(p-1)))
    assert np.max(np.abs(a+b/n+c/n**p-design(n,p)@beta))<2e-11
    return dict(a=a,b=b,c=c,p=p,stable_beta=beta,RMSE=float(np.sqrt(sse/len(n))),
                residual_dof=len(n)-4,max_residual=float(np.max(np.abs(design(n,p)@beta-y))))

FITS={name:[dict(start=start,end=10,**fit(N[N>=start],y[N>=start])) for start in [5,6,7]] for name,y in PAPER.items()}
REF_FITS={name:[dict(start=start,end=10,**fit(N[N>=start],y[N>=start])) for start in [5,6]] for name,y in REFERENCE.items()}
ROUNDING_FEASIBILITY={}
for name,y in PAPER.items():
    rows=[]
    for p in [-5,-3,-2,-1,-.5,.01,.1,.5,.9,1.01,1.5,2,3,5,10,20]:
        X=np.column_stack([np.ones(len(N)),8/N,(8/N)**p]);s=np.linalg.norm(X,axis=0);A=X/s
        sol=linprog(np.zeros(3),A_ub=np.vstack([A,-A]),b_ub=np.r_[y+ROUNDING,-y+ROUNDING],
                    bounds=[(None,None)]*3,method='highs')
        if sol.success:
            b=sol.x/s;pred=X@b
            assert np.max(np.abs(pred-y))<=ROUNDING+1e-7
            rows.append(dict(p=p,max_deviation_from_printed_value=float(np.max(np.abs(pred-y))),
                             a=float(b[0]),b=float(8*b[1]),c=float(8**p*b[2])))
    ROUNDING_FEASIBILITY[name]=rows

plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
                     'font.size':8,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':7.5,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,
                     'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,
                     'savefig.facecolor':'white','figure.facecolor':'white','axes.facecolor':'white'})
colors=['#0072B2','#D55E00','#777777'];markers=['o','s','^']
fig=plt.figure(figsize=(7.2,5.15))
gs=fig.add_gridspec(2,3,height_ratios=[3.1,1.3],hspace=.13,wspace=.48,
                    left=.09,right=.985,bottom=.20,top=.78)
for col,(name,y) in enumerate(PAPER.items()):
    ax=fig.add_subplot(gs[0,col]);res=fig.add_subplot(gs[1,col],sharex=ax)
    for row,color,marker in zip(FITS[name],colors,markers):
        start=row['start'];p=row['p'];beta=row['stable_beta']
        xx=np.linspace(start,10,350)
        style='-' if row['residual_dof']>0 else (0,(2,2))
        ax.plot(xx,design(xx,p)@beta,color=color,lw=1.4 if row['residual_dof']>0 else 1.0,ls=style,zorder=2)
        mask=N>=start
        res.plot(N[mask],1e4*(y[mask]-design(N[mask],p)@beta),color=color,lw=.9,ls=style,
                 marker=marker,ms=3.4,markerfacecolor='white',markeredgewidth=.9,zorder=3)
    ax.errorbar(N,y,yerr=ROUNDING,fmt='o',ms=4,mfc='white',mec='black',mew=.9,
                ecolor='#9A9A9A',elinewidth=.8,capsize=2,zorder=5)
    ax.scatter(N,REFERENCE[name],marker='x',s=24,color='#666666',linewidths=.9,zorder=6)
    ax.set_title({'v':r'$v$ (vector)','S':r'$S$ (singlet)','T':r'$T$ (internal tensor)'}[name],fontsize=9,pad=10)
    ax.set_ylabel(r'$\Delta_'+name+'$');ax.set_xlim(4.75,10.25);ax.set_xticks(N.astype(int))
    ax.tick_params(labelbottom=False);ax.grid(axis='y',color='#E8E8E8',lw=.45)
    res.axhspan(-5,5,color='#EEEEEE',zorder=0)
    res.axhline(0,color='#777777',lw=.7,zorder=1);res.set_ylim(-6.8,6.8)
    res.set_yticks([-5,0,5]);res.set_xlabel(r'$N$');res.set_ylabel(r'Residual $(\times10^{-4})$',fontsize=7.5)
    ax.text(-.26,1.12,chr(97+col),transform=ax.transAxes,fontweight='bold',fontsize=10,va='top')
    res.text(.025,.95,chr(100+col),transform=res.transAxes,fontweight='bold',fontsize=9,va='top',
             bbox={'facecolor':'white','edgecolor':'none','pad':1},zorder=6)
handles=[Line2D([],[],marker='o',ms=4,mfc='white',mec='black',ls='none',label='Published table'),
         Line2D([],[],marker='x',ms=4,color='#666666',ls='none',label='Our spectrum (same sizes)'),
         Line2D([],[],color=colors[0],lw=1.4,label='Fit N5–10 (2 dof)'),
         Line2D([],[],color=colors[1],lw=1.4,label='Fit N6–10 (1 dof)'),
         Line2D([],[],color=colors[2],lw=1,ls=(0,(2,2)),label='N7–10 interpolation (0 dof)')]
fig.suptitle(r'Published 2023 spectrum: $\Delta_O=a+b/N+c/N^p$ (all four free)',fontsize=10,y=.98)
fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.54,.93),ncol=2,
           fontsize=7.5,handlelength=2.2,columnspacing=1.7,labelspacing=.6)
fig.text(.09,.110,'Sources: arXiv:2306.16435v1 Table II (N5), v2 Table II (N6–10).',fontsize=7.1,color='#444444')
fig.text(.09,.074,'Bars / grey band: ±0.0005 printing precision, not statistical uncertainty.',fontsize=7.1,color='#444444')
fig.text(.09,.038,'Residual = published value − fit. N8–10 has too few points for four free parameters.',fontsize=7.1,color='#444444')
fig.canvas.draw();renderer=fig.canvas.get_renderer();width,height=fig.canvas.get_width_height()
bad=[]
for text in fig.findobj(matplotlib.text.Text):
    if not text.get_visible() or not text.get_text():continue
    b=text.get_window_extent(renderer)
    if b.x0<-2 or b.y0<-2 or b.x1>width+2 or b.y1>height+2:bad.append(text.get_text())
if bad:raise RuntimeError('Text outside canvas: '+repr(bad))
stem=OUT/'Paper2023_v_S_T_N5_N10_reanalysis'
for ext in ['pdf','svg']:fig.savefig(stem.with_suffix('.'+ext),bbox_inches='tight')
fig.savefig(stem.with_suffix('.png'),dpi=450,bbox_inches='tight');plt.close(fig)

serial=lambda rows:[{k:v for k,v in r.items() if k!='stable_beta'} for r in rows]
payload=dict(source_urls=['https://arxiv.org/pdf/2306.16435v1','https://arxiv.org/pdf/2306.16435v2'],
             source_policy='N5 from v1 TableII p8; N6-10 from v2 TableII p9. Selected N6-9 overlaps match printed values.',
             data_kind='published three-decimal table values, not full-precision original raw data',
             N=N.astype(int).tolist(),V_over_U=V_OVER_U,data={k:v.tolist() for k,v in PAPER.items()},
             fits={k:serial(v) for k,v in FITS.items()},
             reference_data={k:v.tolist() for k,v in REFERENCE.items()},
             reference_fits_same_N={k:serial(v) for k,v in REF_FITS.items()},
             reference_scope='our recalculated spectrum truncated to same N5-10, not treated as paper data; reported tuning parameters differ slightly',
             rounding_feasible_exponent_examples=ROUNDING_FEASIBILITY,
             rounding_feasibility_definition='there exist linear coefficients whose predictions all lie within ±0.0005 of the printed values; no probability interpretation',
             window_dof={'N5-10':2,'N6-10':1,'N7-10':0,'N8-10':'underdetermined'},
             conclusion='Rounded paper values do not establish stable four-parameter extrapolation or a unique correction exponent.',
             QA=dict(all_text_inside_canvas=True,editable_vector_text=True,rounding_intervals_identified=True))
(OUT/'Paper2023_v_S_T_N5_N10_reanalysis_data.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'figure':str(stem),'fits':{k:[{q:r[q] for q in ['start','a','b','c','p','RMSE','residual_dof']} for r in rows] for k,rows in FITS.items()}},ensure_ascii=False,indent=2))

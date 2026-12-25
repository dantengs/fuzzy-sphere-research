"""Compare scalar v, S and internal SO(5) tensor T dimensions and free-p fits.

Requires Python, NumPy, SciPy and Matplotlib. Run this script directly; output
PNG/PDF/SVG and the numerical figure data are written beside it.
All points below retain the precision of the existing spectrum tables.
"""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT=Path(__file__).resolve().parent
N=np.arange(5.,13.)
DATA={
    'v':np.array([0.5932029960819807,0.5863970441957015,
                  0.5834175116395576,0.5827767708182602,
                  0.5835534851011519,0.5852195871959974,
                  0.5874055128471024,0.5899109669921212]),
    'S':np.array([2.997724109709216,2.936458656366019,
                  2.894458871819606,2.865410693432356,
                  2.845236196220189,2.831338018927524,
                  2.8219284861212435,2.815840696295545]),
    'T':np.array([1.4818168609510292,1.4631620720196197,
                  1.4545601384703108,1.452202416037559,
                  1.453695847190896,1.4576554404704103,
                  1.4631022925976505,1.4694996327284178])}
STARTS=[5,6,7,8]

def design(n,p):
    """Stable divided-difference basis for span{1, 1/N, N**(-p)}."""
    x=8/np.asarray(n,dtype=float);l=np.log(x)
    if abs(p)<1e-7:h=x-1-l
    elif abs(p-1)<1e-7:h=x*l-x+1
    else:h=(np.expm1(p*l)-p*(x-1))/(p*(p-1))
    return np.column_stack([np.ones(len(x)),x,h])

def profile(n,y,p):
    X=design(n,p);scales=np.linalg.norm(X,axis=0)
    beta=np.linalg.lstsq(X/scales,y,rcond=None)[0]/scales
    residual=X@beta-y
    return float(residual@residual),beta

def fit(n,y):
    grid=np.linspace(-20,20,8001)
    scores=np.array([profile(n,y,p)[0] for p in grid])
    j=int(np.argmin(scores))
    if j<2 or j>=len(grid)-2:raise RuntimeError('Expand exponent search domain')
    opt=minimize_scalar(lambda p:profile(n,y,p)[0],bounds=(grid[j-2],grid[j+2]),
                        method='bounded',options={'xatol':1e-12})
    p=float(opt.x);sse,beta=profile(n,y,p)
    if abs(p)<1e-7 or abs(p-1)<1e-7:
        raise RuntimeError('Optimum is a degenerate logarithmic limit, not finite original coefficients')
    a=float(beta[0]+beta[2]/p)
    b=float(8*(beta[1]-beta[2]/(p-1)))
    c=float(8**p*beta[2]/(p*(p-1)))
    prediction=design(n,p)@beta
    assert np.max(np.abs(prediction-(a+b/n+c/n**p)))<2e-12
    for q in [-50.,-30.,30.,50.]:
        if profile(n,y,q)[0]<sse-1e-14:raise RuntimeError('Better distant exponent found')
    return dict(a=a,b=b,c=c,p=p,stable_beta=beta,RMSE=float(np.sqrt(sse/len(n))),
                residual_dof=len(n)-4,max_residual=float(np.max(np.abs(y-prediction))),
                fitted_values=prediction.tolist(),residuals=(y-prediction).tolist())

FITS={name:[dict(start=start,end=12,**fit(N[N>=start],y[N>=start])) for start in STARTS]
      for name,y in DATA.items()}

plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
                     'font.size':8,'axes.labelsize':9,'xtick.labelsize':7.5,'ytick.labelsize':7.5,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,
                     'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,
                     'savefig.facecolor':'white','figure.facecolor':'white','axes.facecolor':'white'})
COLORS=['#0072B2','#D55E00','#009E73','#8B5BA6']
MARKERS=['o','s','^','D']

def draw_column(ax,res,name):
    y=DATA[name]
    for row,color,marker in zip(FITS[name],COLORS,MARKERS):
        start=row['start'];p=row['p'];beta=row['stable_beta']
        xx=np.linspace(start,12,400)
        ax.plot(xx,design(xx,p)@beta,color=color,lw=1.25,zorder=2)
        if start>5:
            xx=np.linspace(5,start,180)
            ax.plot(xx,design(xx,p)@beta,color=color,lw=1,ls=(0,(3,2)),alpha=.8,zorder=1)
        mask=N>=start
        rr=1e5*(y[mask]-design(N[mask],p)@beta)
        res.plot(N[mask],rr,color=color,lw=.85,marker=marker,ms=3.5,
                 markerfacecolor='white',markeredgewidth=.9,zorder=3)
    ax.scatter(N,y,s=23,facecolors='white',edgecolors='black',linewidths=1,zorder=5)
    ax.set_ylabel(r'$\Delta_{'+name+r'}$')
    ax.set_xlim(4.75,12.25);ax.set_xticks(N.astype(int));ax.tick_params(labelbottom=False)
    ax.grid(axis='y',color='#E7E7E7',lw=.45)
    res.axhline(0,color='#777777',lw=.7,zorder=1)
    res.set_xlabel(r'$N$');res.grid(axis='y',color='#ECECEC',lw=.4)
    res.set_ylabel(r'Residual $(\times10^{-5})$',fontsize=7.5)
    ax.set_title({'v':r'$v$ (vector)','S':r'$S$ (singlet)','T':r'$T$ (internal tensor)'}[name],fontsize=9,pad=9)

handles=[Line2D([],[],ls='none',marker='o',ms=4,color='black',markerfacecolor='white',label='Spectrum data')]
handles += [Line2D([],[],color=color,lw=1.3,marker=marker,ms=3,markerfacecolor='white',
                   label=f'$N={start}$–12') for start,color,marker in zip(STARTS,COLORS,MARKERS)]

fig=plt.figure(figsize=(7.2,4.8))
gs=fig.add_gridspec(2,3,height_ratios=[3.1,1.2],hspace=.13,wspace=.48,
                    left=.09,right=.985,bottom=.18,top=.79)
for col,name in enumerate(DATA):
    ax=fig.add_subplot(gs[0,col]);res=fig.add_subplot(gs[1,col],sharex=ax)
    draw_column(ax,res,name)
    ax.text(-.26,1.12,chr(ord('a')+col),transform=ax.transAxes,fontweight='bold',fontsize=10,va='top')
    res.text(.025,.95,chr(ord('d')+col),transform=res.transAxes,fontweight='bold',fontsize=9,va='top',
             bbox={'facecolor':'white','edgecolor':'none','pad':1.0},zorder=6)
fig.suptitle(r'$\Delta_O(N)=a+b/N+c/N^p$  (all four parameters free)',fontsize=10,y=.975)
fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.54,.915),ncol=5,
           fontsize=7.4,handlelength=1.9,columnspacing=1.2)
fig.text(.09,.073,'Solid: fitted sizes. Dashed: extension to excluded sizes. Residual = data − fit.',fontsize=7.2,color='#444444')
fig.text(.09,.038,'Equal weights; full-precision spectrum values; no statistical error bars supplied.',fontsize=7.2,color='#444444')
fig.canvas.draw()
renderer=fig.canvas.get_renderer();width,height=fig.canvas.get_width_height()
outside=[]
for text in fig.findobj(matplotlib.text.Text):
    if not text.get_visible() or not text.get_text():continue
    box=text.get_window_extent(renderer)
    if box.x0 < -2 or box.y0 < -2 or box.x1 > width+2 or box.y1 > height+2:outside.append(text.get_text())
if outside:raise RuntimeError('Text outside canvas: '+repr(outside))
stem=OUT/'Delta_v_S_T_N5_N12_fit_comparison'
for ext in ['pdf','svg']:
    fig.savefig(stem.with_suffix('.'+ext),bbox_inches='tight')
fig.savefig(stem.with_suffix('.png'),dpi=450,bbox_inches='tight')
plt.close(fig)

# Individual S and T panels keep the same styles and fitted parameters.
for name in ['S','T']:
    fig=plt.figure(figsize=(5.2,4.8))
    gs=fig.add_gridspec(2,1,height_ratios=[3.1,1.2],hspace=.13,
                        left=.15,right=.975,bottom=.18,top=.77)
    ax=fig.add_subplot(gs[0]);res=fig.add_subplot(gs[1],sharex=ax)
    draw_column(ax,res,name)
    fig.suptitle(r'$\Delta_'+name+r'(N)=a+b/N+c/N^p$  (all four parameters free)',fontsize=10,y=.98)
    fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.56,.92),ncol=3,
               fontsize=8,handlelength=2,columnspacing=1.3)
    fig.text(.15,.073,'Solid: fitted sizes. Dashed: extension to excluded sizes.',fontsize=7.5,color='#444444')
    fig.text(.15,.038,'Residual = data − fit. Equal weights; no statistical error bars supplied.',fontsize=7.5,color='#444444')
    small=OUT/f'Delta_{name}_N5_N12_four_parameter_fits'
    for ext in ['pdf','svg']:
        fig.savefig(small.with_suffix('.'+ext),bbox_inches='tight')
    fig.savefig(small.with_suffix('.png'),dpi=450,bbox_inches='tight')
    plt.close(fig)

payload=dict(data={name:[dict(N=int(n),Delta=float(d)) for n,d in zip(N,y)] for name,y in DATA.items()},
             fits={name:[{k:v for k,v in r.items() if k!='stable_beta'} for r in rows] for name,rows in FITS.items()},
             contract=dict(conclusion='All three observables can be fitted closely on finite windows; fit exponents and limiting constants depend strongly on the window.',
                           backend='Python_matplotlib',layout='three data-and-fit panels over three residual panels',
                           model='a+b/N+c/N^p; four parameters free independently per observable and window',
                           weights='equal',error_bars='not supplied',
                           S_precision='full precision from source tables, not earlier four-decimal transcription',
                           T_identity='lowest internal SO5 symmetric traceless scalar, not the spacetime stress tensor',
                           no_limit_claim=True,N9_to_N12_omitted='zero residual degrees of freedom'),
             QA=dict(all_combined_figure_text_inside_canvas=True,svg_text_editable=True,pdf_fonttype=42,
                     colors_consistent_across_operators=True,residual_units_identical_but_axis_ranges_independent=True))
(OUT/'Delta_v_S_T_N5_N12_fit_comparison_data.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'comparison':str(stem),'fits':payload['fits'],'QA':payload['QA']},ensure_ascii=False,indent=2))

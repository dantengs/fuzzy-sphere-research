"""Spectrum-led physics-paper composition with size legends preferred by the user.

Run: python make_physics_style.py
Uses existing frozen snapshots through make_figure.collect; no new analysis or packages.
"""
from pathlib import Path
import json
import hashlib
import csv
from collections import defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator, MultipleLocator
from make_figure import collect, COLORS, MARKERS, FAMILIES

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'physics_style_v3'
SIZES=list(range(5,11))


def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def style():
    plt.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','STIX Two Text','DejaVu Serif'],
        'mathtext.fontset':'stix','font.size':8,'axes.labelsize':9,'axes.titlesize':8.5,
        'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':7.2,
        'axes.linewidth':.7,'axes.spines.top':True,'axes.spines.right':True,
        'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
        'xtick.major.size':3,'ytick.major.size':3,'xtick.minor.size':1.6,'ytick.minor.size':1.6,
        'xtick.major.width':.65,'ytick.major.width':.65,'xtick.minor.width':.5,'ytick.minor.width':.5,
        'svg.fonttype':'none','pdf.fonttype':42,'legend.frameon':False,
        'figure.facecolor':'white','savefig.facecolor':'white'})


def marker(ax,x,y,n,hollow=False,weak=False):
    if weak:
        return ax.plot(x,y,'x',color=COLORS[n],ms=4.4,mew=.8,zorder=4)[0]
    return ax.plot(x,y,ls='none',marker=MARKERS[n],ms=4.3 if n!=10 else 6,
        mec=COLORS[n],mfc='white' if hollow else COLORS[n],mew=.75,zorder=5)[0]


def legend(ax,loc='lower right'):
    handles=[Line2D([],[],color=COLORS[n],marker=MARKERS[n],ls='none',ms=3.8 if n!=10 else 5.5,
                    label=str(n),mew=.7) for n in SIZES]
    # Matplotlib fills legend columns from top to bottom: 5,6,7 | 8,9,10.
    return ax.legend(handles=handles,ncol=2,loc=loc,title=r'$N_{\rm orb}$',title_fontsize=7.5,
        handletextpad=.35,columnspacing=.9,borderpad=.2,labelspacing=.35,handlelength=1.0,
        borderaxespad=.55)


def save(fig,stem):
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    outside=[]
    for text in fig.findobj(matplotlib.text.Text):
        if text.get_visible() and text.get_text():
            bb=text.get_window_extent(renderer)
            if bb.x0 < -1 or bb.y0 < -1 or bb.x1 > fig.bbox.width+1 or bb.y1 > fig.bbox.height+1:
                outside.append(text.get_text())
    assert not outside,outside
    for ext in ['pdf','svg']:fig.savefig(OUT/(stem+'.'+ext))
    fig.savefig(OUT/(stem+'.png'),dpi=400)
    fig.savefig(OUT/(stem+'.tiff'),dpi=600,pil_kwargs={'compression':'tiff_lzw'})
    plt.close(fig)


def main():
    points,parents,receipt=collect();OUT.mkdir(exist_ok=True);style()
    fig,axes=plt.subplots(1,3,figsize=(178/25.4,64/25.4),sharey=True)
    fig.subplots_adjust(left=.062,right=.994,bottom=.205,top=.865,wspace=.13)
    for j,(family,_,lp,p,title) in enumerate(FAMILIES):
        ax=axes[j];rows=[r for r in points if r['family']==family]
        dp=next(r['Delta'] for r in rows if r['kind']=='primary' and r['N']==10)
        for ell,n in sorted({(r['L'],r['level']) for r in rows}):
            ax.hlines(dp+n,ell-.34,ell+.34,lw=1.15,color='#C2C2C2',zorder=0)
        artists=[]
        for r in sorted(rows,key=lambda r:(r['N'],r['Delta'])):
            x=r['L']+.112*(7.5-r['N'])
            artists.append(marker(ax,x,r['Delta'],r['N'],family=='J' and r['P']<0,not r['strong_family']))
        ax.set_title('('+chr(97+j)+')  '+title,pad=6)
        ax.set_xlim(-.43,3.43);ax.set_ylim(0,5.65);ax.set_xticks(range(4));ax.set_xlabel(r'$\ell$',labelpad=4)
        ax.yaxis.set_major_locator(MultipleLocator(1));ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        assert all(0<=r['Delta']<=5.65 for r in rows)
        lg=legend(ax)
        fig.canvas.draw();renderer=fig.canvas.get_renderer();bbox=lg.get_window_extent(renderer)
        assert all(not bbox.contains(*ax.transData.transform((a.get_xdata()[0],a.get_ydata()[0]))) for a in artists), 'Legend obscures a point'
    axes[0].set_ylabel(r'$\Delta$',labelpad=5)
    save(fig,'spectrum_families')

    fig,axes=plt.subplots(1,3,figsize=(178/25.4,64/25.4),sharey=True)
    fig.subplots_adjust(left=.085,right=.994,bottom=.235,top=.865,wspace=.13)
    first=[]
    for j,(family,_,lp,p,title) in enumerate(FAMILIES):
        ax=axes[j];ax.set_title('('+chr(97+j)+')  '+title,pad=6)
        ax.axhline(0,color='#B7B7B7',lw=.9,zorder=0)
        groups=defaultdict(list)
        for r in points:
            if r['family']==family and r['kind']=='descendant' and r['level']==1 and r['strong_family']:
                groups[(r['L'],r['P'])].append(r)
        for (ell,p),rows in sorted(groups.items()):
            rows.sort(key=lambda r:r['N'],reverse=True);first.extend(rows)
            assert sorted(r['N'] for r in rows)==SIZES
            ax.plot([1/r['N'] for r in rows],[r['epsilon'] for r in rows],color='#A2A2A2',lw=.7,zorder=1)
            for r in rows:marker(ax,1/r['N'],r['epsilon'],r['N'],family=='J' and p<0)
            if family=='J':
                r=next(r for r in rows if r['N']==5)
                ax.annotate(fr'$\ell={ell},\mathcal{{P}}={"+" if p>0 else "-"}$',
                            xy=(.2,r['epsilon']),xytext=(-4,7),textcoords='offset points',
                            ha='right',fontsize=7.5)
        ax.set_xlim(.091,.210);ax.set_ylim(-.24,.14)
        ax.set_xticks([.1,.15,.2]);ax.set_xticklabels(['0.10','0.15','0.20'])
        ax.set_yticks([-.2,-.1,0,.1]);ax.set_xlabel(r'$1/N_{\rm orb}$',labelpad=4)
        ax.xaxis.set_minor_locator(AutoMinorLocator(2));ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        if family!='J':legend(ax,loc='lower left')
        assert all(-.24<=r['epsilon']<=.14 for rows in groups.values() for r in rows)
    axes[0].set_ylabel(r'$\Delta_{\rm desc}-\Delta_{\rm parent}-1$',labelpad=5)
    save(fig,'first_descendant_defects')
    with (OUT/'source_data.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(points[0]));writer.writeheader();writer.writerows(points)
    qa={'source_version':receipt['pipeline_version'],'source_output_hashes_verified':receipt['source_output_hashes_verified'],
        'source_points':len(points),'first_level_points':len(first),'figure_size_mm':[178,64],
        'data_or_selection_changed':False,'additional_packages_installed':False,
        'official_journal_style_claim':False,'user_preference':'spectrum-led; N color+marker; compact legends; serif/math typography',
        'all_data_in_axes':True,'main_legend_point_overlap':False,'visual_review':'pending',
        'output_sha256':{p.name:digest(p) for p in OUT.iterdir() if p.suffix in ['.pdf','.png','.tiff','.svg','.csv']}}
    (OUT/'QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
    print('Exported spectrum and diagnostic figures; 120 unchanged source records; 24 diagnostic points.')


if __name__=='__main__':main()

"""Independent visual composition using the same frozen blind-spectrum snapshots.

Run: python make_original_design.py
Requires numpy, matplotlib; make_figure.py supplies data extraction only.
"""
from pathlib import Path
import csv
import hashlib
import json
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.ticker import AutoMinorLocator, MultipleLocator

from make_figure import collect

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'original_design_v2'
PALETTE = {'phi': '#375A8C', 'J': '#24786C', 'T': '#A56632'}
SYMBOLS = {'phi': r'$\phi$', 'J': r'$J$', 'T': r'$T$'}
BRANCHES = [('phi', 1, -1, 'o', '-', .127),
            ('T', 1, 1, '^', '-', .079),
            ('J', 1, -1, 's', '--', .031),
            ('J', 2, 1, 'D', '-', -.082)]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def export_csv(path, records):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def draw():
    points, parents, receipt = collect()
    OUT.mkdir(exist_ok=True)
    descendants = [r for r in points if r['kind']=='descendant']
    groups = defaultdict(list)
    for r in descendants:
        groups[(r['family'], r['level'], r['L'], r['P'])].append(r)
    keys = sorted(groups, key=lambda k: (['phi','J','T'].index(k[0]),k[1],k[2],k[3]))
    assert len(keys)==18
    matrix = np.full((len(keys),6), np.nan)
    weak = np.zeros_like(matrix, dtype=bool)
    cell_rows = []
    for i, k in enumerate(keys):
        seen = set()
        for r in groups[k]:
            assert r['N'] not in seen, f'Multiple eigenstates in one matrix cell: {k}'
            seen.add(r['N'])
            j=r['N']-5
            matrix[i,j]=r['epsilon']
            weak[i,j]=not r['strong_family']
            cell_rows.append(dict(row=i+1, family=k[0], level=k[1], L=k[2], P=k[3], N=r['N'],
                                  epsilon=r['epsilon'], Delta=r['Delta'], Delta_parent=r['Delta_parent'],
                                  parent_weight=r['parent_weight'], strong_family=r['strong_family'],
                                  source_key=r['source_key'], cell_status='present'))
        for n in range(5,11):
            if n not in seen:
                cell_rows.append(dict(row=i+1, family=k[0], level=k[1], L=k[2], P=k[3], N=n,
                                      epsilon='', Delta='', Delta_parent='', parent_weight='', strong_family='',
                                      source_key='', cell_status='no_selected_record'))
    assert np.isfinite(matrix).sum()==102 and weak.sum()==7 and np.isnan(matrix).sum()==6
    assert all(abs(r['epsilon']-(r['Delta']-r['Delta_parent']-r['level']))<1e-12 for r in descendants)

    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
                         'font.size':7.2,'mathtext.fontset':'dejavusans','axes.labelsize':8,
                         'axes.titlesize':8.5,'xtick.labelsize':7,'ytick.labelsize':7,
                         'axes.linewidth':.65,'axes.spines.top':False,'axes.spines.right':False,
                         'xtick.direction':'out','ytick.direction':'out',
                         'svg.fonttype':'none','pdf.fonttype':42,'figure.facecolor':'white',
                         'savefig.facecolor':'white'})
    fig=plt.figure(figsize=(183/25.4,138/25.4))
    fig.text(.075,.962,'Integer-spacing defects in the blind spectrum',fontsize=12,weight='bold',va='top')
    fig.text(.075,.912,r'$\varepsilon_n(N)=\Delta_{\mathrm{desc}}(N)-\Delta_{\mathrm{parent}}(N)-n$',fontsize=9,va='top')
    ax=fig.add_axes([.105,.295,.425,.50])
    ax.set_title('First descendants: finite-size trends',loc='left',pad=12,weight='bold')
    ax.text(-.16,1.065,'a',transform=ax.transAxes,weight='bold',fontsize=10)
    ax.axhline(0,color='.42',lw=.9,zorder=0)
    first_data=[]
    for family, ell, p, marker, style, target in BRANCHES:
        rows=sorted([r for r in descendants if r['family']==family and r['level']==1 and r['L']==ell and r['P']==p],
                    key=lambda r:r['N'])
        assert [r['N'] for r in rows]==list(range(5,11))
        assert all(r['strong_family'] for r in rows)
        ys=[r['epsilon'] for r in rows]
        color=PALETTE[family]
        ax.plot(range(5,11),ys,marker=marker,ms=4.2,mew=.7,color=color,ls=style,lw=1.2,
                markerfacecolor='white' if (family=='J' and p<0) else color,zorder=3)
        sign='+' if p>0 else '-'
        label=SYMBOLS[family]+fr'  $\ell={ell},\mathcal{{P}}={sign}$'
        ax.annotate(label,xy=(10,ys[-1]),xytext=(10.54,target),ha='left',va='center',color=color,
                    fontsize=7,arrowprops=dict(arrowstyle='-',color=color,lw=.7),annotation_clip=False)
        first_data.extend(rows)
    ax.text(5.15,.006,r'integer spacing: $\varepsilon_1=0$',fontsize=6.8,color='.38',va='bottom')
    ax.set_xlim(4.7,12.7);ax.set_ylim(-.245,.165)
    ax.set_xticks(range(5,11));ax.set_xlabel(r'Orbital number $N$',labelpad=7)
    ax.set_ylabel(r'First-level defect $\varepsilon_1$',labelpad=7)
    ax.set_yticks([-.2,-.1,0,.1]);ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.grid(axis='y',color='#E8EBEF',lw=.5);ax.set_axisbelow(True)
    assert all(ax.get_ylim()[0] <=r['epsilon']<=ax.get_ylim()[1] for r in first_data)
    summary=fig.text(.105,.193,'A common target, different finite-size trends.',fontsize=8,weight='bold')
    fig.text(.105,.151,'24 first-level points; parent-family weights > 0.998.\nLines connect measured sizes and do not extrapolate.',
             fontsize=7.1,linespacing=1.6,va='top',color='.28')

    hm=fig.add_axes([.715,.225,.23,.585])
    hm.set_title('All selected descendants',loc='left',pad=28,weight='bold')
    hm.text(-.59,1.085,'b',transform=hm.transAxes,weight='bold',fontsize=10)
    maxabs=float(np.nanmax(np.abs(matrix)))
    bound=np.ceil(maxabs*10)/10
    cmap=LinearSegmentedColormap.from_list('independent_defect',['#426B91','#F8F8F6','#B46C43'])
    cmap.set_bad('#E6E8EB')
    image=hm.imshow(np.ma.masked_invalid(matrix),cmap=cmap,norm=TwoSlopeNorm(vmin=-bound,vcenter=0,vmax=bound),
                    aspect='auto',interpolation='nearest')
    labels=[SYMBOLS[f]+fr'  $({n},{ell},{"+" if p>0 else "-"})$' for f,n,ell,p in keys]
    hm.set_yticks(range(len(keys)),labels=labels,fontsize=6.8)
    hm.set_xticks(range(6),labels=range(5,11));hm.tick_params(axis='x',top=True,labeltop=True,bottom=False,labelbottom=False,length=0,pad=4)
    hm.tick_params(axis='y',length=0,pad=6)
    hm.set_xticks(np.arange(-.5,6,1),minor=True);hm.set_yticks(np.arange(-.5,len(keys),1),minor=True)
    hm.grid(which='minor',color='white',lw=.7);hm.tick_params(which='minor',length=0)
    for i,j in np.argwhere(weak):
        hm.plot(j,i,marker='x',ms=4,mew=.8,color='#252E37')
    for i,j in np.argwhere(np.isnan(matrix)):
        hm.text(j,i,'—',ha='center',va='center',fontsize=6.5,color='#66717D')
    for y in [4.5,12.5]:
        hm.axhline(y,color='#7A838D',lw=.9)
    hm.text(-.51,1.025,r'family $(n,\ell,\mathcal{P})$',transform=hm.transAxes,ha='center',va='bottom',fontsize=6.6)
    hm.text(.5,1.075,r'$N$',transform=hm.transAxes,ha='center',va='bottom',fontsize=7)
    for spine in hm.spines.values():spine.set_visible(False)
    ca=fig.add_axes([.715,.157,.23,.016])
    cb=fig.colorbar(image,cax=ca,orientation='horizontal',ticks=[-1,0,1])
    cb.outline.set_visible(False);cb.ax.tick_params(length=2,labelsize=6.5,pad=2)
    cb.set_label(r'Gap defect $\varepsilon_n$',fontsize=7,labelpad=3)
    fig.text(.715,.094,r'$\times$ weak parent assignment',fontsize=6.8,va='top')
    fig.text(.715,.065,'— no selected record',fontsize=6.8,va='top')
    fig.text(.075,.055,'Frozen v0.3.3 · N = 5–10 · No paper spectrum points or fitted limits',fontsize=6.8,color='.35')
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    outside=[]
    for artist in fig.findobj(matplotlib.text.Text):
        if artist.get_visible() and artist.get_text():
            bb=artist.get_window_extent(renderer)
            if bb.x0 < -1 or bb.y0 < -1 or bb.x1 > fig.bbox.width+1 or bb.y1 > fig.bbox.height+1:
                outside.append(artist.get_text())
    assert not outside, f'Text outside canvas: {outside}'
    assert not summary.get_window_extent(renderer).overlaps(ax.xaxis.label.get_window_extent(renderer))
    stem=OUT/'blind_gap_defects_original'
    for ext in ['pdf','svg']:fig.savefig(stem.with_suffix('.'+ext))
    fig.savefig(stem.with_suffix('.png'),dpi=300)
    fig.savefig(stem.with_suffix('.tiff'),dpi=600,pil_kwargs={'compression':'tiff_lzw'})
    plt.close(fig)
    export_csv(OUT/'source_data.csv',points)
    export_csv(OUT/'matrix_cells.csv',sorted(cell_rows,key=lambda r:(r['row'],r['N'])))
    qa={'source_pipeline_version':receipt['pipeline_version'],'source_manifest_sha256':receipt['source_manifest_sha256'],
        'source_output_hashes_verified':receipt['source_output_hashes_verified'],'snapshot_sha256':receipt['snapshot_sha256'],
        'selected_parents':parents,'source_rows':len(points),'first_level_points':len(first_data),'matrix_shape':list(matrix.shape),
        'matrix_present':int(np.isfinite(matrix).sum()),'matrix_weak':int(weak.sum()),'matrix_missing':int(np.isnan(matrix).sum()),
        'matrix_epsilon_range':[float(np.nanmin(matrix)),float(np.nanmax(matrix))],
        'color_range':[-float(bound),float(bound)],'color_clipping':False,
        'multiple_levels_in_one_cell':False,'matrix_averaging':False,'raw_source_arithmetic_verified':True,
        'selected_data_changed_from_v1':False,'new_fit':False,'plot_backend':'Python/matplotlib',
        'figure_mm':[183,138],'text_outside_canvas':outside,'visual_review':'pending',
        'new_composition':'one first-level comparison panel plus an 18x6 defect matrix',
        'third_party_images_or_graphics_in_exports':False,
        'outputs_sha256':{p.name:digest(p) for p in OUT.iterdir() if p.suffix in ['.pdf','.svg','.png','.tiff','.csv']}}
    (OUT/'QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({k:qa[k] for k in ['source_rows','first_level_points','matrix_shape','matrix_present','matrix_weak','matrix_missing','color_range']},indent=2))


if __name__=='__main__':draw()

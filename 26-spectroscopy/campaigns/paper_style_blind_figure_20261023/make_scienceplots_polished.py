"""Polish the frozen spectrum with SciencePlots and scientific-visualization.

python make_scienceplots_polished.py
python make_scienceplots_polished.py --skill-dir <scientific-visualization directory>
Requires numpy, matplotlib, SciencePlots; input snapshots are read through make_figure.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import importlib.metadata
import json
import platform
import sys
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors as mc
from matplotlib.lines import Line2D
from matplotlib.markers import MarkerStyle
from matplotlib.ticker import AutoMinorLocator, MultipleLocator
import scienceplots
from make_figure import collect, FAMILIES, MARKERS

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'scienceplots_v4'
COLORS={5:'#3B5488',6:'#2F8277',7:'#78963A',8:'#B29C3A',9:'#D17A36',10:'#B84C57'}
EDGES={n:mc.to_hex(np.array(mc.to_rgb(c))*.76) for n,c in COLORS.items()}
SIZES=list(range(5,11))


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def marker_areas():
    areas={}
    for n,m in MARKERS.items():
        ms=MarkerStyle(m)
        poly=ms.get_path().transformed(ms.get_transform()).to_polygons()[0]
        x,y=poly[:,0],poly[:,1]
        areas[n]=float(abs(np.dot(x,np.roll(y,1))-np.dot(y,np.roll(x,1)))/2)
    sizes={n:float(np.sqrt(8.2/area)) for n,area in areas.items()}
    return areas,sizes


AREAS,MS=marker_areas()


def plot_point(ax,x,y,n,hollow=False,weak=False):
    if weak:
        return ax.plot(x,y,'x',color=EDGES[n],ms=3.9,mew=.65,zorder=5)[0]
    return ax.plot(x,y,ls='none',marker=MARKERS[n],ms=MS[n],mew=.55,
                   mfc='white' if hollow else COLORS[n],mec=EDGES[n],zorder=6)[0]


def add_legend(ax,loc='lower right'):
    hs=[Line2D([],[],ls='none',marker=MARKERS[n],ms=MS[n]*.94,mew=.55,
               color=EDGES[n],mec=EDGES[n],mfc=COLORS[n],label=str(n)) for n in SIZES]
    return ax.legend(handles=hs,ncol=2,loc=loc,title=r'$N_{\mathrm{orb}}$',
                     fontsize=7,title_fontsize=7.5,handlelength=.9,handletextpad=.4,
                     labelspacing=.34,columnspacing=.95,borderpad=.25,borderaxespad=.65)


def validate(fig,axes,artists,legends):
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    for a in fig.findobj(matplotlib.text.Text):
        if a.get_visible() and a.get_text():
            bb=a.get_window_extent(renderer)
            assert bb.x0>=-1 and bb.y0>=-1 and bb.x1<=fig.bbox.width+1 and bb.y1<=fig.bbox.height+1,a.get_text()
    for ax,arts,lg in zip(axes,artists,legends):
        box=lg.get_window_extent(renderer) if lg is not None else None
        for art in arts:
            x,y=art.get_xdata()[0],art.get_ydata()[0]
            assert ax.get_xlim()[0]<=x<=ax.get_xlim()[1] and ax.get_ylim()[0]<=y<=ax.get_ylim()[1]
            if box is not None:
                extent=art.get_window_extent(renderer)
                assert not box.overlaps(extent),'Legend overlaps a data marker'


def export(fig,stem,export_figure,receipt):
    # The renderer rounds pixel dimensions down; 601 keeps effective DPI >=600 at 178 mm.
    export_figure(fig,OUT/stem,formats=['pdf','svg','png','tiff'],dpi=601,bbox_inches=None,
                  tiff_rgb=True,transparent=False,facecolor='white',font_mode='truetype',
                  overwrite=True,write_manifest=True,
                  provenance={'frozen_run':receipt['source_run'],'pipeline_version':receipt['pipeline_version'],
                              'source_manifest_sha256':receipt['source_manifest_sha256'],
                              'transformations':['same predeclared data selection as v1','fixed horizontal offset for size visibility'],
                              'uncertainty':'deterministic finite-size eigenlevels; no sampling error bars',
                              'missing_data':'no point added for unselected or unavailable states',
                              'software':['SciencePlots science + no-latex','scientific-visualization export_figure'],
                              'canvas_mm':[178,69]})
    plt.close(fig)


def main(skill_dir):
    sys.path.insert(0,str(skill_dir/'scripts'))
    from palette_audit import audit_palette
    from figure_export import export_figure
    OUT.mkdir(exist_ok=True)
    points,parents,receipt=collect()
    audit={'fills':audit_palette(COLORS.values(),name='spectrum-refined-size-colors'),
           'outlines':audit_palette(EDGES.values(),name='dark-outlines'),
           'interpretation':'Hue, marker shape and legend jointly encode N. Grey reference lines are contextual. This is not a full accessibility certification.'}
    (OUT/'palette_audit.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
    rc={'font.family':'serif','font.serif':['STIXGeneral'],'mathtext.fontset':'stix',
        'font.size':8,'axes.titlesize':9,'axes.labelsize':9.5,'xtick.labelsize':7.8,'ytick.labelsize':7.8,
        'axes.linewidth':.55,'xtick.major.width':.55,'ytick.major.width':.55,
        'xtick.minor.width':.45,'ytick.minor.width':.45,
        'xtick.major.size':2.7,'ytick.major.size':2.7,'xtick.minor.size':1.4,'ytick.minor.size':1.4,
        'axes.spines.top':True,'axes.spines.right':True,'axes.formatter.use_mathtext':False,
        'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.bbox':None}
    with plt.style.context(['science','no-latex']),matplotlib.rc_context(rc):
        fig,axes=plt.subplots(1,3,figsize=(178/25.4,69/25.4),sharey=True)
        fig.subplots_adjust(left=.060,right=.992,bottom=.175,top=.885,wspace=.15)
        allartists=[];legends=[]
        for j,(family,_,_,_,title) in enumerate(FAMILIES):
            ax=axes[j];rows=[r for r in points if r['family']==family]
            dp=next(r['Delta'] for r in rows if r['kind']=='primary' and r['N']==10)
            for ell,n in sorted({(r['L'],r['level']) for r in rows}):
                ax.hlines(dp+n,ell-.37,ell+.37,color='#C7C7C7',lw=.9,zorder=0)
            arts=[]
            for r in sorted(rows,key=lambda r:(r['N'],r['Delta'])):
                arts.append(plot_point(ax,r['L']+.122*(7.5-r['N']),r['Delta'],r['N'],
                                       hollow=family=='J' and r['P']<0,weak=not r['strong_family']))
            ax.set_title('('+chr(97+j)+')  '+title,pad=6.5)
            ax.set_xlim(-.44,3.44);ax.set_ylim(0,5.65);ax.set_xticks(range(4))
            ax.set_xlabel(r'$\ell$',labelpad=4)
            ax.xaxis.set_minor_locator(MultipleLocator(.5))
            ax.yaxis.set_major_locator(MultipleLocator(1));ax.yaxis.set_minor_locator(AutoMinorLocator(2))
            allartists.append(arts);legends.append(add_legend(ax))
        axes[0].set_ylabel(r'$\Delta$',labelpad=5)
        validate(fig,axes,allartists,legends)
        export(fig,'spectrum_families_polished',export_figure,receipt)

        fig,axes=plt.subplots(1,3,figsize=(178/25.4,69/25.4),sharey=True)
        fig.subplots_adjust(left=.083,right=.992,bottom=.205,top=.885,wspace=.15)
        allartists=[];legends=[];first=[]
        for j,(family,_,_,_,title) in enumerate(FAMILIES):
            ax=axes[j];ax.axhline(0,color='#B8B8B8',lw=.7,zorder=0)
            groups=defaultdict(list)
            for r in points:
                if r['family']==family and r['kind']=='descendant' and r['level']==1 and r['strong_family']:
                    groups[(r['L'],r['P'])].append(r)
            arts=[]
            for (ell,p),rows in sorted(groups.items()):
                rows.sort(key=lambda r:r['N'],reverse=True);first.extend(rows)
                assert sorted(r['N'] for r in rows)==SIZES
                ax.plot([1/r['N'] for r in rows],[r['epsilon'] for r in rows],color='#A9A9A9',lw=.65,zorder=0)
                for r in rows:arts.append(plot_point(ax,1/r['N'],r['epsilon'],r['N'],family=='J' and p<0))
                if family=='J':
                    r=next(r for r in rows if r['N']==5)
                    ax.annotate(fr'$\ell={ell},\ \mathcal{{P}}={"+" if p>0 else "-"}$',
                                xy=(.2,r['epsilon']),xytext=(-4,7),textcoords='offset points',ha='right',fontsize=7.6)
            ax.set_title('('+chr(97+j)+')  '+title,pad=6.5)
            ax.set_xlim(.091,.210);ax.set_ylim(-.24,.14);ax.set_xticks([.1,.15,.2]);ax.set_xticklabels(['0.10','0.15','0.20'])
            ax.set_yticks([-.2,-.1,0,.1]);ax.set_xlabel(r'$1/N_{\mathrm{orb}}$',labelpad=4)
            ax.xaxis.set_minor_locator(AutoMinorLocator(2));ax.yaxis.set_minor_locator(AutoMinorLocator(2))
            allartists.append(arts);legends.append(add_legend(ax,'lower left') if family!='J' else None)
        axes[0].set_ylabel(r'$\Delta_{\rm desc}-\Delta_{\rm parent}-1$',labelpad=5)
        validate(fig,axes,allartists,legends)
        export(fig,'first_descendant_defects_polished',export_figure,receipt)
    with (OUT/'source_data.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(points[0]));w.writeheader();w.writerows(points)
    assert (OUT/'source_data.csv').read_bytes()==(ROOT/'output'/'source_data.csv').read_bytes()
    versions={p:importlib.metadata.version(p) for p in ['SciencePlots','matplotlib','numpy','Pillow']}
    qa={'source_pipeline':receipt['pipeline_version'],'source_output_hashes_verified':receipt['source_output_hashes_verified'],
        'source_data_byte_identical_to_v1':True,'source_rows':len(points),'first_descendant_points':len(first),
        'software':versions,'python':platform.python_version(),'scientific_visualization_version':'1.4',
        'scientific_visualization_skill_sha256':sha(skill_dir/'SKILL.md'),
        'scienceplots_styles':['science','no-latex'],'palette':COLORS,'marker_edges':EDGES,
        'marker_shapes':MARKERS,'marker_size_points':MS,'marker_path_areas':AREAS,'target_filled_area_points2':8.2,
        'font':'STIXGeneral with STIX math','physical_size_mm':[178,69],'raster_dpi':601,'all_points_in_axes':True,
        'legend_overlaps_points':False,'text_outside_canvas':False,'new_analysis_or_fit':False,
        'journal_technical_acceptance_claim':False,'visual_review':'pending'}
    (OUT/'QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({'versions':versions,'marker_sizes':MS,'outline_contrast_review_count':audit['outlines']['contrast_screen']['review_count']},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--skill-dir',type=Path,default=Path.home()/'.codex'/'skills'/'scientific-visualization')
    main(parser.parse_args().skill_dir)

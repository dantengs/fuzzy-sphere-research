"""Shared plotting conventions: user's original N legend and new STIX font."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scienceplots
from matplotlib.lines import Line2D

COLORS={5:'#3C5488',6:'#42867A',7:'#839B45',8:'#B7A146',9:'#D3834B',10:'#B94F55',11:'#7853A5',12:'#555555'}
MARKERS={5:'o',6:'^',7:'s',8:'v',9:'D',10:'*',11:'P',12:'X'}

def configure():
    plt.style.use(['science','no-latex'])
    matplotlib.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral'],'mathtext.fontset':'stix',
        'font.size':8,'axes.labelsize':9,'axes.titlesize':9,'xtick.labelsize':7.5,'ytick.labelsize':7.5,
        'legend.fontsize':7,'legend.frameon':False,'axes.linewidth':.65,
        'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
        'pdf.fonttype':42,'svg.fonttype':'none','savefig.bbox':None})

def size_legend(ax,sizes,**kwargs):
    h=[Line2D([],[],color=COLORS[n],marker=MARKERS[n],ls='none',ms=3.8 if n!=10 else 5.5,label=str(n)) for n in sizes]
    return ax.legend(handles=h,title=r'$N_{\rm orb}$',ncol=2,handletextpad=.35,columnspacing=.9,**kwargs)

def save(fig,path):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    fig.canvas.draw()
    for ext in ['pdf','svg']:
        fig.savefig(path.with_suffix('.'+ext),bbox_inches=None)
    fig.savefig(path.with_suffix('.png'),dpi=300,bbox_inches=None)
    plt.close(fig)

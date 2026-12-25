"""Show the existing recorded observable without an uncertified m conversion.
This is a related-data supplement, not a completed Figure 3b counterpart.
"""
from pathlib import Path
import csv,json,hashlib
import matplotlib.pyplot as plt
from paper_style import configure,save,size_legend,COLORS,MARKERS

ROOT=Path(__file__).resolve().parent
SOURCE=ROOT/'spectrum_ope'/'data'/'normalization_constants.csv'
OUT=ROOT/'scan_figures'/'outputs'

def main():
    configure()
    with SOURCE.open(encoding='utf-8-sig') as f:raw=list(csv.DictReader(f))
    g={int(r['N']):float(r['value']) for r in raw if r['quantity']=='g'}
    z={int(r['N']):float(r['value']) for r in raw if r['quantity']=='Z_phi'}
    rows=[{'N':n,'actual_gN':g[n],'Z_phi_recorded':z[n],'N_quarter_times_Z_phi':n**.25*z[n],
           'convention':'recorded rank0 Gamma2 angular-mode amplitude; not converted to m',
           'm_conversion_certified':False} for n in sorted(g.keys()&z.keys())]
    assert len(rows)==7
    fig,ax=plt.subplots(figsize=(5.6,3.5))
    for r in rows:ax.plot(r['actual_gN'],r['N_quarter_times_Z_phi'],ls='none',marker=MARKERS[r['N']],color=COLORS[r['N']],ms=4.5 if r['N']!=10 else 6)
    ax.set_xlabel(r'Actual tuned coupling $g(N)=V/U$');ax.set_ylabel(r'$N_{\rm orb}^{1/4}Z_\phi$ (recorded convention)')
    ax.set_title('Related to Fig. 3b: available angular-mode amplitude',fontsize=10)
    size_legend(ax,sorted(g.keys()&z.keys()),loc='best')
    fig.subplots_adjust(left=.16,right=.97,bottom=.26,top=.86)
    fig.text(.16,.055,'One actual g(N) per size; no common-g FSS fit.\nNo uncertified conversion to the paper order parameter m.',fontsize=7)
    save(fig,OUT/'Related_Fig03b_recorded_Zphi')
    with (OUT/'Related_Fig03b_recorded_Zphi.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (OUT/'Related_Fig03b_recorded_Zphi_QA.json').write_text(json.dumps({'source_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),'points':7,'conversion_to_m_performed':False,'completed_original_panel':False},indent=2),encoding='utf-8')

if __name__=='__main__':main()

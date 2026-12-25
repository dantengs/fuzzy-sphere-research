"""Replot available coupling data; never fill missing grid cells with paper values.

Run with Python + numpy + matplotlib + SciencePlots after data_audit extraction.
All off-reference low-C2/rank labels are explicitly candidates, not fresh KK identities.
"""
from pathlib import Path
from collections import defaultdict
import csv,json,hashlib,math
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
from paper_style import configure,save,COLORS,MARKERS,size_legend

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'scan_figures'/'outputs'
AUDIT=ROOT/'data_audit'
BLIND=Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\results\blind_v0.3.4_20261023')
GRID=[.3,.7,.9,1.,1.5,3.,10.]

def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def val(r,k):
    try:return float(r[k])
    except (ValueError,TypeError,KeyError):return float('nan')
def write(p,rows):
    with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def inputs():
    local=read(AUDIT/'n6_extended_candidates.csv')
    remote=read(AUDIT/'existing_zhou_scans_current_normalized.csv')
    # Duplicate solvers/revisions are corroboration, never independent observations.
    ranks={'ordinary_final':5,'ordinary_ordinary_final':5,'ordinary_main':4,'locked_locked_final':3,'locked':2,'ordinary_initial':1}
    selected={}
    for r in remote:
        if int(r['N'])==6:continue
        key=int(r['N']),round(float(r['g_V_over_U']),13)
        if key not in selected or ranks.get(r['revision'],0)>ranks.get(selected[key]['revision'],0):selected[key]=r
    rows=[]
    fields=['Delta_stress','Delta_phi_candidate','Delta_S_candidate','Delta_T14_candidate','Delta_M6_candidate',
            'Delta_M8_candidate','v_gradient_candidate_gap','T14_gradient_candidate_gap',
            'v_second_gradient_candidate_gap','Delta_curl_J_candidate','J_L2_candidate_gap']
    for kind,stream in [('N6 existing affine matrices',local),('historical existing scan window',list(selected.values()))]:
        for r in stream:
            q={'N':int(r['N']),'g':float(r['g_V_over_U']),'source_kind':kind,'identity':'low-C2/rank candidate outside reference',
               'source':r.get('source','n6_extended_candidates.csv'),'revision':r.get('revision','')}
            q.update({f:val(r,f) for f in fields});rows.append(q)
    saved=ROOT/'tuning_details'/'all_saved_tuning_F.csv'
    if saved.exists():
        for r in read(saved):
            n,g=int(r['N']),float(r['g'])
            if any(x['N']==n and abs(x['g']-g)<1e-13 for x in rows):continue
            q={'N':n,'g':g,'source_kind':'saved root-search F(g) receipt','identity':'specified stress/current tuning targets',
               'source':r['source'],'revision':'saved tuning receipt'}
            q.update({f:np.nan for f in fields});q['Delta_stress']=float(r['Delta_stress']);rows.append(q)
    # Separate, accepted finite-N points at their ACTUAL size-dependent tuned coupling.
    norms=read(BLIND/'normalization_constants.csv')
    couplings={int(r['N']):float(r['value']) for r in norms if r['quantity']=='g'}
    raw=read(BLIND/'raw_levels_classified.csv')
    tuned=[]
    for n,g in sorted(couplings.items()):
        by=[r for r in raw if int(r['N'])==n]
        q={'N':n,'g':g,'source_kind':'frozen tuned-g eigenlevels','identity':'frozen primary/descendant labels at g(N)',
           'source':'blind_v0.3.4/raw_levels_classified.csv','revision':'0.3.4'}
        for key,c2,p in [('phi',2,-1),('T14',5,1),('M6',9,-1),('M8',14,1),('S',0,1)]:
            rr=[r for r in by if int(r['C2'])==c2 and int(r['L'])==0 and int(r['P'])==p and r['cls']=='primary' and float(r['Delta'])>1e-6]
            q[f'Delta_{key}_candidate']=min((float(r['Delta']) for r in rr),default=np.nan)
        stress=[r for r in by if int(r['C2'])==0 and int(r['L'])==2 and int(r['P'])==1]
        q['Delta_stress']=min((float(r['Delta']) for r in stress),default=np.nan)
        f4=read(ROOT/'spectrum_ope'/'outputs'/'Fig04_source.csv')
        for family,ell,lev,dest in [('phi',1,1,'v_gradient_candidate_gap'),('phi',2,2,'v_second_gradient_candidate_gap')]:
            rr=[r for r in f4 if r['family']==family and int(r['N'])==n and int(r['L'])==ell and int(r['level'])==lev and r['kind']=='D']
            q[dest]=float(rr[0]['Delta'])-float(rr[0]['Delta_parent']) if len(rr)==1 else np.nan
        rr=[r for r in f4 if r['family']=='J' and int(r['N'])==n and int(r['L'])==1 and int(r['level'])==1 and int(r['P'])==-1]
        q['Delta_curl_J_candidate']=float(rr[0]['Delta']) if len(rr)==1 else np.nan
        for f in fields:q.setdefault(f,np.nan)
        tuned.append(q)
    return rows,tuned


def series(ax,rows,key,*,region=(.5,2.),include_tuned=None):
    for n in sorted(set(r['N'] for r in rows)):
        s=sorted([r for r in rows if r['N']==n and region[0]<=r['g']<=region[1] and math.isfinite(r.get(key,np.nan))],key=lambda r:r['g'])
        if not s:continue
        if n==6:
            # Only the actual broad grid is connected; retained marker stride does not thin source CSV.
            ax.plot([r['g'] for r in s],[r[key] for r in s],color=COLORS[n],lw=.85,marker=MARKERS[n],ms=3.3,markevery=8,mew=.6)
        else:
            ax.plot([r['g'] for r in s],[r[key] for r in s],color=COLORS.get(n,'#3D3D3D'),ls='none',marker=MARKERS.get(n,'o'),ms=3.7,mew=.7)
    for r in include_tuned or []:
        if region[0]<=r['g']<=region[1] and math.isfinite(r.get(key,np.nan)):
            ax.plot(r['g'],r[key],ls='none',marker=MARKERS[r['N']],color=COLORS[r['N']],ms=4 if r['N']!=10 else 5.6,mew=.7)
    ax.set_xlim(*region);ax.set_xlabel(r'$V/U$');ax.set_ylabel(r'$\Delta$')


def table_pdf(stem,title,columns,body,note,*,width=10,height=6,fontsize=8):
    fig,ax=plt.subplots(figsize=(width,height));ax.axis('off')
    ax.set_title(title,loc='left',pad=12,fontsize=11)
    t=ax.table(cellText=body,colLabels=columns,cellLoc='center',loc='center',bbox=[0,.12,1,.82])
    t.auto_set_font_size(False);t.set_fontsize(fontsize)
    for (r,c),cell in t.get_celld().items():
        cell.set_linewidth(.35);cell.set_edgecolor('#B8B8B8')
        if r==0:cell.set_facecolor('#EEEEEE')
    fig.text(.055,.045,note,fontsize=7,va='bottom')
    fig.subplots_adjust(left=.055,right=.98,top=.89,bottom=.09)
    save(fig,OUT/stem)


def main():
    OUT.mkdir(parents=True,exist_ok=True);configure();COLORS.setdefault(4,'#364B75');MARKERS.setdefault(4,'h')
    rows,tuned=inputs();fields=list(rows[0]);write(OUT/'scan_source_all.csv',rows)
    write(OUT/'tuned_points_actual_gN.csv',[{k:r.get(k,np.nan) for k in fields} for r in tuned])

    fig,axes=plt.subplots(2,2,figsize=(178/25.4,126/25.4))
    defs=[('Delta_stress',r'(a) $\mathcal{T}_{\mu\nu}$',3),('Delta_curl_J_candidate',r'(b) curl $J$ candidate $(\ell=1)$',3),
          ('v_gradient_candidate_gap',r'(c) $\phi,\ell=1-\phi,\ell=0$',1),('v_second_gradient_candidate_gap',r'(d) $\phi,\ell=2-\phi,\ell=0$',2)]
    for ax,(key,title,target) in zip(axes.flat,defs):
        series(ax,rows,key,include_tuned=tuned);ax.axhline(target,color='#BBBBBB',lw=.8,zorder=0);ax.set_title(title)
    size_legend(axes[0,0],sorted(set(r['N'] for r in rows+tuned)),loc='best')
    fig.subplots_adjust(left=.09,right=.98,bottom=.13,top=.92,hspace=.40,wspace=.30)
    fig.text(.09,.025,'Off-reference curves: low-C2/rank candidates; parity and primary identity unverified.',fontsize=6.8)
    save(fig,OUT/'Fig05_available_coupling_diagnostics')

    fig,axes=plt.subplots(1,2,figsize=(178/25.4,67/25.4))
    series(axes[0],rows,'Delta_S_candidate',region=(.3,2),include_tuned=tuned)
    axes[0].set_title('(a) Lowest singlet candidate');axes[0].axhline(3,color='#BBBBBB',lw=.8)
    size_legend(axes[0],sorted(set(r['N'] for r in rows+tuned)),loc='best')
    # The sole currently shared fixed-g pair is .9437 at N6 and N10. No g(N) points enter b.
    common=[r for r in rows if abs(r['g']-.9437)<1e-12 and math.isfinite(r['Delta_S_candidate'])]
    assert len({r['N'] for r in common})>=2
    for r in sorted(common,key=lambda r:r['N']):axes[1].plot(r['N'],r['Delta_S_candidate'],marker=MARKERS[r['N']],color=COLORS[r['N']],ls='none',ms=4.5)
    axes[1].set_xscale('log');axes[1].set_xticks([6,10],['6','10']);axes[1].set_xlim(5.5,10.8)
    axes[1].xaxis.set_minor_formatter(NullFormatter())
    axes[1].axhline(3,color='#BBBBBB',lw=.8);axes[1].set_title(r'(b) $V/U=0.9437$: available sizes')
    axes[1].set_xlabel(r'$N_{\rm orb}$');axes[1].set_ylabel(r'$\Delta_S$')
    fig.subplots_adjust(left=.075,right=.98,bottom=.23,top=.86,wspace=.30)
    save(fig,OUT/'Fig06_available_singlet_drift')

    fig,axes=plt.subplots(2,2,figsize=(178/25.4,120/25.4))
    defs=[('Delta_phi_candidate',r'(a) $\phi,\ (0,-,5)$'),('Delta_T14_candidate',r'(b) $T,\ (0,+,14)$'),
          ('Delta_M6_candidate',r'(c) $\mathcal{M}_{6\pi},\ (0,-,30)$'),('Delta_M8_candidate',r'(d) $\mathcal{M}_{8\pi},\ (0,+,55)$')]
    for ax,(key,title) in zip(axes.flat,defs):series(ax,rows,key,include_tuned=tuned);ax.set_title(title)
    size_legend(axes[0,0],sorted(set(r['N'] for r in rows+tuned)),loc='best')
    fig.subplots_adjust(left=.09,right=.98,bottom=.14,top=.92,hspace=.40,wspace=.30)
    fig.text(.09,.025,'Off-reference curves: low-C2 candidates; parity and primary identity unverified.',fontsize=6.8)
    save(fig,OUT/'Fig07_available_low_irrep_candidates')

    cells=[];body=[]
    for g in GRID:
        line=[f'{g:g}']
        for n in range(5,11):
            rr=[r for r in rows if r['N']==n and abs(r['g']-g)<1e-12]
            d=rr[0]['Delta_S_candidate'] if len(rr)==1 else np.nan
            cells.append(dict(g=g,N=n,Delta_S=d if np.isfinite(d) else '',status='available quantum-number candidate' if np.isfinite(d) else 'missing matched coupling point'))
            line.append(f'{d:.6f}' if np.isfinite(d) else '—')
        body.append(line)
    write(OUT/'TableI_S_matched_grid.csv',cells)
    table_pdf('TableI_S_matched_grid','Table I counterpart: available matched-coupling singlet data',
              ['V/U']+[f'N={n}' for n in range(5,11)],body,
              '— = missing own matched-g data, not zero. N6 numbers are low-C2 candidates; far-g PH/primary identity unverified.\nCurrent calibration: Delta=2(E-E0)/(EJ-E0). Only 7 of 42 original-grid cells are available.',width=10,height=4.8,fontsize=9)

    obs=[('a','Delta_stress','stress'),('b','v_gradient_candidate_gap','phi L1 - phi L0'),
         ('c','v_second_gradient_candidate_gap','phi L2 - phi L0'),('d','Delta_curl_J_candidate','J L1 rank 2 candidate'),
         ('e','J_L2_candidate_gap','J L2: unavailable'),('f','T14_gradient_candidate_gap','T14 L1 - T14 L0')]
    long=[];fig,axes=plt.subplots(2,3,figsize=(11.7,8.3))
    for ax,(letter,key,title) in zip(axes.flat,obs):
        ax.axis('off');ax.set_title(f'({letter}) {title}',fontsize=10,pad=7)
        body=[]
        for g in GRID:
            line=[f'{g:g}']
            for n in range(6,11):
                rr=[r for r in rows if r['N']==n and abs(r['g']-g)<1e-12]
                d=rr[0][key] if len(rr)==1 else np.nan
                line.append(f'{d:.5f}' if np.isfinite(d) else '—')
                long.append(dict(panel=letter,observable=key,g=g,N=n,value=d if np.isfinite(d) else '',
                                 status='quantum-number/rank candidate' if np.isfinite(d) else 'missing matched state/coupling data'))
            body.append(line)
        t=ax.table(cellText=body,colLabels=['V/U']+[str(n) for n in range(6,11)],cellLoc='center',bbox=[0,0,1,.95])
        t.auto_set_font_size(False);t.set_fontsize(7.5)
        for rc,c in t.get_celld().items():c.set_linewidth(.3);c.set_edgecolor('#BBBBBB')
    fig.subplots_adjust(left=.04,right=.98,top=.94,bottom=.12,hspace=.28,wspace=.18)
    fig.text(.04,.055,'Table V counterpart. Columns are N; — means unavailable. N6 candidates plus N7/N8/N9 stress at g=0.9.\nThe three added stress values use Delta=3+F from saved tuning receipts; other off-reference identities remain candidates.',fontsize=8)
    save(fig,OUT/'TableV_available_descendant_diagnostics');write(OUT/'TableV_available_descendant_diagnostics.csv',long)
    coverage={'Figure5':{'status':'partial empirical counterpart','b_identity':'rank-2 C2=3 L1 candidate, only reference PH checked','N6_broad':True,'other_sizes':'historical narrow windows and separate frozen tuned-g points'},
              'Figure6':{'status':'partial','a':'one broad N6 curve; other N narrow/isolated points','b':'fixed g=.9437 only N6,N10 pair; original multi-g RG flow not available'},
              'Figure7':{'status':'partial','N6_broad':True,'off_reference_primary_parity_certified':False,'other_N':'narrow or isolated actual g(N) points, no invented curves'},
              'TableI':{'available':sum(bool(c['Delta_S']!='') for c in cells),'total':len(cells),'status':'partial grid'},
              'TableV':{'available':sum(c['value']!='' for c in long),'total':len(long),'missing_observable':'J L2 current descendant',
                        'additional_stress_cells':'N7,N8,N9 at g=.9 recovered from saved tuning F receipts'},
              'Figure8':{'status':'not drawn','reason':'No common broad multi-N grid with certified identities; shared running coupling and fit gauge not validated. No tautological collapse or paper parameters reused.'},
              'sources_sha256':{str(p.relative_to(ROOT)):sha(p) for p in [AUDIT/'n6_extended_candidates.csv',AUDIT/'existing_zhou_scans_current_normalized.csv']},
              'not_a_continuum_or_criticality_claim':True}
    (OUT/'coverage.json').write_text(json.dumps(coverage,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in coverage.items() if k.startswith('Table')},indent=2))


if __name__=='__main__':main()

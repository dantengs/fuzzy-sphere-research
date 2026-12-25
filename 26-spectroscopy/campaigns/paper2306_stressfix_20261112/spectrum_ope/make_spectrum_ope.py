"""Own-data counterparts of 2306.16435 Fig.4/Fig.9c and Tables II/III/VI.

Freeze: python make_spectrum_ope.py --freeze
Replay: python make_spectrum_ope.py
Paper numerical columns are never ingested. Frozen convention factors are the
only information read from the unblinding convention ledger.
"""
from pathlib import Path
import sys, json, csv, hashlib, argparse, math, shutil
from collections import Counter, defaultdict
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
import paper_style as style
style.configure()
DATA=ROOT/'data'; OUT=ROOT/'outputs'
BASE=Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\results\blind_v0.3.4_20261023')
STABLE=Path(r'E:\CodeXFiles\fuzzy sphere计算事务\Nle11_stable_spectrum_OPE_20261023')
EXT=Path(r'E:\CodeXFiles\fuzzy sphere计算事务\Nle11_systematic_extrapolation_20261023')
SIZES=list(range(5,12))
sha=lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
readj=lambda p:json.loads(Path(p).read_text(encoding='utf-8'))
def csvread(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def csvwrite(p,rows):
    assert rows,p
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def writej(p,o):Path(p).write_text(json.dumps(o,ensure_ascii=False,indent=2),encoding='utf8')
def freeze():
    DATA.mkdir(exist_ok=True);OUT.mkdir(exist_ok=True)
    man=readj(BASE/'MANIFEST.json');assert man['blind'] and man['pipeline_version'].lstrip('v')=='0.3.4'
    for fn,h in man['outputs'].items():assert sha(BASE/fn)==h,fn
    curated=readj(STABLE/'workbook_payload.json');raw=readj(STABLE/'raw_stable_catalogue.json')
    ope=readj(STABLE/'ope_behavior.json');ext=readj(EXT/'result_tables.json')
    sin=readj(EXT/'inputs.json')
    for fn,h in sin['input_sha256'].items():assert sha(STABLE/fn)==h,fn
    # Make a compact, self-contained snapshot. Every raw eigenvalue remains tied
    # to a frozen physical-level key; modes and eigenvalues stay distinguishable.
    rec=[]
    for a in raw['records']:
        b={k:a[k] for k in ['id','C2','rep','L','P','category','Ns','values','raw_ids','primary_track','primary_blind_name','parent_track','parent_level','parent_blind_name','rep_ambiguous']}
        rec.append(b)
    snapshot={'records':rec,'curated':curated,'ope':ope,'extrapolation':ext}
    writej(DATA/'curated_snapshot.json',snapshot)
    for fn in ['raw_levels_classified.csv','normalization_constants.csv','convention_factors.csv']:
        shutil.copy2(BASE/fn,DATA/fn)
    src=[BASE/'MANIFEST.json',STABLE/'workbook_payload.json',STABLE/'raw_stable_catalogue.json',STABLE/'ope_behavior.json',STABLE/'REPORT.md',STABLE/'REVIEW.md',EXT/'result_tables.json',EXT/'inputs.json',EXT/'protocol.json',EXT/'analysis.json',EXT/'REPORT.md',EXT/'REVIEW.md']
    writej(DATA/'SOURCE_RECEIPT.json',{'pipeline_version':man['pipeline_version'],'source_manifest_sha256':sha(BASE/'MANIFEST.json'),'frozen_outputs_verified':len(man['outputs']),'source_files':[{'path':str(p),'sha256':sha(p)} for p in src], 'snapshot_sha256':{p.name:sha(p) for p in DATA.iterdir() if p.name!='SOURCE_RECEIPT.json'},'paper_numerical_values_ingested':False,'N12_included':False,'config':man['config']})

def source_data():
    receipt=readj(DATA/'SOURCE_RECEIPT.json')
    for f,h in receipt['snapshot_sha256'].items():assert sha(DATA/f)==h,f
    snap=readj(DATA/'curated_snapshot.json');records=snap['records']
    strong_ids={r[0] for r in snap['curated']['sheets'][0]['rows']}
    stable=[a for a in records if a['id'] in strong_ids]
    assert len(stable)==115 and len(snap['ope']['accepted'])==76
    parents={name:next(a for a in stable if a['category']=='P' and a['primary_blind_name']==bn) for name,bn in [('phi','5|L0|P-1|b1'),('J','10|L1|P+1|b1'),('T','14|L0|P+1|b1')]}
    points=[]
    for family,parent in parents.items():
        selected=[parent]+[a for a in stable if a['category']=='D' and a['parent_track']==parent['primary_track'] and a['parent_level']<=3 and a['L']<=3]
        for a in selected:
            for n in a['Ns']:
                assert n in parent['Ns']
                d=a['values'][str(n)];pd=parent['values'][str(n)];level=0 if a is parent else a['parent_level']
                points.append(dict(family=family,spectrum_id=a['id'],N=n,L=a['L'],P=a['P'],kind=a['category'],level=level,Delta=d,Delta_parent=pd,epsilon=d-pd-level,raw_id=a['raw_ids'][str(n)],parent_track=parent['primary_track']))
    csvwrite(OUT/'Fig04_source.csv',points)
    # Four channels in the paper's order. Values come from one fixed certified
    # finite-N source per channel; conjugates/copies are not averaged.
    factors={r['name']:float(r['value']) for r in csvread(DATA/'convention_factors.csv') if r['name'].startswith('paper_f_')}
    # 2026-11-12 (ledger T09, user choice: reproduce Appendix C): the frozen v0.3.4 ledger value for the stress channel,
    # 1/(sqrt5*2sqrt2) = 1/(2sqrt10), carries an extra 1/sqrt2 relative to the Appendix C definition f = lambda_iso/(2 sqrt5).
    # The frozen data snapshot is left unchanged; the Appendix C factor is applied here.
    assert abs(factors['paper_f_phiphi_stress'] - 1/(2*math.sqrt(10))) < 1e-15
    factors['paper_f_phiphi_stress'] = 1/(2*math.sqrt(5))
    specs=[('T','14|L0|P+1|b1','paper_f_phiphiT',r'$|f_{\phi\phi T}|$'),('J','10|L1|P+1|b1','paper_f_phiphiJ',r'$|f_{\phi\phi J}|$'),('S','1|L0|P+1|b2','paper_f_phiphiS',r'$|f_{\phi\phi S}|$'),('stress','1|L2|P+1|b1','paper_f_phiphi_stress',r'$|f_{\phi\phi\mathcal{T}}|$')]
    bytrack={a['primary_blind_name']:a['primary_track'] for a in stable if a['category']=='P'}
    opepts=[];channels=[]
    for name,bn,factor_key,label in specs:
        candidates=[a for a in snap['ope']['accepted'] if a['route']=='phi' and a['X_track']==parents['phi']['primary_track'] and a['Z_track']==bytrack[bn]]
        assert len(candidates)==1,(name,len(candidates));a=candidates[0]
        factor=factors[factor_key];channels.append(dict(name=name,label=label,record=a,factor=factor))
        for n in a['Ns']:
            checks=a['per_N_checks'][str(n)]
            opepts.append(dict(channel=name,N=n,lambda_iso=a['values'][str(n)],paper_convention_factor=factor,f_paper_convention=abs(a['values'][str(n)])*factor,source=a['source'],selected_curve_id=a['selected_curve_id'],X_track=a['X_track'],Z_track=a['Z_track'],phase_convention=a['phase_convention'],independent_copies=checks['independent_copy_count'],max_abs_copy_spread=checks['max_abs_magnitude_spread'],all_contractions_exact=all(v['bound']==0 for v in checks['observations']),source_rows=';'.join(v['row_id'] for v in checks['observations'])))
    csvwrite(OUT/'Fig09c_source.csv',opepts)
    return snap,stable,parents,points,channels,opepts

def shared_legend(fig):
    hs=[Line2D([],[],ls='none',marker=style.MARKERS[n],color=style.COLORS[n],ms=4.2 if n!=10 else 6,label=str(n)) for n in SIZES]
    fig.legend(handles=hs,title=None,ncol=7,loc='upper center',bbox_to_anchor=(.55,.955),handletextpad=.3,columnspacing=1.5)
    fig.text(.212,.918,r'$N_{\rm orb}$',ha='right',fontsize=8)
def mark(ax,n,x,y,open_=False):
    ax.plot(x,y,ls='none',marker=style.MARKERS[n],mfc='white' if open_ else style.COLORS[n],mec=style.COLORS[n],ms=4.0 if n!=10 else 6,mew=.75,zorder=3)
def plot4(points):
    fig,axs=plt.subplots(2,3,figsize=(183/25.4,126/25.4),gridspec_kw={'height_ratios':[1.5,1]})
    fig.subplots_adjust(left=.085,right=.985,bottom=.15,top=.83,hspace=.40,wspace=.25)
    fig.text(.5,.99,'Conformal families from independently classified eigenlevels',ha='center',va='top',fontsize=10)
    shared_legend(fig)
    titles=[r'$\phi:\ (0,-,\mathbf{5})$',r'$J_\mu:\ (1,+,\mathbf{10})$',r'$T:\ (0,+,\mathbf{14})$']
    for j,f in enumerate(['phi','J','T']):
        a=axs[0,j];b=axs[1,j];rows=[r for r in points if r['family']==f]
        pd=next(r['Delta'] for r in rows if r['kind']=='P' and r['N']==11)
        for l,lev in sorted({(r['L'],r['level']) for r in rows}):a.hlines(pd+lev,l-.34,l+.34,color='.75',lw=1,zorder=0)
        for r in rows:mark(a,r['N'],r['L']+.085*(8-r['N']),r['Delta'],f=='J' and r['P']<0)
        a.set(xlim=(-.38,3.38),ylim=(0,5.65),xticks=[0,1,2,3],xlabel=r'Spin $\ell$',title=titles[j]);a.text(-.19,1.04,'abc'[j],transform=a.transAxes,fontweight='bold',fontsize=9)
        if j==0:a.set_ylabel(r'Scaling dimension $\Delta$')
        else:a.set_yticklabels([])
        if f=='J':a.text(.97,.04,r'filled: $\mathcal{P}+$'+'\n'+r'open: $\mathcal{P}-$',ha='right',transform=a.transAxes,fontsize=7)
        b.axhline(0,c='.6',lw=.7)
        first=[r for r in rows if r['level']==1];groups=defaultdict(list)
        for r in first:groups[(r['L'],r['P'])].append(r)
        assert len(groups)==(2 if f=='J' else 1)
        for (ell,p),g in sorted(groups.items()):
            g.sort(key=lambda r:r['N'],reverse=True);b.plot([1/r['N'] for r in g],[r['epsilon'] for r in g],c='.7',lw=.7,zorder=1)
            for r in g:mark(b,r['N'],1/r['N'],r['epsilon'],f=='J' and p<0)
            b.annotate(fr'$\ell={ell},\ {p:+d}$',xy=(1/g[-1]['N'],g[-1]['epsilon']),xytext=(-4,5),textcoords='offset points',ha='right',fontsize=7)
        b.text(-.19,1.04,'def'[j],transform=b.transAxes,fontweight='bold',fontsize=9)
        b.set(xlim=(.083,.211),ylim=(-.24,.14),xticks=[.1,.15,.2],yticks=[-.2,-.1,0,.1],xlabel=r'$1/N_{\rm orb}$',title='First descendants')
        if j==0:b.set_ylabel(r'$\Delta_{\rm desc}-\Delta_{\rm parent}-1$')
        else:b.set_yticklabels([])
        assert all(0<=r['Delta']<=5.65 for r in rows)
        assert all(-.24<=r['epsilon']<=.14 for r in first)
    fig.text(.085,.072,r'Grey bars: $\Delta_{\rm parent}(11)+n$. Only identity-supported P/D trajectories are shown.',fontsize=7)
    fig.text(.085,.035,'Same-size eigenlevel gaps below; grey lines guide the eye. No extrapolation or statistical error bars.',fontsize=7)
    saveqa(fig,'Fig04_conformal_families')
def plot9(channels,points):
    fig,axs=plt.subplots(2,2,figsize=(150/25.4,125/25.4))
    fig.subplots_adjust(left=.12,right=.97,bottom=.16,top=.82,hspace=.40,wspace=.36)
    fig.text(.5,.99,'Four OPE channels in the paper convention',ha='center',va='top',fontsize=10)
    shared_legend(fig)
    for i,(a,c) in enumerate(zip(axs.flat,channels)):
        rows=[r for r in points if r['channel']==c['name']];rows.sort(key=lambda r:r['N'],reverse=True)
        a.plot([1/r['N'] for r in rows],[r['f_paper_convention'] for r in rows],c='.65',lw=.75,zorder=1)
        for r in rows:mark(a,r['N'],1/r['N'],r['f_paper_convention'])
        a.set(xlim=(.083,.211),xticks=[.1,.15,.2],xlabel=r'$1/N_{\rm orb}$',ylabel=c['label']);a.text(-.19,1.04,'abcd'[i],transform=a.transAxes,fontweight='bold',fontsize=9)
        ys=[r['f_paper_convention'] for r in rows];pad=.13*(max(ys)-min(ys));a.set_ylim(min(ys)-pad,max(ys)+pad)
    fig.text(.12,.075,r'$T$: internal rank-2 tensor; $\mathcal{T}_{\mu\nu}$: stress tensor. All values are finite-size estimates.',fontsize=7)
    fig.text(.12,.035,'Lines guide the eye. General continuum limits fail the frozen model/window stability criteria.',fontsize=7)
    saveqa(fig,'Fig09c_four_OPE_channels')
QA=[]
def saveqa(fig,stem):
    fig.canvas.draw();ren=fig.canvas.get_renderer();outside=[]
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_visible() and t.get_text():
            bb=t.get_window_extent(ren)
            if bb.x0 < -1 or bb.y0 < -1 or bb.x1>fig.bbox.width+1 or bb.y1>fig.bbox.height+1:outside.append(t.get_text())
    assert not outside,(stem,outside)
    QA.append({'artifact':stem,'text_outside_canvas':outside,'size_mm':(fig.get_size_inches()*25.4).tolist()})
    style.save(fig,OUT/stem)

def tablepdf(stem,title,headers,rows,widths=None,note='',page_rows=24):
    # Landscape pages for seven finite-N columns; no wrapped/cropped source IDs.
    pages=math.ceil(len(rows)/page_rows)
    with PdfPages(OUT/(stem+'.pdf')) as pdf:
        for page in range(pages):
            block=rows[page*page_rows:(page+1)*page_rows]
            short=len(rows)<=6
            fig=plt.figure(figsize=(11.69,3.7 if short else 8.27));ax=fig.add_axes([.035,.30 if short else .17,.93,.52 if short else .72]);ax.axis('off')
            fig.text(.035,.95,title,fontsize=14);fig.text(.965,.95,f'{page+1}/{pages}',ha='right',fontsize=10)
            def fmt(v):return '-' if v is None or v=='' else f'{v:.6f}' if isinstance(v,float) else str(v)
            cells=[[fmt(v) for v in r] for r in block]
            tab=ax.table(cellText=cells,colLabels=headers,colWidths=widths,loc='upper center',cellLoc='center',colLoc='center')
            tab.auto_set_font_size(False);tab.set_fontsize(8.1);tab.scale(1,1.45)
            for (ri,ci),cell in tab.get_celld().items():
                cell.set_edgecolor('.82');cell.set_linewidth(.35)
                if ri==0:cell.set_facecolor('#edf0f2');cell.get_text().set_fontweight('bold')
                elif ri%2==0:cell.set_facecolor('#f8f8f8')
            fig.text(.035,.24 if short else .105,note,fontsize=8,va='top');fig.text(.035,.045 if short else .03,'Own computed data | blind v0.3.4 | finite N unless explicitly marked conditional limit',fontsize=8,color='.35')
            fig.canvas.draw()
            renderer=fig.canvas.get_renderer();bad=[]
            for text in fig.findobj(matplotlib.text.Text):
                if text.get_visible() and text.get_text():
                    bb=text.get_window_extent(renderer)
                    if bb.x0<0 or bb.y0<0 or bb.x1>fig.bbox.width or bb.y1>fig.bbox.height:bad.append(text.get_text())
            assert not bad,(stem,page,bad)
            pdf.savefig(fig)
            if page==0:fig.savefig(OUT/(stem+'_preview.png'),dpi=150)
            plt.close(fig)
    QA.append({'artifact':stem,'pages':pages,'rows':len(rows),'headers':headers})

def tables(snap,stable,parents,channels,opepts):
    records=snap['records'];meta={a['id']:a for a in records}
    core=snap['curated']['sheets'][0];byid={r[0]:r for r in core['rows']}
    # Table II: every verified low primary, together with the original tensor
    # L2+ candidate explicitly remaining U (not promoted to P from paper labels).
    low=[a for a in stable if a['category']=='P' and a['L']<=3 and a['values']['10']<5.5]
    low.sort(key=lambda a:a['values']['10'])
    rows=[]
    for a in low:
        label=byid[a['id']][1];label={'真空':'vac','τ':'stress'}.get(label,label)
        if label not in ['vac','φ','T','J','S','stress']:label=a['id']
        rows.append(dict(id=a['id'],operator=label,rep=a['rep'],L=a['L'],P=a['P'],classification='P',**{f'Delta_N{n}':a['values'].get(str(n)) for n in SIZES},track=a['primary_track']))
    candidate=min((a for a in records if a['rep']=='14' and a['L']==2 and a['P']==1 and a['category']=='U'),key=lambda a:a['values']['10'])
    rows.append(dict(id=candidate['id'],operator='unresolved',rep='14',L=2,P=1,classification='U',**{f'Delta_N{n}':candidate['values'].get(str(n)) for n in SIZES},track=''))
    csvwrite(OUT/'TableII_low_primary_finiteN.csv',rows)
    t=[[r['id'],r['operator'],r['rep'],r['L'],'+' if r['P']>0 else '-',r['classification']]+[r[f'Delta_N{n}'] for n in SIZES] for r in rows]
    tablepdf('TableII_low_primary_finiteN','Table II counterpart: low primary eigenlevels',['ID','Operator','Rep.','L','P','KK']+[f'N={n}' for n in SIZES],t,widths=[.075,.09,.055,.035,.035,.04]+[.095]*7,note='P: supported primary. U: unresolved tensor-spin-2 candidate, retained as a diagnostic only. Missing entries are not inferred.\nStress and J are calibration controls; internal tensor T has SO(5) representation 14.')
    # Table III does not inherit old formal linear intercepts or SEs. Only the
    # independently assessed phi-insertion conditional limit is admitted.
    rows=[]
    exope=snap['extrapolation']['sheets'][1]['rows'][0]
    assert exope[0]=='O042/O062'
    for c in channels:
        r=dict(channel='phi phi '+c['name'],factor=c['factor'],source=c['record']['source'],**{f'f_N{n}':next(p['f_paper_convention'] for p in opepts if p['N']==n and p['channel']==c['name']) for n in SIZES},conditional_limit=exope[4] if c['name']=='T' else None,systematic_envelope=exope[5] if c['name']=='T' else None,limit_status='route-conditional,5pct' if c['name']=='T' else 'not_reported_unstable',copy_check=c['record']['copy_check'])
        rows.append(r)
    csvwrite(OUT/'TableIII_four_OPE_finiteN_and_limits.csv',rows)
    tablepdf('TableIII_four_OPE_finiteN_and_limits','Table III counterpart: finite-N OPE and admissible limits',['Channel']+[f'N={n}' for n in SIZES]+['Limit','sys.'],[[r['channel']]+[r[f'f_N{n}'] for n in SIZES]+[f"{r['conditional_limit']:.3f}" if r['conditional_limit'] is not None else None,f"{r['systematic_envelope']:.3f}" if r['systematic_envelope'] is not None else None] for r in rows],widths=[.14]+[.095]*7+[.10,.095],note='Only phi phi T has a route-conditional stable limit: 1.247 +/- 0.057. This is a model/window envelope, not a Gaussian error.\nThe alternative T-insertion extraction has compatible intervals but does not meet the same precision rule; its uncertainty is not included.\nAll four channels show magnitudes. Other limits are blank. Factors: 1, 1/sqrt(2), 1/sqrt(5), 1/(2 sqrt(5)) (Appendix C).')
    # Table VI: all available physical eigenlevels in the exact table window,
    # with frozen classification and separate conservative identity certificate.
    raw=csvread(DATA/'raw_levels_classified.csv');r10=[r for r in raw if int(r['N'])==10 and int(r['L'])<=3 and float(r['Delta'])<5.5]
    join={a['raw_ids']['10']:a for a in records if 10 in a['Ns']};rows=[]
    for r in sorted(r10,key=lambda r:(int(r['C2']),int(r['L']),int(r['P']),float(r['Delta']))):
        a=join.get(r['phys_level_key']);cert=a is not None and a['id'] in byid
        rows.append(dict(rep=r['rep'],C2=int(r['C2']),L=int(r['L']),P=int(r['P']),Delta=float(r['Delta']),frozen_class=r['cls'],certified_PD=a['category'] if cert else '',spectrum_id=a['id'] if a else '',parent=a['parent_blind_name'] if cert and a['category']=='D' else '',level=a['parent_level'] if cert and a['category']=='D' else '',raw_id=r['phys_level_key'],copy_count=int(r['n_copies']),copy_consistent=r['copy_class_consistent'],primary_weight=float(r['w_primary']),descendant_weight=float(r['w_descendant'])))
    csvwrite(OUT/'TableVI_all_low_levels_N10.csv',rows)
    tablepdf('TableVI_all_low_levels_N10','Table VI counterpart: N=10, spin <=3, Delta <5.5',['Rep.','L','P','Delta','Frozen class','Stable P/D','ID','Parent','n'],[[r['rep'],r['L'],'+' if r['P']>0 else '-',r['Delta'],r['frozen_class'].replace('mixed_primary_descendant','mixed'),r['certified_PD'],r['spectrum_id'],r['parent'],r['level']] for r in rows],widths=[.08,.04,.04,.10,.19,.09,.08,.22,.04],note='Frozen class is the within-N KK result; Stable P/D also requires the independent cross-N identity audit.\nBlank Stable P/D cells are not assigned from the paper. Parent names are blind labels; n is descendant level.',page_rows=24)
    # Comprehensive stable own-data inventories accompany the strict numbered
    # counterparts, so low-window cuts do not hide available computations.
    sr=[]
    for a in stable:
        r=byid[a['id']]
        sr.append(dict(id=a['id'],rep=a['rep'],L=a['L'],P=a['P'],category=a['category'],parent=a['parent_blind_name'] or '',level=a['parent_level'],**{f'Delta_N{n}':a['values'].get(str(n)) for n in SIZES},tail_behavior=r[15],raw_ids=json.dumps(a['raw_ids'])))
    csvwrite(OUT/'Supplement_stable_115_spectra.csv',sr)
    tablepdf('Supplement_stable_115_spectra','Stable spectrum inventory: 115 P/D trajectories',['ID','Rep.','L','P','KK']+[f'N={n}' for n in SIZES],[[r['id'],r['rep'],r['L'],'+' if r['P']>0 else '-',r['category']]+[r[f'Delta_N{n}'] for n in SIZES] for r in sr],widths=[.08,.07,.035,.035,.04]+[.105]*7,note='Raw eigenlevels; 38 P and 77 D. Includes vacuum, J, stress as 3 controls. This table makes no continuum claim.')
    osr=[]
    # The curated presentation's O identifiers have exactly the accepted order.
    for i,a in enumerate(snap['ope']['accepted'],1):
        assert a['ope_id']==f'O{i:03d}'
        osr.append(dict(id=a['ope_id'],route=a['route'],X=a['X_spectrum_id'],Z=a['Z_spectrum_id'],rank=a['rank'],kind=a['kind'],source=a['source'],copy_check=a['copy_check'],copy_checked_Ns=';'.join(map(str,a['core_copy_checked_Ns'])),**{f'lambda_iso_N{n}':a['values'].get(str(n)) for n in SIZES},selected_curve_id=a['selected_curve_id']))
    csvwrite(OUT/'Supplement_stable_76_OPE.csv',osr)
    tablepdf('Supplement_stable_76_OPE','Stable finite-N OPE inventory: 76 physical channels',['ID','Ins.','X','Z','l']+[f'N={n}' for n in SIZES],[[r['id'],r['route'],r['X'],r['Z'],r['rank']]+[r[f'lambda_iso_N{n}'] for n in SIZES] for r in osr],widths=[.065,.045,.07,.07,.03]+[.102]*7,note='lambda_iso convention, not the paper convention. Source curves are fixed per row and never averaged.\n9 signed channels; the other rows use magnitudes. Independent-copy coverage is explicit in the companion CSV.')
    # Preserve the new extrapolation assessment only, never fit afresh.
    exrows=[]
    for s in snap['extrapolation']['sheets'][:2]:
        for row in s['rows']:exrows.append(dict(kind=s['kind'],**dict(zip(s['headers'],row))))
    csvwrite(OUT/'Supplement_conditional_limits.csv',exrows)
    limitrows=[]
    for r in snap['extrapolation']['sheets'][0]['rows']:
        limitrows.append([r[0],f'R{r[1]} L{r[2]}{r[3]} {r[4]}',r[7],f'{r[8]:.2f}',f'{r[9]:.2f}'])
    limitrows.append([exope[0],'phi insertion, 5x5 ->14',exope[3],f'{exope[4]:.3f}',f'{exope[5]:.3f}'])
    tablepdf('Supplement_conditional_limits','Conditionally stable limits from the frozen systematic assessment',['ID','Quantity','N11','Limit','sys.'],limitrows,widths=[.18,.37,.15,.15,.15],note='Frozen model/window/search-domain assessment with a 5% operational precision criterion. sys. is an envelope half-width.\nO042/O062 are conjugate records and count as one structure; the route-conditional OPE error excludes alternative insertions.')
    return dict(tableII_rows=len(low)+1,tableII_stable_primaries=len(low),tableII_unresolved_candidates=1,tableVI_rows=len(rows),tableVI_stable_PD=sum(bool(r['certified_PD']) for r in rows),tableVI_frozen_classes=dict(Counter(r['frozen_class'] for r in rows)))

def main():
    p=argparse.ArgumentParser();p.add_argument('--freeze',action='store_true');args=p.parse_args()
    if args.freeze:freeze()
    OUT.mkdir(exist_ok=True)
    snap,stable,parents,points,channels,opepts=source_data();plot4(points);plot9(channels,opepts);counts=tables(snap,stable,parents,channels,opepts)
    # Avoid contamination from the full paper text: it is read only for captions
    # by humans and is not an input to any numeric derivation above.
    coverage={'pipeline':'blind v0.3.4','paper_data_used_as_points':False,'N_range':[5,11],'N12_included':False,'Figure4':{'status':'own_data_counterpart','panels':['a phi family','b J family','c internal T family','d-f additional first-descendant diagnostics'],'points':len(points),'selection':'curated stable P/D; n<=3; L<=3; each semantic-supported N suffix only'},'Figure9c':{'status':'four finite-N channels complete; continuum limits partial','channels':4,'points':len(opepts),'convention':'paper convention using frozen ledger; singlet sqrt5 factors included','fits_drawn':False},'TableII':{'status':'expanded own stable primary catalogue plus unresolved original candidate','coupling':'tuned by stress Delta=3 and J Delta=2','values':'raw eigenlevels','limits_reported':False},'TableIII':{'status':'finiteN complete; one route-conditional stable limit; three limits intentionally blank','theory_values_or_paper_values_filled':False},'TableVI':{'status':'all available own N10 eigenlevels in requested window; P/D certification partial','window':'N10, L<=3, Delta<5.5','paper_caption_overrides_body_typo':'Table VI caption N10, Appendix B prose N8 inconsistent'},'counts':counts,'conditional_limits':{'independent_spectra':3,'independent_OPE_structures':1,'threshold':'5 percent operational precision; model/window/profile envelope, not probability'},'missing':['No stable continuum limits for three of four TableIII channels','No full cross-N wavefunction/operator overlap; conservative energy/QN continuation remains operational','N12 not appended without full blind identity and OPE matching','Unresolved/mixed eigenlevels not promoted to paper P/D labels'],'artifact_files':sorted(p.name for p in OUT.iterdir())}
    writej(ROOT/'coverage.json',coverage);writej(ROOT/'QA.json',{'figures_and_tables':QA,'source_receipt_sha256':sha(DATA/'SOURCE_RECEIPT.json'),'python':sys.version,'matplotlib':matplotlib.__version__,'all_numeric_panels_from_own_data':True,'outputs_sha256':{p.name:sha(p) for p in OUT.iterdir()},'visual_review':'pending'})
    print(json.dumps(coverage['counts'],ensure_ascii=False))
if __name__=='__main__':main()

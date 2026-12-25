"""Extract Table VI exactly; audit historical N10 and conditional N12 coverage.

Read-only inputs; outputs stay beside this script. No eigensolve and no
cross-N eigenstate identity is inferred from energy ordering or KK evidence.
"""
from pathlib import Path
from collections import defaultdict, Counter
import csv, json, re, hashlib
import pdfplumber

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PDF = HERE.parent / 'papers/2306.16435.pdf'
OLD = ROOT / 'analysis/so5_spectrum_extrapolation_20260925/inputs/v4_level_inventory.csv'
NEW = ROOT / 'analysis/n12_deeper_20261012/tables/spectrum_all.csv'
KK = NEW.with_name('KK_projected_states.csv')
REP_C2 = {'1':0,'5':2,'10':3,'14':5,'35':6,'35prime':8,'30':9,
          '81':10,'C2=12':12,'55':14,'C2=15':15,'91':20}

def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def save(name, rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with (HERE/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fields);w.writeheader();w.writerows(rows)

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()

paper=[]
with pdfplumber.open(PDF) as document:
    page=document.pages[15]
    # Visually verified four independent column groups on PDF page 16.
    # Crop excludes the header; preserve blank P/D instead of filling down.
    for group,(x0,x1) in enumerate([(78,193),(193,308),(308,422.7),(422.7,538)],1):
        lines=page.crop((x0,194,x1,635)).extract_text().splitlines()
        for line_no,line in enumerate(lines,1):
            m=re.fullmatch(r'(\d) ([+−]) (\d+′?) (\d\.\d{3})(?: ([PD]))?',line)
            assert m,(group,line_no,line)
            L,parity,rep,delta,pd=m.groups()
            paper.append(dict(paper_id=f'TVI_c{group}_r{line_no:02}',pdf_page=16,
                column_group=group,row_in_group=line_no,paper_L=int(L),paper_parity=parity.replace('−','-'),
                paper_rep_printed=rep,rep=rep.replace('′','prime'),paper_Delta_printed=delta,
                paper_Delta=float(delta),paper_PD=pd or '',paper_raw_text=line))
assert len(paper)==129
assert [sum(r['column_group']==i for r in paper) for i in range(1,5)]==[33,33,33,30]

old=[r for r in read(OLD) if r['nm']=='10' and int(r['spin'])<=3]
oldgroups=defaultdict(list);papergroups=defaultdict(list);oldpooled=defaultdict(list)
for r in old:
    oldgroups[(r['so5_rep'],int(r['spin']),r['parity'])].append(r)
    oldpooled[(REP_C2[r['so5_rep']],int(r['spin']))].append(r)
for r in paper: papergroups[(r['rep'],r['paper_L'],r['paper_parity'])].append(r)
for rows in oldgroups.values():rows.sort(key=lambda r:float(r['energy']))
for rows in oldpooled.values():rows.sort(key=lambda r:float(r['energy']))
old_pooled_rank={}
for ch,rows in oldpooled.items():
    # Physical inventory contains one row per irrep/parity level. Collapse
    # only exact energy degeneracies for the C2,L order statistic.
    previous=None;ordinal=0
    for r in rows:
        e=float(r['energy'])
        if previous is None or abs(e-previous)>1e-8:ordinal+=1;previous=e
        old_pooled_rank[r['level_id']]=ordinal
oldmatches={}
for ch,rows in papergroups.items():
    rows.sort(key=lambda r:r['paper_Delta'])
    for ordinal,r in enumerate(rows,1):
        r['paper_sector_energy_rank']=ordinal
        available=oldgroups.get(ch,[])
        oldmatches[r['paper_id']]=available[ordinal-1] if len(available)>=ordinal else None

new=read(NEW);newgroups=defaultdict(list)
for r in new:newgroups[(int(r['C2']),int(r['L']))].append(r)
for rows in newgroups.values():rows.sort(key=lambda r:float(r['energy']))
assert all(all(abs(float(a['energy'])-float(b['energy']))>1e-8 for a,b in zip(rows,rows[1:])) for rows in newgroups.values())
projected=[r for r in read(KK) if abs(float(r['threshold'])-.25)<1e-12]
coverage=[]
for p in paper:
    o=oldmatches[p['paper_id']];row=dict(p)
    row.update(N10_level_id=o['level_id'] if o else '',N10_spectrum_available=bool(o),
        N10_matching_basis='same_rep_L_parity_energy_rank;three_decimal_rounding_check',
        N10_Delta=float(o['delta']) if o else '',N10_energy=float(o['energy']) if o else '',
        N10_paper_Delta_difference=float(o['delta'])-p['paper_Delta'] if o else '',
        N10_paper_rounding_agrees=bool(o) and abs(float(o['delta'])-p['paper_Delta'])<=.0005000001,
        N10_KK_classification=o['kk_classification'] if o else '',
        N10_KK_confidence=o['kk_confidence'] if o else '',
        N10_KK_cutoff_sensitive=o['kk_cutoff_sensitive'] if o else '',
        N10_KK_primary_weight_t0p25=o['kk_primary_weight_t0p25'] if o else '')
    ch=(REP_C2[p['rep']],p['paper_L']);ordinal=old_pooled_rank[o['level_id']] if o else None
    vals=newgroups.get(ch,[]);n=vals[ordinal-1] if ordinal is not None and len(vals)>=ordinal else None
    reason='' if n else ('N12_rep_C2_L_channel_not_saved' if not vals else 'N12_pooled_rank_not_saved')
    scope=''
    if n:
        if n['block']=='s0_s0_L0' and ch[0] in (0,2,5):scope='extended_full_scalar'
        elif n['block'].startswith('s0_s0'):scope='main_prefix10'
        elif n['block']=='s0_s1_L1':scope='current_prefix10'
    ps=[q for q in projected if n and q['scope']==scope and int(q['L'])==p['paper_L'] and int(q['C2'])==ch[0] and q['dominant_raw_index']==n['original_index']]
    good=[q for q in ps if float(q['energy_mixing_residual'])<=.05 and float(q['dominant_weight'])>=.9 and n['lowering_window_status']=='complete_saved_lowering_window']
    haskk=bool(n and n['raw_K2']!='')
    if not n:kkstatus='no_N12_spectrum'
    elif not haskk:kkstatus='spectrum_only_KK_source_not_computed'
    elif good:kkstatus='conditional_lowK_energy_window_candidate'
    elif ps:kkstatus='projected_lowK_candidate_fails_energy_or_window_gate'
    else:kkstatus='raw_KK_available_no_dominant_projected_candidate'
    row.update(C2=ch[0],N10_pooled_C2_L_energy_rank=ordinal or '',
        N12_conditional_spectrum_candidate=bool(n),N12_missing_reason=reason,
        N12_matching_basis='N10_to_N12_pooled_C2_L_energy_order;parity_unmeasured;not_eigenstate_identity',
        N12_block=n['block'] if n else '',N12_original_index=n['original_index'] if n else '',
        N12_state_key=n['state_key'] if n else '',N12_Delta=float(n['Delta']) if n else '',
        N12_energy=float(n['energy']) if n else '',N12_within_Delta5p5=bool(n) and float(n['Delta'])<=5.5,
        N12_irrep_type=n['irrep_type'] if n else '',
        N12_irrep_status=n['irrep_status'] if n else '',N12_physical_parity=n['physical_parity'] if n else '',
        N12_lowering_window_status=n['lowering_window_status'] if n else '',
        N12_KK_source_scope=n['kk_source_scope'] if n else '',N12_raw_K2=n['raw_K2'] if n else '',
        N12_KK_source_computed=haskk,N12_projected_candidate_keys=';'.join(q['state_key'] for q in ps),
        N12_projected_Deltas=';'.join(q['Delta'] for q in ps),
        N12_projected_sigma_E=';'.join(q['energy_mixing_residual'] for q in ps),
        N12_projected_dominant_weights=';'.join(q['dominant_weight'] for q in ps),
        N12_lowK_energy_window_candidate=bool(good),N12_KK_evidence_status=kkstatus,
        new_cross_N_primary_or_descendant_identity_determined=False)
    coverage.append(row)
assert all(r['N10_spectrum_available'] for r in coverage)
assert len({r['N10_level_id'] for r in coverage})==129
assert all(r['N10_paper_rounding_agrees'] for r in coverage)
assert {r['N10_level_id'] for r in coverage}=={r['level_id'] for r in old if float(r['delta'])<=5.5}

def summarize(rs):
    return dict(paper_rows=len(rs),paper_P=sum(r['paper_PD']=='P' for r in rs),
        paper_D=sum(r['paper_PD']=='D' for r in rs),paper_PD_blank=sum(not r['paper_PD'] for r in rs),
        N10_available=sum(r['N10_spectrum_available'] for r in rs),
        N12_conditional_spectrum=sum(r['N12_conditional_spectrum_candidate'] for r in rs),
        N12_missing=sum(not r['N12_conditional_spectrum_candidate'] for r in rs),
        N12_conditional_spectrum_within_Delta5p5=sum(r['N12_within_Delta5p5'] for r in rs),
        N12_KK_source_computed=sum(r['N12_KK_source_computed'] for r in rs),
        N12_spectrum_only=sum(r['N12_KK_evidence_status']=='spectrum_only_KK_source_not_computed' for r in rs),
        N12_lowK_energy_window_candidate=sum(r['N12_lowK_energy_window_candidate'] for r in rs))

channel=[]
for rep,L in sorted({(r['rep'],r['paper_L']) for r in coverage},key=lambda c:(REP_C2[c[0]],c[1])):
    rs=[r for r in coverage if (r['rep'],r['paper_L'])==(rep,L)]
    channel.append(dict(rep=rep,C2=REP_C2[rep],L=L,**summarize(rs)))
blanks=[r for r in coverage if not r['paper_PD']]
missing=[r for r in coverage if not r['N12_conditional_spectrum_candidate']]
save('table_vi_paper_inventory.csv',paper)
save('table_vi_coverage.csv',coverage)
save('channel_summary.csv',channel)
save('paper_PD_blank_rows.csv',blanks)
save('N12_missing_rows.csv',missing)
confusion=[]
for pd in ('P','D',''):
    for k,n in sorted(Counter(r['N10_KK_classification'] for r in coverage if r['paper_PD']==pd).items()):
        confusion.append(dict(paper_PD=pd,N10_KK_classification=k,count=n))
save('paper_PD_vs_N10_KK_counts.csv',confusion)
save('source_manifest.csv',[dict(path=str(p),sha256=sha(p)) for p in [PDF,OLD,NEW,KK]])
summary=dict(all=summarize(coverage),paper_PD_blank=summarize(blanks),
    paper_PD_blank_excluding_vacuum=summarize([r for r in blanks if r['paper_Delta']!=0]),
    by_L={str(L):summarize([r for r in coverage if r['paper_L']==L]) for L in range(4)},
    N10_max_abs_rounding_difference=max(abs(r['N10_paper_Delta_difference']) for r in coverage),
    N12_missing_channels=[r for r in channel if r['N12_missing']],
    blank_N10_KK_classes=dict(Counter(r['N10_KK_classification'] for r in blanks)),
    blank_N12_KK_evidence=dict(Counter(r['N12_KK_evidence_status'] for r in blanks)),
    N12_KK_evidence=dict(Counter(r['N12_KK_evidence_status'] for r in coverage)),
    N12_spectrum_above_Delta5p5=[dict(paper_id=r['paper_id'],rep=r['rep'],L=r['paper_L'],paper_Delta=r['paper_Delta'],N12_Delta=r['N12_Delta']) for r in coverage if r['N12_conditional_spectrum_candidate'] and not r['N12_within_Delta5p5']],
    interpretation=['N10 spectrum exactly reproduces all129 paper rows at printed precision; historical L3 available in validated inventory.',
      'N12 coverage is conditional C2,L energy-order coverage. Parity and cross-N eigenvector identities remain unresolved.',
      'Paper blank P/D is not a descendant label. Vacuum is a separate blank row.',
      'KK source existence and lowK projection are finite-window diagnostics, not new conformal multiplet assignments.',
      'C2=20 admits multiple SO5 irreps; the paper91 candidate remains conditional.',
      'Inventory proves historical numerical availability, not present availability of eigenvectors or ability to recompute all matrix elements.'])
(HERE/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=True,indent=2))

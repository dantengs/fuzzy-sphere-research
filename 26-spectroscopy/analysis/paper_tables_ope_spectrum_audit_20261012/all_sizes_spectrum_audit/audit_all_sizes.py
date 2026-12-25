"""Saved raw-spectrum coverage, N5..12; no stable/primary/KK filter.

All outputs stay in this directory. No jobs or operators are prepared/run.
Use C2,L distinct-energy clusters as conditional coverage diagnostics only.
"""
from pathlib import Path
from collections import defaultdict,Counter
import csv,json,tomllib,re,hashlib

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
PAPER=HERE.parent/'spectrum_coverage/table_vi_coverage.csv'
OLD=ROOT/'analysis/so5_spectrum_extrapolation_20260925/inputs/v4_level_inventory.csv'
FRESH=ROOT/'review/cov_n5_n9_20261012/evidence/new'
N11=ROOT/'review/final_N11_3270/primary_verifier_replay/target_states.csv'
N12=ROOT/'analysis/n12_deeper_20261012/tables/spectrum_all.csv'
RC={'1':0,'5':2,'10':3,'14':5,'35':6,'35prime':8,'30':9,'81':10,'55':14,'91':20}
CANONICAL={0:'s0_s0',2:'s0_s0',3:'s0_s1',5:'s0_s0',6:'s0_s1',8:'s0_s2',9:'s0_s0',10:'s0_s1',14:'s0_s0',20:'s0_s0'}

def read(p,sep=','):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=sep))
def save(name,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (HERE/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,keys);w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def group(rs):
    groups=defaultdict(list)
    for r in rs:
        if r['L']<=3 and r['C2'] in RC.values():groups[r['C2'],r['L']].append(r)
    out={}
    for key,rows in groups.items():
        clusters=[]
        for r in sorted(rows,key=lambda x:x['energy']):
            if not clusters or abs(r['energy']-clusters[-1][0]['energy'])>1e-7:clusters.append([r])
            else:clusters[-1].append(r)
        out[key]=[dict(energy=sum(r['energy'] for r in c)/len(c),Delta=sum(r['Delta'] for r in c)/len(c),
            raw_copies=len(c),source_ids=';'.join(r['source_id'] for r in c),max_H=max(r['H_res'] for r in c),max_C2=max((r['C2_res'] for r in c if r['C2_res'] is not None),default='')) for c in clusters]
    return out

paper=read(PAPER);historical=read(OLD);inputs={PAPER,OLD};datasets={};metadata={};frontiers=[];side_evidence=[]
for n in range(5,10):
    d=FRESH/f'N{n}';path=d/'spectrum.tsv';manifest=d/'manifest.toml';coverage=d/'coverage.toml';inputs.update([path,manifest,coverage])
    m=tomllib.loads(manifest.read_text());cal=m['stages']['summary'];e0=cal['E0'];alpha=2/(cal['EJ']-e0);g=cal['g'];raw=read(path,'\t')
    rows=[]
    for i,r in enumerate(raw,1):
        rows.append(dict(L=int(r['L']),C2=round(float(r['C2'])),energy=float(r['energy']),Delta=alpha*(float(r['energy'])-e0),
            pair=f"s{r['sA']}_s{r['sB']}",H_res=float(r['H_res']),C2_res=float(r['C2_res']),source_id=f'N{n}:row{i}'))
    c=tomllib.loads(coverage.read_text());sectors=c['sectors'];scope=[]
    actual_sectors=defaultdict(list)
    for r in raw:actual_sectors[f"s{r['sA']}_s{r['sB']}_L{r['L']}_x{r['X']}"].append(r)
    assert set(actual_sectors)==set(sectors)
    for key,v in sectors.items():
        actual=actual_sectors[key]
        assert len(actual)==v['states']
        assert all(int(r['sector_dim'])==v['sector_dim'] for r in actual)
        assert abs(max(alpha*(float(r['energy'])-e0) for r in actual)-v['delta_top'])<1e-8
        if v['complete']:assert len(actual)==v['sector_dim']
        L=int(re.search(r'_L(\d+)_',key).group(1));ok=v['complete'] or v['delta_top']>5.5+1e-8
        frontiers.append(dict(N=n,sector=key,L=L,rows=v['states'],dimension=v['sector_dim'],Delta_top=v['delta_top'],full_finite_sector=v['complete'],covers_Delta5p5=ok,source=str(coverage)))
        if L<=3:scope.append(ok)
    assert len(scope)==36 and all(scope)
    datasets[n]=rows
    metadata[n]=dict(N=n,g=g,latest_known_job={5:'3353',6:'3354',7:'3355',8:'3356',9:'3357 source;3375 targets continuation'}[n],
        latest_known_source='Tcc v0.1.14 adaptive source spectrum; N9 target continuation v0.1.15',
        local_spectrum_path=str(path),evidence_kind='actual_local_numeric_spectrum_and_manifest',total_saved_rows=len(raw),source_Lmax=4,
        source_blocks=30,calibration_E0=e0,calibration_alpha=alpha,
        completeness_scope='all6integerpairs;L0..4;each_exchange_sector_Delta8_or_full_finite_sector',
        caveat='N9 has four bad C2 source residuals at L4 and Delta>6.9, outside this L<=3 Delta<=5.5 audit' if n==9 else '')

rows=[]
for r in historical:
    if r['nm']=='10' and int(r['spin'])<=3 and r['so5_rep'] in RC:
        rows.append(dict(L=int(r['spin']),C2=RC[r['so5_rep']],energy=float(r['energy']),Delta=float(r['delta']),pair='physical_inventory',
            H_res=float(r['max_h_residual']),C2_res=None,source_id=r['level_id']))
datasets[10]=rows
metadata[10]=dict(N=10,g=.9437,latest_known_job='3334 selective scalar extension;2861 frozen source;2924/2928/2930/2935 L3 targets',
    latest_known_source='full historical v4 physical inventory plus frozen corrected spectrum and all6 L3 receipts; newer3334 is selective',
    local_spectrum_path=str(OLD),evidence_kind='actual_local_physical_level_inventory;L3_checkpoint_selection_metadata;recent_partial_spectrum',
    total_saved_rows=sum(r['nm']=='10' for r in historical),source_Lmax=max(int(r['spin']) for r in historical if r['nm']=='10'),source_blocks='physical_inventory_not_raw_blocks',calibration_E0=13.317396353877918,
    calibration_alpha=2/(16.565310379798554-13.317396353877918),
    completeness_scope='all129 paper rows exactly reproduce;fullhistoricalL<=3 inventory retained despite recent selective run',
    caveat='No false replacement of full historical inventory by latest3334 two-block220-row selective extension; C2 residual column not in physical inventory')
l3=ROOT/'.agent-worktrees/ZhouL3_v0.0.1/Zhou_v0.0.1/l3/results/L3_SELECTION_20260924.tsv'
partial=ROOT/'review/n10_hiscalar_3334/results/hiscalar_3334/N10/spectrum.tsv';inputs.update([l3,partial])
side_evidence.append(dict(N=10,job='2924/2928/2930/2935',path=str(l3),kind='all6L3numeric_checkpoint_receipts',rows=sum(int(r['state_count']) for r in read(l3,'\t')),meaning='saved L3 eigenspectra with SHA and residuals; raw energy list not copied here'))
assert len(read(l3,'\t'))==6 and all(r['guard_status']=='PASS' for r in read(l3,'\t'))
side_evidence.append(dict(N=10,job='3334',path=str(partial),kind='actual_local_partial_spectrum',rows=len(read(partial,'\t')),meaning='selective00L0 plus01L1 reference; does not erase older other-sector data'))

e0=13.907015245143073;alpha=2/(17.094447525264314-e0);raw=read(N11);inputs.add(N11);rows=[];bg=defaultdict(list)
for i,r in enumerate(raw,1):
    d=alpha*(float(r['energy'])-e0);L=int(r['L']);bg[r['pair'],L].append(d)
    rows.append(dict(L=L,C2=round(float(r['C2'])),energy=float(r['energy']),Delta=d,pair=r['pair'],
        H_res=float(r['H_residual']),C2_res=float(r['C2_residual']),source_id=f"{r['eig_sha']}:{r['index']}"))
for (pair,L),ds in bg.items():
    frontiers.append(dict(N=11,sector=f'{pair}_L{L}',L=L,rows=len(ds),Delta_top=max(ds),covers_Delta5p5=max(ds)>5.5+1e-8,source=str(N11)))
assert len(bg)==24 and min(max(ds) for ds in bg.values())>5.5
datasets[11]=rows
metadata[11]=dict(N=11,g=.9753477137817606,latest_known_job='3270 targets (completed2026-10-11 18:33:24);2946 original739source',
    latest_known_source='3270 verifier target_states: all6pairs x L0..3 unfiltered lowest prefixes',local_spectrum_path=str(N11),
    evidence_kind='actual_local_target_eigenspectrum_numeric_export;large_payload_SHA_attestations_not_rehashed',total_saved_rows=len(raw),source_Lmax=3,source_blocks=24,
    calibration_E0=e0,calibration_alpha=alpha,completeness_scope='all24savedtargetwindows;minimum_Delta_frontier6.41947356776',
    caveat='Target eigenstates count as calculated spectra; they are not all KK source columns. Do not conclude L3 absent from original739-only source table')

raw=read(N12);inputs.add(N12);rows=[];bg=defaultdict(list)
for r in raw:
    pair=r['block'].split('_L')[0];L=int(r['L']);d=float(r['Delta']);bg[pair,L].append(d)
    rows.append(dict(L=L,C2=int(r['C2']),energy=float(r['energy']),Delta=d,pair=pair,H_res=float(r['H_residual']),C2_res=float(r['C2_residual']),source_id=r['state_key']))
for (pair,L),ds in bg.items():frontiers.append(dict(N=12,sector=f'{pair}_L{L}',L=L,rows=len(ds),Delta_top=max(ds),covers_Delta5p5=max(ds)>5.5+1e-8,source=str(N12)))
datasets[12]=rows
metadata[12]=dict(N=12,g=1.0092383457693275,latest_known_job='3285 completed2026-10-12',latest_known_source='Zhou v0.0.5 k40 deeper seven-block source',
    local_spectrum_path=str(N12),evidence_kind='actual_local_numeric_spectrum_and_bound_payload_SHA',total_saved_rows=len(raw),source_Lmax=3,source_blocks=7,
    calibration_E0=14.249922893434418,calibration_alpha=.6363114904077986,
    completeness_scope='00L0..3 and01L0..2 only; saved-block fronts exceed5.5',
    caveat='No35prime/C2=8 representative blocks; no01L3. Parity unresolved; C2=20 has representation ambiguity')

channels=[];paperrows=[];summaries=[];rawlevels=[]
for n,rows in datasets.items():
    gg=group(rows);observed=0;counts=0
    for rep,c2 in RC.items():
        for L in range(4):
            vs=gg.get((c2,L),[]);low=[v for v in vs if v['Delta']<=5.5+1e-10]
            # Representative-pair sufficiency is restricted to the named ten
            # paper representations; it does not certify every possible irrep
            # colliding at the same Casimir.
            covered=n!=12 or ((CANONICAL[c2],L) in bg)
            status='calculated_window_with_levels' if low else ('calculated_window_no_level_observed' if covered else 'representative_block_not_saved')
            pp=[r for r in paper if r['rep']==rep and int(r['paper_L'])==L]
            channels.append(dict(N=n,rep=rep,C2=c2,L=L,paper_N10_reference_rows=len(pp),saved_distinct_energy_clusters=len(vs),
                observed_clusters_Delta_le5p5=len(low),minimum_saved_Delta=min((v['Delta'] for v in vs),default=''),
                calculated_window_coverage=covered,status=status,
                interpretation='conditionalC2_L_spectrum_coverage_not_primary_or_crossN_identity'))
            counts+=len(low);observed+=bool(low)
            for ordinal,v in enumerate(vs,1):
                if v['Delta']<=5.5+1e-10:rawlevels.append(dict(N=n,rep_label_conditional=rep,C2=c2,L=L,energy_rank=ordinal,**v))
    for p in paper:
        c2=int(p['C2']);L=int(p['paper_L']);rank=int(p['N10_pooled_C2_L_energy_rank']);vs=gg.get((c2,L),[])
        found=len(vs)>=rank;v=vs[rank-1] if found else None;covered=n!=12 or ((CANONICAL[c2],L) in bg)
        if not covered:status='uncalculated_representative_channel'
        elif not found:status='reference_rank_absent_from_saved_finiteN_spectrum_not_missing_window'
        elif v['Delta']>5.5:status='saved_reference_rank_above_currentN_cutoff'
        else:status='saved_reference_rank_within_currentN_cutoff'
        paperrows.append(dict(N=n,paper_id=p['paper_id'],rep=p['rep'],C2=c2,L=L,paper_N10_parity=p['paper_parity'],
            paper_N10_Delta=p['paper_Delta'],reference_pooled_rank=rank,status=status,currentN_Delta=v['Delta'] if v else '',
            source_ids=v['source_ids'] if v else '',matching_scope='N10reference_C2_L_rank_only;not_exact_crossN_operator_match'))
    scope=[r for r in rows if r['L']<=3 and r['Delta']<=5.5+1e-10]
    no=[r for r in channels if r['N']==n and not r['calculated_window_coverage']]
    summary=dict(metadata[n],target_quantum_channels=40,calculated_target_channels=40-len(no),missing_target_channels=len(no),
        observed_nonempty_channels=observed,distinct_C2_L_energy_clusters_Delta_le5p5=counts,
        scope_raw_rows=len(scope),scope_max_H_residual=max(r['H_res'] for r in scope),
        scope_max_C2_residual=max(r['C2_res'] for r in scope) if n!=10 else '',
        paper_reference_rank_saved=sum(r['N']==n and r['currentN_Delta']!='' for r in paperrows),
        paper_reference_rank_within5p5=sum(r['N']==n and r['status']=='saved_reference_rank_within_currentN_cutoff' for r in paperrows),
        paper_reference_uncalculated=sum(r['N']==n and r['status']=='uncalculated_representative_channel' for r in paperrows),
        missing_rep_L=';'.join(f"{r['rep']}:L{r['L']}" for r in no))
    summaries.append(summary)

hist=[]
for n in range(6,11):
    rr=[r for r in historical if int(r['nm'])==n and int(r['spin'])<=3]
    hist.append(dict(N=n,source=str(OLD),g={6:.8617,7:.8717,8:.8904,9:.9150,10:.9437}[n],physical_rows_Lle3=len(rr),
        physical_rows_Lle3_Delta_le5p5=sum(float(r['delta'])<=5.5 for r in rr),scope='historicalSeptember_v4;newN5..9retunesg'))

save('size_summary.csv',summaries);save('all_40_channels_by_size.csv',channels)
save('missing_calculation_channels.csv',[r for r in channels if not r['calculated_window_coverage']])
save('paper_reference_rank_coverage.csv',paperrows);save('raw_distinct_levels_Delta_le5p5.csv',rawlevels)
save('saved_block_frontiers.csv',frontiers);save('historical_size_inventory.csv',hist);save('recent_side_evidence.csv',side_evidence)
save('source_manifest.csv',[dict(path=str(p),sha256=sha(p)) for p in sorted(inputs)])
result=dict(size_summary=summaries,scope='raw spectrum only;no stability/KK/primary selection;no jobs prepared or submitted',
    missing_calculation_channels=[r for r in channels if not r['calculated_window_coverage']],
    caveats=['Paper129states belong toN10. Number of states below5.5 varies withN; absentreference rank or energyabove5.5 doesnot mean missingcalculation.',
      'FreshN5..9g differs slightly from historicalSeptemberrunningg; do not silently replace old extrapolation inputs.',
      'Distinctenergies cluster tolerance1e-7; cluster counts are not certified operator multiplicities.',
      'C2=20 irrep91 matching remains conditional because Casimir collision exists.',
      'N11Job3270 target eigenspectra count as saved spectra even though originalsource remains739L<=2.',
      'Only saved numeric exports and bound diagnostics inspected; no large eigvector payloads reloaded or rehashed.',
      'N12 universal40-channel target has7uncomputedrepresentativechannels; paperactual129rows occupyonly6ofthese channels (21rows).'])
(HERE/'summary.json').write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps([{k:r[k] for k in ('N','g','total_saved_rows','distinct_C2_L_energy_clusters_Delta_le5p5','missing_rep_L','paper_reference_rank_saved','paper_reference_rank_within5p5','scope_max_H_residual','scope_max_C2_residual')} for r in summaries],indent=2))

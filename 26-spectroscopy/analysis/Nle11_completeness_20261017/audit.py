"""Read-only audit of archived scientific tables, source scope, and live-query receipts."""
from pathlib import Path
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
import numpy as np

BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[1]
LOCAL=ROOT/'analysis/xy_ope_20261016'
RECEIPTS=Path('E:/CodeXFiles/fuzzy sphere计算事务')

def read_csv(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

raw=read_csv(LOCAL/'xy_ope_raw_N5-11.csv')
fits=read_csv(LOCAL/'xy_ope_extrap_N5-11.csv')
remote=json.loads((RECEIPTS/'xy_completeness_remote_20261017.json').read_text(encoding='utf-8-sig'))
live=json.loads((RECEIPTS/'cluster_status_summary_20261017.json').read_text(encoding='utf-8-sig'))
ops=defaultdict(dict)
for row in raw:
    for side in ('X','Y'):
        key=f"{row[side+'_rep']}_l{row[side+'_l']}#{row[side+'_mode']}"
        ops[key][int(row['N'])]=dict(Delta=float(row[side+'_Delta']),sigmaE=float(row[side+'_sigmaE']),K2=float(row[side+'_K2']))
tracked=[]
for key,track in ops.items():
    ns=sorted(track)
    jump=max((abs(track[b]['Delta']-track[a]['Delta']) for a,b in zip(ns,ns[1:])),default=0)
    if len(ns)>=6 and jump<.35: tracked.append(key)

def fit(values,lo,hi,degree=1):
    pairs=[(n,v) for n,v in values if lo<=n<=hi]
    if len(pairs)<degree+2: return math.nan,math.nan
    ns=np.array([p[0] for p in pairs],dtype=float)
    ys=np.array([p[1] for p in pairs])
    A=np.column_stack([(1/ns)**k for k in range(degree+1)])
    coef=np.linalg.lstsq(A,ys,rcond=None)[0]
    residual=ys-A@coef
    se=math.sqrt(float(residual@residual)/(len(ys)-degree-1)*np.linalg.inv(A.T@A)[0,0])
    return coef[0],se

replay=[]
for r in fits:
    values=[(n,float(r[f'N{n}'])) for n in range(5,12) if r.get(f'N{n}','')!='']
    main,se=fit(values,6,11)
    alternate=[fit(values,5,10)[0],fit(values,7,11)[0],fit(values,5,11,2)[0]]
    sys=max(abs(v-main) for v in alternate if math.isfinite(v))
    err=math.sqrt(se**2+sys**2)
    replay.append(dict(insertion=r['insertion'],X=r['X'],Y=r['Y'],
                       actual_main_sizes=[n for n,v in values if 6<=n<=11],
                       intercept_error=abs(main-float(r['lin_N6_11'])),
                       error_column_replay_difference=abs(err-float(r['err']))))
assert max(r['intercept_error'] for r in replay)<1e-10
assert max(r['error_column_replay_difference'] for r in replay)<1e-9

missing10=[dict(insertion=r['insertion'],X=r['X'],Y=r['Y']) for r in fits if r.get('N10','')=='']
highmix_any=sum(max(ops[r[s]][n]['sigmaE'] for s in ('X','Y') for n in ops[r[s]])>.05 for r in fits)
highmix_11=sum(max(ops[r[s]].get(11,{}).get('sigmaE',0) for s in ('X','Y'))>.05 for r in fits)

# Cross-check six low-lying routes against the independently archived named table.
named={t['N']:{r['channel']:float(r['value']) for r in t['rows']} for t in remote['named_tables']}
specs=[('phi',{'1_l0#2','5_l0#1'},'phi_phi_S_Gamma2'),
       ('phi',{'5_l0#1','14_l0#1'},'phi_phi_T14_Gamma2'),
       ('S',{'1_l0#2'},'SSS'),('S',{'14_l0#1'},'STT_singlet_insertion'),
       ('T14',{'14_l0#1'},'TTT_trace'),('phi_l2',{'5_l0#1','1_l2#1'},'phi_phi_stress_canonical')]
anchors=[]
for n in range(5,12):
    for ins,keys,label in specs:
        hits=[]
        for row in raw:
            if int(row['N'])!=n or row['insertion']!=ins:continue
            keysrow={f"{row[s+'_rep']}_l{row[s+'_l']}#{row[s+'_mode']}" for s in ('X','Y')}
            if keysrow==keys:hits.append(row)
        if len(hits)==1 and n in named and label in named[n]:
            anchors.append(dict(N=n,channel=label,difference=abs(float(hits[0]['lambda'])-named[n][label])))

tts_S=next(r for r in fits if r['insertion']=='S' and r['X']==r['Y']=='14_l0#1')
tts_T=next(r for r in fits if r['insertion']=='T14' and {r['X'],r['Y']}=={'1_l0#2','14_l0#1'})
tts=dict(S_N11=float(tts_S['N11']),T_N11=float(tts_T['N11']),S_infinity=float(tts_S['lin_N6_11']),
         T_infinity=float(tts_T['lin_N6_11']),S_err=float(tts_S['err']),T_err=float(tts_T['err']))
tts['finite_relative_to_T']=abs(tts['S_N11']-tts['T_N11'])/tts['T_N11']
tts['infinity_relative_to_T']=abs(tts['S_infinity']-tts['T_infinity'])/tts['T_infinity']

summary=dict(scope='audit_only_no_jobs_or_original_tables_changed',date='2026-10-17 Asia/Shanghai',
    conclusions=dict(low_energy_spectrum_ready=True,basic_TTS_missing=False,
                     selected_local_operator_three_point_database_substantial=True,
                     N5_N11_general_scalar_table_finalized=False,all_CFT_three_point_coefficients_complete=False),
    local_phase1=dict(raw_rows=len(raw),raw_rows_by_N=dict(Counter(r['N'] for r in raw)),
                     fit_channels=len(fits),fit_insertions=dict(Counter(r['insertion'] for r in fits)),
                     tracked_by_rank_and_smooth_energy=len(tracked),tracked_is_not_primary_certification=True,
                     missing_N10=missing10,missing_N5=sum(r.get('N5','')=='' for r in fits),
                     fields=list(fits[0]),highmix_channels_any_size=highmix_any,highmix_channels_N11=highmix_11,
                     maximum_tracked_sigmaE=max(z['sigmaE'] for op in tracked for z in ops[op].values()),
                     fit_replay_max_intercept_error=max(r['intercept_error'] for r in replay),
                     fit_replay_max_error_difference=max(r['error_column_replay_difference'] for r in replay),
                     six_anchor_comparisons=len(anchors),six_anchor_max_difference=max(r['difference'] for r in anchors)),
    TTS=tts,old_label_issue=dict(old_key='1_l0#3',old_name="S'",N11_Delta=ops['1_l0#3'][11]['Delta'],
                              expected_label_from_parity_evidence='S_minus',positive_candidate_old_key='1_l0#4',
                              positive_candidate_Delta=ops['1_l0#4'][11]['Delta']),
    remote_general_matrix_coverage=remote['xy_runs'],
    remote_final_files_found_in_scanned_result_analysis_docs_trees=remote['related_final_files'],
    current_producer_stage_summary=live['latest_N5_N11'],
    code_scope=dict(source_scalar_Delta_max=5.0,target_Delta_max=6.6,integer_blocks=['s0_s0','s1_s1','s2_s2'],
                    half_sector_raw_modes=True,S_insertion_only_in_s0_s0=True,rank_max=4,
                    general_CG_representations=['1','5','10','14','30','35','35p','55','81'],
                    unhandled_C2_values_in_matrix_rows=[12,15,20],
                    matching='representation,L,parity,and_Delta_nearest_within_0.02; not eigenvector overlap tracking',
                    early_final_error_fields=['err_fit','route_diff','err_total'],
                    user_latest_promised_fields_not_present_in_local_tables=['err_main','err_with_route'],
                    zero_classifier='max finite-N magnitude < 1e-8; this code predicate alone does not prove an exact zero'),
    minimum_remaining=['N10 xy_blocks extraction using completed 4145/4146/4147 inputs',
                       'port paths and synchronize latest error definitions and intermediate 370-channel data',
                       'join parity, source state IDs, all source/target residuals and KK window coverage',
                       'audit allowed channel coverage versus missing, zero and unsupported representations',
                       'regenerate full N5-N11 final table and verify actual fit-size lists'],
    input_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [LOCAL/'xy_ope_raw_N5-11.csv',
        LOCAL/'xy_ope_extrap_N5-11.csv',LOCAL/'xy_analyze.py',LOCAL/'xy_extract.jl',LOCAL/'scripts/xy_build.py',
        LOCAL/'scripts/xy_final.py',LOCAL/'scripts/xy_blocks.jl',RECEIPTS/'xy_completeness_remote_20261017.json']})
(BASE/'audit.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
(BASE/'fit_replay.json').write_text(json.dumps(replay,indent=2),encoding='utf-8')
print(json.dumps({k:summary[k] for k in ['conclusions','local_phase1','TTS','old_label_issue']},ensure_ascii=True,indent=2))

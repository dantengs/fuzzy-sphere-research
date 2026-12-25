"""Read-only audit of frozen blind artifacts and tracking. Never reads unblind data."""
from pathlib import Path
import hashlib
import itertools
import inspect
import json
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ANALYSIS = HERE.parents[1]
LIVE = ANALYSIS / 'blind_pd_pipeline'
PIN = Path(r'E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025')
BASE = PIN / 'runs/gate090'
DEV = LIVE / 'results/dev_v0.3.5_20261025/v035code_v6cfg'
sys.path.insert(0, str(LIVE))
from blindpd.tracking import hungarian, build_tracks
import blindpd.tracking as tracking

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def maximum_cardinality(C, limit):
    matched = {}
    def visit(i, seen):
        for j in np.where(C[i] <= limit)[0]:
            j = int(j)
            if j in seen:
                continue
            seen.add(j)
            if j not in matched or visit(matched[j], seen):
                matched[j] = i
                return True
        return False
    return sum(visit(i, set()) for i in range(C.shape[0]))

def diagnostics(C, assign, limit=.3, margin=.05):
    accepted = [(i,j) for i,j in assign if C[i,j] <= limit]
    base_cost = sum(C[i,j] for i,j in assign)
    full = len(accepted) == min(C.shape)
    rows = []
    for i,j in accepted:
        local_alt = min(np.min(np.delete(C[i],j), initial=np.inf),
                        np.min(np.delete(C[:,j],i), initial=np.inf))
        A = np.where(C <= limit, C, 1e6)
        A[i,j] = 1e6
        alt = hungarian(A)
        valid = all(A[ii,jj] < 1e6 for ii,jj in alt)
        delta = float(sum(C[ii,jj] for ii,jj in alt) - base_cost) if valid else None
        local = bool(local_alt-C[i,j] < margin)
        global_ambiguous = bool(valid and delta < margin)
        if full and local != global_ambiguous:
            rows.append(dict(i=i,j=j,cost=float(C[i,j]),local_alt=float(local_alt),
                             local_ambiguous=local,assignment_ambiguous=global_ambiguous,
                             alternative_total_cost_delta=delta,C=C.tolist(),assignment=assign,alternative=alt))
    return len(accepted), maximum_cardinality(C,limit), rows

summary = {}
man = json.loads((BASE/'MANIFEST.json').read_text(encoding='utf-8'))
bad = [f for f,h in man['outputs'].items() if sha(BASE/f) != h]
code = {}
for line in (LIVE/'CODE_MANIFEST_v0.3.5.sha256').read_text().splitlines():
    h,f = line.split(None,1)
    if f.startswith(('blindpd/','tests/','cluster/','config/')):
        code[f] = sha(LIVE/f) == h
summary['frozen_manifest_outputs'] = dict(count=len(man['outputs']),mismatches=bad)
summary['live_manifest_check'] = dict(count=len(code),mismatches=[f for f,v in code.items() if not v])
summary['live_vs_snapshot'] = {f:sha(LIVE/f)==sha(PIN/'source_snapshot'/f) for f in man['code']}
same = []; diff = []
for f in man['outputs']:
    (same if sha(BASE/f)==sha(DEV/f) else diff).append(f)
summary['environment_comparison'] = dict(byte_identical=len(same),total=len(same)+len(diff),different=diff)
for name in diff:
    if name.endswith('.csv'):
        a,b = pd.read_csv(BASE/name),pd.read_csv(DEV/name)
        details = []
        for c in a.columns:
            if pd.api.types.is_bool_dtype(a[c]):
                if not a[c].equals(b[c]):
                    details.append(dict(column=c,boolean_difference=True))
            elif pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]):
                delta = np.abs(a[c].to_numpy()-b[c].to_numpy())
                finite = delta[np.isfinite(delta)]
                if len(finite) and finite.max()>0:
                    details.append(dict(column=c,max_abs=float(finite.max())))
            elif not a[c].fillna('<NA>').equals(b[c].fillna('<NA>')):
                details.append(dict(column=c,non_numeric_difference=True))
        summary['environment_comparison'][name]=dict(shape_equal=a.shape==b.shape,differences=details)
raw = pd.read_csv(BASE/'raw_levels_all_copies.csv')
rawdev = pd.read_csv(DEV/'raw_levels_all_copies.csv')
summary['environment_comparison']['raw_class_identical'] = raw.cls.equals(rawdev.cls)
summary['environment_comparison']['w_primary_identical'] = raw.w_primary.equals(rawdev.w_primary)
a,b = pd.read_csv(BASE/'ope_curves.csv'),pd.read_csv(DEV/'ope_curves.csv')
mask=a.iso_model_dominated.fillna('NA')!=b.iso_model_dominated.fillna('NA')
flag=a.loc[mask,['source','route','rank','X_blind_name','Z_blind_name','iso_err_main','iso_model_diff','iso_model_dominated']].copy()
for c in ['iso_err_main','iso_model_diff','iso_model_dominated']:
    flag['dev_'+c]=b.loc[mask,c]
flag.to_csv(HERE/'environment_model_flag_difference.csv',index=False)
summary['environment_comparison']['iso_model_dominated_changes']=int(mask.sum())
a,b=pd.read_csv(BASE/'ope_rows_stageB_exact.csv'),pd.read_csv(DEV/'ope_rows_stageB_exact.csv')
mask=(a.truncation_rel_bound-b.truncation_rel_bound).abs()>1e-4
summary['environment_comparison']['large_abs_relative_bound_differences']=int(mask.sum())
summary['environment_comparison']['large_abs_relative_bound_differences_publishable']=int(a.loc[mask,'publishable'].sum())
summary['environment_comparison']['stageb_publishable_changes']=int((a.publishable!=b.publishable).sum())
summary['environment_comparison']['stageb_contraction_status_changes']=int((a.contraction_status.fillna('NA')!=b.contraction_status.fillna('NA')).sum())

cfg = json.loads((PIN/'config/gate090.json').read_text(encoding='utf-8'))
prim = pd.read_csv(BASE/'primaries_per_N.csv')
points = [dict(N=int(r.N),sector=(int(r.C2),int(r.L),int(r.P)),Delta=float(r.Delta),
               phys_id=r.phys_id,sigma_Delta=float(r.sigma_Delta),kappa=float(r.kappa),
               stable=bool(r.stable_kappa_x3)) for r in prim.itertuples() if r.Delta <= cfg['Delta_max']+.25]
calls = []; original = tracking.hungarian
def observe(C):
    assign = original(C)
    n,maximum,rows = diagnostics(C,assign,**dict(limit=cfg['tracking_rule']['max_jump'],margin=cfg['tracking_rule']['ambiguity_margin']))
    loc=inspect.currentframe().f_back.f_locals
    for r in rows:
        r.update(N=loc['N'],sector=loc['sec'],new_phys_id=loc['new'][r['j']]['phys_id'],
                 previous_phys_id=loc['open_tr'][r['i']]['points'][-1]['phys_id'])
    calls.append(dict(matrix_number=len(calls),shape=list(C.shape),accepted=n,maximum=maximum,
                      ambiguity_differences=rows,C=C.tolist(),assignment=assign))
    return assign
tracking.hungarian = observe
tracks = build_tracks(points,cfg['sizes'],**cfg['tracking_rule'])
tracking.hungarian = original
saved = pd.read_csv(BASE/'primary_tracks.csv').set_index('track_id')
replay_same = all(all(abs(float(saved.loc[t['track_id'],f"Delta_N{p['N']}"])-p['Delta'])<1e-12 for p in t['points']) for t in tracks)
summary['tracking'] = dict(tracks=len(tracks),replay_matches_saved=replay_same,matrices=len(calls),
                           cardinality_loss_matrices=sum(c['accepted']<c['maximum'] for c in calls),
                           ambiguity_disagreements=sum(len(c['ambiguity_differences']) for c in calls))
point2track={p['phys_id']:t['track_id'] for t in tracks for p in t['points']}
ambrows=[r for c in calls for r in c['ambiguity_differences']]
for r in ambrows:
    r['track_id']=point2track[r['new_phys_id']]
pd.DataFrame(ambrows).to_csv(HERE/'tracking_ambiguity_disagreements.csv',index=False)
changedpoints={r['new_phys_id']:r['assignment_ambiguous'] for r in ambrows}
changedtracks=[]
for t in tracks:
    old=any(p['ambiguous'] for p in t['points'])
    new=any(changedpoints.get(p['phys_id'],p['ambiguous']) for p in t['points'])
    if old!=new:
        changedtracks.append(dict(track_id=t['track_id'],old_ambiguous=old,assignment_ambiguous=new))
summary['tracking']['tracks_with_ambiguity_status_difference']=changedtracks
(HERE/'tracking_matrices.json').write_text(json.dumps(calls,indent=2,default=lambda x:x.item()),encoding='utf-8')

# Minimal 1D counterexamples exercise the actual Hungarian function.
counter = None
grid = np.arange(0,13)/10
for r in itertools.combinations(grid,2):
    for c in itertools.combinations(grid,2):
        C=np.abs(np.array(r)[:,None]-np.array(c)[None,:])
        n,maximum,rows=diagnostics(C,original(C))
        if n < maximum:
            counter=dict(predictions=list(r),new=list(c),C=C.tolist(),assignment=original(C),accepted=n,maximum=maximum)
            break
    if counter:
        break
summary['synthetic_threshold_after_assignment']=counter
C=np.array([[0.,.04],[.04,0.]])
summary['synthetic_ambiguity']=dict(C=C.tolist(),diagnostics=diagnostics(C,original(C))[2])
(HERE/'driver_summary.json').write_text(json.dumps(summary,indent=2,default=lambda x:x.item()),encoding='utf-8')
print(json.dumps(summary,indent=2,default=lambda x:x.item()))

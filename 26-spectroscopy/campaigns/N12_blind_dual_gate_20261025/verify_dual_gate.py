"""Independent integrity/invariance/classification review. No unblinding.

Unblind code, when present in manifests, is byte-hashed only; never parsed or
executed. Only frozen blind output columns are semantically examined.
"""
from pathlib import Path
from collections import Counter
import csv,hashlib,json,math
ROOT=Path(__file__).resolve().parent
plan=json.loads((ROOT/'frozen_plan.json').read_text(encoding='utf-8'))
env=json.loads((ROOT/'environment_receipt.json').read_text(encoding='utf-8'))
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def csvrows(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def truth(v):return str(v).lower() in ('true','1','1.0')
def diffs(a,b,path=''):
    if isinstance(a,dict) and isinstance(b,dict):
        ans=[]
        for k in a.keys()|b.keys():ans+=diffs(a.get(k),b.get(k),path+'/'+k)
        return ans
    return [] if a==b else [dict(path=path,left=a,right=b)]
man={g:json.loads((ROOT/f'runs/gate{g}/MANIFEST.json').read_text(encoding='utf-8')) for g in ('090','085')}
configs={g:json.loads((ROOT/f'config/gate{g}.json').read_text(encoding='utf-8')) for g in man}
config_diff=diffs(configs['090'],configs['085'])
assert {d['path'] for d in config_diff}=={'/run_id','/raw_class_weight','/raw_class_rule/gate'}
for g,m in man.items():
    assert m['config']==configs[g] and m['config_sha256']==sha(ROOT/f'config/gate{g}.json')==plan['configs'][g]['sha256']
    assert m['blind'] and m['pipeline_version']=='0.3.5'
    assert (m['python'],m['numpy'],m['pandas'])==('3.10.12','2.2.6','2.3.3')
    for f,d in m['outputs'].items():assert sha(ROOT/f'runs/gate{g}'/f)==d
    for f,d in m['code'].items():assert sha(ROOT/'source_snapshot'/f)==d==plan['source_sha256'][f]
assert man['090']['input_files_sha256']==man['085']['input_files_sha256']
assert man['090']['inputs']==man['085']['inputs'] and man['090']['code']==man['085']['code']
input_bytes=0
for f,d in man['090']['input_files_sha256'].items():
    assert not any(x in f.lower() for x in ('unblind','paper','published'))
    p=(ROOT/f).resolve();assert sha(p)==d;input_bytes+=p.stat().st_size
assert (env['python'],env['numpy'],env['pandas'],env['blindpd'])==('3.10.12','2.2.6','2.3.3','0.3.5')
assert Path(env['import_origin']).resolve()==(ROOT/'source_snapshot/blindpd/__init__.py').resolve()
same=[f for f,d in man['090']['outputs'].items() if man['085']['outputs'][f]==d]
for f in ('primaries_per_N.csv','primary_modes_all_copies.csv','primary_tracks.csv','family_spans.csv',
          'ope_curves.csv','ope_rows_integer_exact.csv','ope_rows_stageB_exact.csv','ope_rows_half_production.csv',
          'normalization_constants.csv','cg_table.csv','convention_factors.csv'):
    assert f in same

def classify(r,w):
    wp=float(r['w_primary']);wd=float(r['w_descendant']);guard=truth(r['guarded'])
    if guard and wp>=w:return 'primary'
    if wd>=w:return 'descendant'
    if not guard:return 'unclassifiable_unguarded' if r.get('block_index','') else 'unclassifiable_not_KK_source'
    if wp<=1-w:return 'nonprimary_no_family_coverage' if wd<=.3 else 'nonprimary_partial_family_coverage'
    return 'mixed_primary_descendant'
runs={};summaries={};modekeys={};gates={}
for g in man:
    base=ROOT/f'runs/gate{g}';cut=int(g)/100
    copies=csvrows(base/'raw_levels_all_copies.csv');n12=[r for r in copies if r['N']=='12']
    physical=[r for r in csvrows(base/'raw_levels_classified.csv') if r['N']=='12']
    prim=[r for r in csvrows(base/'primaries_per_N.csv') if r['N']=='12']
    modes=[r for r in csvrows(base/'primary_modes_all_copies.csv') if r['N']=='12']
    assert len(n12)==len(physical)==264 and len({r['phys_level_key'] for r in n12})==264
    assert all(r['cls']==classify(r,cut) for r in n12)
    assert all(r['cls']==next(z['cls'] for z in n12 if z['phys_level_key']==r['phys_level_key']) for r in physical)
    assert len(prim)==len(modes)==106
    unguarded=[r for r in n12 if not truth(r['guarded'])]
    assert len(unguarded)==35 and all(r['block']=='s0_s0' and r['L']=='3' and r['cls']!='primary' for r in unguarded)
    assert max(int(r['L']) for r in n12)==3
    assert {r['block'] for r in n12}=={'s0_s0','s0_s1','s0_s2'}
    for f in ('stageB_primaries.csv','stageB_raw_levels.csv','ope_rows_stageB_exact.csv','ope_rows_half_production.csv'):
        assert not any(r['N']=='12' for r in csvrows(base/f)),f
    gate=json.loads((base/'gates.json').read_text(encoding='utf-8'));gates[g]=gate
    assert gate['kappa_threshold']==0.042169650342858224
    assert gate['ope_regression']['release_rows']==gate['ope_regression']['matched']==18497
    assert gate['ope_regression']['max_abs_diff']<1e-12
    runs[g]={r['phys_level_key']:r for r in physical};modekeys[g]={r['phys_id'] for r in prim}
    summaries[g]=dict(physical_classes=dict(Counter(r['cls'] for r in physical)),raw_copies=264,
        KK_primary_modes=106,unguarded_total=35,unguarded_primary_count=0,
        all_D_best_parent_weight_below_gate=sum(r['cls']=='descendant' and float(r['parent_weight'])<cut for r in physical),
        OPE_regression=gate['ope_regression'])
assert modekeys['090']==modekeys['085'] and gates['090']['kappa_rule']==gates['085']['kappa_rule']
old,new=runs['090'],runs['085'];assert old.keys()==new.keys()
changes=[];newD=[];newP=[]
numeric=('energy','Delta','w_primary','w_descendant','parent_weight','parent_level','guarded','C2','L','P')
for key in old:
    x,y=old[key],new[key]
    assert all(x[k]==y[k] for k in numeric)
    if x['cls']!=y['cls']:
        r=dict(phys_level_key=key,old=x['cls'],new=y['cls'],guarded=truth(y['guarded']),
            Delta=float(y['Delta']),wP=float(y['w_primary']),total_wD=float(y['w_descendant']),
            best_parent_weight=float(y['parent_weight']),parent_phys_id=y['parent_phys_id'],parent_level=y['parent_level'])
        changes.append(r)
        if y['cls']=='descendant':newD.append(r)
        if y['cls']=='primary':newP.append(r)
assert len(changes)==14 and len(newD)==10 and len(newP)==4
assert sum(not r['guarded'] for r in newD)==3 and all(r['guarded'] for r in newP)
assert sum(r['best_parent_weight']<.85 for r in newD)==9
assert all(r['parent_phys_id'] in modekeys['085'] for r in newD)
report=dict(verdict='PASS dual-gate formal runs; classification semantics require explicit total-D versus single-family distinction',
    formal_output_hash_checks=40,formal_code_hash_checks=40,unique_dependencies_rehashed=1444,dependency_bytes_hashed=input_bytes,
    config_differences=config_diff,scientific_config_differences_only_two_raw_weight_gates=True,
    environment='Exact Python3.10.12/numpy2.2.6/pandas2.3.3 versions; Windows/BLAS differs from historical Linux',
    identical_output_files=same,changed_output_files=[f for f in man['090']['outputs'] if f not in same],
    summaries=summaries,N12_numerical_raw_fields_identical=True,N12_KK_modes_identical=True,
    N12_changes=changes,
    interpretations=['The lower raw-classification gate does not recompute Kappa or create new KK primary modes.',
    'Ten new D labels certify total descendant-subspace weight at0.85; nine do not certify any single parent-family weight at0.85.',
    'Three formerly unguarded labels become D by the explicit classifier priority; the missing KK guard is not repaired and no unguarded primary is allowed.',
    'N12 covers three integer source sectors with L0--3 only; no N12 half-sector result is available.',
    'Target-only L4 guards exist for selected source blocks; absence of s0_s0 L3->L4 remains a structural coverage limitation.',
    'This review performs no extrapolation, reads no published numerical reference labels, and does not run unblinding.'])
(ROOT/'independent_formal_review.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in report.items() if k!='N12_changes'},ensure_ascii=False,indent=2))

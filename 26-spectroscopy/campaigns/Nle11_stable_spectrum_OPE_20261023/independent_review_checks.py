"""Independent checks of frozen identities, semantic suffixes and assignment costs."""
from pathlib import Path
from collections import defaultdict,Counter
import ast,csv,json,hashlib
import numpy as np
from scipy.optimize import linear_sum_assignment
ROOT=Path(__file__).resolve().parent
cat=json.loads((ROOT/'raw_stable_catalogue.json').read_text(encoding='utf-8'))
pid=json.loads((ROOT/'primary_identity_audit.json').read_text(encoding='utf-8'))
tables=json.loads((ROOT/'spectrum_behavior.json').read_text(encoding='utf-8'))
src=Path(cat['audit']['source'])
manifest=json.loads((src/'MANIFEST.json').read_text(encoding='utf-8'))
for name,digest in manifest['outputs'].items():assert hashlib.sha256((src/name).read_bytes()).hexdigest()==digest
with (src/'raw_levels_classified.csv').open(encoding='utf-8-sig',newline='') as f:raw=list(csv.DictReader(f))
raw={r['phys_level_key']:r for r in raw}
primary={r['track_id']:r for r in pid['tracks']}
bysector=defaultdict(lambda:defaultdict(list))
for rr in raw.values():
    r=dict(rr);r['N']=int(r['N']);r['Delta']=float(r['Delta'])
    if r['N'] in range(5,12):bysector[int(r['C2']),int(r['L']),int(r['P'])][r['N']].append(r)
tree=ast.parse((ROOT/'raw_stable_tracking.py').read_text(encoding='utf-8'))
funcs=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ('_assignment','_continue_sector')]
env={'np':np,'SIZES':tuple(range(5,12)),'MAX_JUMP':.3}
exec(compile(ast.Module(body=funcs,type_ignores=[]),'reviewed_functions','exec'),env)
original_assignment=env['_assignment'];calls=0;maxcost=0.
def independent_assignment(cost):
    global calls,maxcost
    ii,jj=linear_sum_assignment(cost);d=dict(zip(map(int,ii),map(int,jj)));val=float(sum(cost[i,j] for i,j in d.items()))
    _,own=original_assignment(cost);maxcost=max(maxcost,abs(val-own));calls+=1
    assert abs(val-own)<1e-10
    return d,val
env['_assignment']=independent_assignment
stored={(e['scheme'],e['from_N'],e['to_N'],e['from_id'],e['to_id']):e for e in cat['audit']['all_edge_diagnostics']}
continuations={};edge_count=0;maxgap=0.
for sec,by_n in bysector.items():
    for tag,reverse,power in [('forward_1/N',False,1.),('forward_1/sqrtN',False,.5),('reverse_1/N',True,1.),('reverse_1/sqrtN',True,.5)]:
        paths,edges=env['_continue_sector'](by_n,reverse,power)
        for path in paths:
            if 11 in path['points']:continuations[tag,path['points'][11]['phys_level_key']]=path
        for e in edges:
            key=(tag,e['from_N'],e['to_N'],e['from_id'],e['to_id'])
            if key in stored:
                z=stored[key];maxgap=max(maxgap,abs(e['alternative_gap']-z['alternative_gap']))
                assert abs(e['alternative_gap']-z['alternative_gap'])<1e-10
                edge_count+=1

early_not_main=0;point_count=0;raw_mode_diff=0.;raw_csv_diff=0.
for r in cat['records']:
    ns=r['Ns'];assert ns==list(range(min(ns),12)) and min(ns) in (5,6,7)
    assert set(map(int,r['values']))==set(ns)
    for tag in ('forward_1/N','forward_1/sqrtN','reverse_1/N','reverse_1/sqrtN'):
        path=continuations[tag,r['raw_ids']['11']]
        for n in ns:assert path['points'][n]['phys_level_key']==r['raw_ids'][str(n)]
        accepted=[e for e in path['edges'] if e['from_N'] in ns and e['to_N'] in ns]
        assert len(accepted)==len(ns)-1 and all(e['cost']<.3 and e['alternative_gap']>.05 for e in accepted)
    for n in ns:
        z=r['points'][str(n)];value=float(raw[z['phys_level_key']]['Delta'])
        assert z['semantic_supported'] and not z['display_only']
        raw_csv_diff=max(raw_csv_diff,abs(value-z['raw_Delta']))
        assert abs(value-z['raw_Delta'])<1e-12 and r['values'][str(n)]==z['raw_Delta'];point_count+=1
        if r['category']=='D':
            pe=z['parent_evidence'];assert pe['strict_parent_proof_passes']
            assert all(q['passes'] and q['parent_weight']>=.9 and q['track_unambiguous'] and q['in_window'] and q['kappa_stable'] for q in pe['proofs'])
            assert primary[r['parent_track']]['accepted_N7_N11']
        elif r['category']=='P':
            pe=z['primary_evidence'];assert pe['accepted_as_P'] and pe['kappa_stable_all_mode_copies']
            raw_mode_diff=max(raw_mode_diff,abs(value-pe['mode_Delta_separate_from_raw']))
            if not r['rep_ambiguous']:assert primary[r['primary_track']]['accepted_N7_N11']
    early_not_main+=sum(int(n) not in ns for n in r['points'])
for sheet in tables['sheets']:
    for row in sheet['rows']:
        r=next(r for r in cat['records'] if r['id']==row[0])
        for n in range(5,12):assert row[7+n-5]==r['values'].get(str(n))
assert tables['strong_PD_count']==115 and tables['uncertain_count']==107
report=dict(verdict='PASS raw/primary identity diagnostics and semantic-suffix display',
 frozen_output_hashes_verified=len(manifest['outputs']),assignment_optimizations_compared_with_SciPy=calls,
 maximum_assignment_objective_difference=maxcost,matching_edge_gaps_replayed=edge_count,maximum_alternative_gap_difference=maxgap,
 retained_tracks=len(cat['records']),categories=dict(Counter(r['category'] for r in cat['records'])),
 usable_raw_values_verified=point_count,display_only_early_values_absent_from_main=early_not_main,
 maximum_original_csv_float_parser_difference=raw_csv_diff,
 all_D_parents_pass_independent_primary_audit=True,all_unique_rep_P_pass_independent_primary_audit=True,
 maximum_displayed_raw_minus_corresponding_mode_Delta=raw_mode_diff,
 caveat='Matching thresholds are operational consistency filters, not statistical confidence or proof of identical cross-N operators. OPE integration reviewed separately.')
opfile=ROOT/'ope_behavior.json'
if opfile.exists():
    op=json.loads(opfile.read_text(encoding='utf-8'))
    candidates=json.loads((ROOT/'ope_identity_candidates.json').read_text(encoding='utf-8'))
    curve_by_id={r['curve_id']:r for r in candidates['curves']}
    rp={r['primary_track']:r for r in cat['records'] if r['category']=='P' and not r['rep_ambiguous'] and primary[r['primary_track']]['accepted_N7_N11']}
    groups=defaultdict(list)
    for c in candidates['curves']:
        if not c['is_normalization_or_identity_control'] and all(c[k] in rp for k in ('X_track','Z_track','insertion_track')):
            groups[c['physical_route_key']].append(c)
    def point_pass(group,n,tol):
        observations=[];found=False
        for c in group:
            p=next((p for p in c['points'] if p['N']==n),None)
            if p is None:continue
            found=True
            for trackkey,statekey in [('X_track','X_state'),('Z_track','Z_state'),('insertion_track','insertion_state')]:
                r=rp[c[trackkey]]
                if n not in r['Ns']:return False
                expected=r['points'][str(n)]['raw_source']['primary_mode_phys_id']
                if p[statekey]['phys_id']!=expected or primary[c[trackkey]]['per_N'][str(n)]['phys_id']!=expected:return False
            if not p['selected_value_replayed'] or p['selected_contraction_status'] not in {'exact_fullQ_integer_raw_window','exact_raw_window','exact_in_saved_span'} or (p['selected_truncation_bound_lambda'] or 0)!=0:return False
            for r in p['source_rows']:
                observations.append((float(r['lambda_blind']),float(r['truncation_bound_lambda'] or 0),c['phase_convention'].startswith('signed') and r['sector'] in ('s0_s0','half')))
        for i,(a,ea,sa) in enumerate(observations):
            for b,eb,sb in observations[:i]:
                threshold=ea+eb+tol*max(1,abs(a),abs(b))
                if abs(abs(a)-abs(b))>threshold:return False
                if sa and sb and abs(a-b)>threshold:return False
        return found
    sensitivity={str(t):sum(all(point_pass(g,n,t) for n in range(7,12)) for g in groups.values()) for t in (1e-8,1e-6,1e-4)}
    assert sensitivity==op['summary']['copy_tolerance_sensitivity']
    retained={k for k,g in groups.items() if all(point_pass(g,n,1e-6) for n in range(7,12))}
    assert retained=={r['physical_route_key'] for r in op['accepted']} and len(retained)==76
    opepoints=0
    for r in op['accepted']:
        c=curve_by_id[r['selected_curve_id']];pts={p['N']:p for p in c['points']}
        assert r['source']==c['source'] and r['phase_convention']==c['phase_convention']
        assert r['Ns']==list(range(min(r['Ns']),12))
        for n in r['Ns']:
            assert point_pass(groups[r['physical_route_key']],n,1e-6)
            assert r['values'][str(n)]==pts[n]['lambda_iso']
            assert r['per_N_row_reference'][str(n)]==pts[n]['selected_row_id'];opepoints+=1
    report.update(verdict='PASS raw identity, semantic suffixes and final OPE integration',
        OPE_identity_supported_groups=len(groups),OPE_retained_channels=len(retained),OPE_fixed_source_values_verified=opepoints,
        OPE_tolerance_sensitivity_independently_reproduced=sensitivity,OPE_signed_retained=sum(r['phase_convention'].startswith('signed') for r in op['accepted']),
        OPE_extra_S_flip=False)
(ROOT/'independent_review_checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))

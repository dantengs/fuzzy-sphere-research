import csv,hashlib,json,math,pathlib,tomllib
from collections import Counter
P=pathlib.Path(__file__).resolve().parent
oldroot=P.parents[1]/'xy_ope_final_20261017'/'inputs'
def read(p):
    with p.open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def key(r):
    return (r['sector'],r['insertion'],int(float(r['rank'])),r['X_label'],int(float(r['X_C2'])),r['Z_label'],int(float(r['Z_C2'])))
out={'query_time_Beijing':'2026-10-17 17:36:38','integer':{},'half':{},'integer11_extension':{},'live':{'4221_10':'RUNNING, half N10; observed L2 183 eigenstates, top Delta7.1595661','4221_11':'PENDING JobArrayTaskLimit'}}
for n in range(5,12):
    d=P/'fullQ'/f'N{n}';r=read(d/'xy_blocks_raw.csv');v=json.loads((d/'validation.json').read_text())
    m=tomllib.loads((d/'run_manifest.toml').read_text());sha=hashlib.sha256((d/'xy_blocks_raw.csv').read_bytes()).hexdigest()
    assert v['status']=='ALL_PASS' and m['status']=='done' and sha==v['sha256']==m['csv_sha256']
    assert len(r)==v['rows']==m['expected_rows']
    assert all(float(x['source_captured_weight'])==1 and float(x['source_discarded_weight'])==0 for x in r)
    old={key(x):x for x in read(oldroot/f'N{n}'/'xy_blocks_raw.csv') if x['sector']!='half'}
    added=[x for x in r if key(x) not in old]
    common=[(x,old[key(x)]) for x in r if key(x) in old]
    maxdiff=max((abs(float(a[k])-float(b[k])) for a,b in common for k in ('me_1','me_2')),default=0)
    item={'rows':len(r),'new_component_rows_vs_old':len(added),'new_by_insertion':dict(Counter(x['insertion'] for x in added)),
          'common_rows':len(common),'old_integer_rows':len(old),'max_common_raw_part_difference':maxdiff,
          'pure_source_controls':v['pure_source_part_controls'],'max_pure_control_difference':v['max_control_difference'],
          'by_insertion':dict(Counter(x['insertion'] for x in r)),'by_sector':dict(Counter(x['sector'] for x in r)),'sha256':sha}
    out['integer'][str(n)]=item
for kind,ns,group in [('half',range(5,10),'half'),('11',range(5,8),'integer11_extension')]:
    for n in ns:
        d=P/'stageB'/kind/f'N{n}';r=read(d/'xy_blocks_raw.csv');v=json.loads((d/'validation.json').read_text())
        m=tomllib.loads((d/'stageB_manifest.toml').read_text());sha=hashlib.sha256((d/'xy_blocks_raw.csv').read_bytes()).hexdigest()
        assert v['status']=='ALL_PASS' and len(r)==v['rows']==m['rows'] and sha==v['sha256']
        assert all(math.isfinite(float(x[k])) for x in r for k in ('me_1','me_2'))
        counts={}
        for rank in range(5):
            rr=[x for x in r if int(x['rank'])==rank]
            xs={x['X_label'] for x in rr};zs={x['Z_label'] for x in rr}
            assert len(rr)==3*len(xs)*len(zs)
            assert {x['insertion'] for x in rr}=={'gamma2','tensorG','singlet'}
            counts[str(rank)]={'rows':len(rr),'sources':len(xs),'targets':len(zs)}
        coverage=read(d/'kk_coverage.csv')
        assert all(int(x['excluded_count'])==0 and not x['missing_L'] for x in coverage)
        ctl=tomllib.loads((d/'raw_current_control.toml').read_text()) if kind=='half' else None
        if ctl:assert ctl['status']=='pass' and ctl['current_P']==1 and abs(ctl['current_Delta']-2)<1e-6
        out[group][str(n)]={'rows':len(r),'by_rank':counts,'KK_coverage':len(coverage),'raw_current_control':ctl,'sha256':sha}
out['totals']={k:sum(x['rows'] for x in out[k].values()) for k in ('integer','half','integer11_extension')}
out['totals']['new_integer_component_rows']=sum(x['new_component_rows_vs_old'] for x in out['integer'].values())
out['totals']['pure_source_controls']=sum(x['pure_source_controls'] for x in out['integer'].values())
out['totals']['max_pure_control_difference']=max(x['max_pure_control_difference'] for x in out['integer'].values())
out['totals']['max_phi_J_control_difference']=max(x['raw_current_control']['absolute_difference'] for x in out['half'].values())
out['totals']['max_current_Delta_error']=max(abs(x['raw_current_control']['current_Delta']-2) for x in out['half'].values())
release=oldroot.parent
catalog=read(release/'tables'/'operator_catalog.csv')
catmap={}
for r in catalog:
    k=(int(r['N']),r['sector'],int(r['L']),r['source_state_id'])
    assert k not in catmap
    catmap[k]=r
mapped=set()
for n in range(5,12):
    for r in read(P/'fullQ'/f'N{n}'/'xy_blocks_raw.csv'):
        x=catmap.get((n,r['sector'],0,r['X_label']))
        z=catmap.get((n,r['sector'],int(r['rank']),r['Z_label']))
        if x is None or z is None:continue # unmapped Casimirs remain in raw export
        assert abs(float(x['Delta'])-float(r['X_Delta']))<1e-7 and abs(float(z['Delta'])-float(r['Z_Delta']))<1e-7
        mapped.add((n,{'gamma2':'phi','tensorG':'T','singlet':'S'}[r['insertion']],r['sector'],x['operator_key'],z['operator_key']))
coverage={};notfilled=[]
for g in read(release/'followup_gap_audit'/'remaining_candidate_values.csv'):
    if g['reason']=='no_shared_saved_sector_component':continue
    sectors=(g['eligible_sectors'] or g['shared_saved_sectors']).split(';')
    ok=any((int(g['N']),g['route'],sec,g['X_operator_key'],g['Z_operator_key']) in mapped for sec in sectors)
    if ok:coverage[g['reason']]=coverage.get(g['reason'],0)+1
    else:notfilled.append(g)
out['old_gap_raw_component_coverage']={'covered_by_reason':coverage,'uncovered_count':len(notfilled),
    'uncovered_rows':notfilled,'limit':'raw matrix-element availability only; not normalized OPE or nonzero-CFT certification'}
(P/'summary.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
print(json.dumps(out,indent=2,ensure_ascii=False))

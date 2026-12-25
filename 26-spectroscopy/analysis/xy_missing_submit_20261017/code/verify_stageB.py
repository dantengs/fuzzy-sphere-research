"""Small stdlib validation of a guarded Stage B component export."""
import csv,hashlib,json,math,pathlib,sys
p=pathlib.Path(sys.argv[1]);f=p/'xy_blocks_raw.csv'
assert (p/'stageB_manifest.toml').is_file(), 'missing successful driver manifest'
with f.open(newline='',encoding='utf-8-sig') as io:rows=list(csv.DictReader(io))
assert rows,'empty StageB OPE export'
keys=['N','sector','insertion','rank','X_label','Z_label']
assert len({tuple(r[k] for k in keys) for r in rows})==len(rows),'duplicate local component key'
for r in rows:
    assert all(math.isfinite(float(r[k])) for k in ('me_1','me_2','X_Delta','Z_Delta','X_K2','Z_K2'))
    assert float(r['X_Delta'])<=5.0+1e-10 and float(r['Z_Delta'])<=6.6+1e-10
    assert r['identity_status']=='exact_local_fullQ_no_cross_sector_identity_claim'
    assert int(float(r['X_P'])) in (-1,1) and int(float(r['Z_P'])) in (-1,1)
with (p/'kk_coverage.csv').open(newline='',encoding='utf-8-sig') as io:coverage=list(csv.DictReader(io))
assert coverage and all(int(r['excluded_count'])==0 and r['missing_L']=='' for r in coverage), 'unguarded KK sources'
r=dict(status='ALL_PASS',rows=len(rows),local_component_identity_only=True,
       sha256=hashlib.sha256(f.read_bytes()).hexdigest(),KK_coverage_rows=len(coverage))
(p/'validation.json').write_text(json.dumps(r,indent=2)+'\n',encoding='utf-8')
print(json.dumps(r))

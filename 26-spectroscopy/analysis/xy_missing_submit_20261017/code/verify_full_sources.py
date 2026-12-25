"""Validate a full-Q export and compare pure-source controls to accepted raw data."""
import csv, hashlib, json, math, pathlib, sys

new_path, old_path = map(pathlib.Path, sys.argv[1:3])
with new_path.open(newline='', encoding='utf-8-sig') as f:
    new = list(csv.DictReader(f))
with old_path.open(newline='', encoding='utf-8-sig') as f:
    old = list(csv.DictReader(f))
keys = ['N','sector','insertion','rank','X_label','X_C2','Z_label','Z_C2']
def key(r):
    return tuple(r[k] if k not in ('N','rank','X_C2','Z_C2') else str(int(float(r[k]))) for k in keys)
assert new, 'empty export'
lookup = {key(r): r for r in new}
assert len(lookup) == len(new), 'duplicate component identity'
for r in new:
    assert float(r['source_discarded_weight']) == 0
    assert float(r['source_captured_weight']) == 1
    assert abs(float(r['source_coeff_norm2'])-1) < 1e-8
    assert float(r['X_Delta']) <= 5+1e-10 and float(r['Z_Delta']) <= 6.6+1e-10
    assert all(math.isfinite(float(r[k])) for k in ('me_1','me_2','X_Delta','Z_Delta'))
controls=[]
for r in old:
    if r['sector'] not in ('s0_s0','s1_s1','s2_s2') or float(r['X_sigmaE']) > 1e-8:
        continue
    n=lookup.get(key(r))
    if n is None:
        continue
    assert abs(float(n['X_Delta'])-float(r['X_Delta'])) < 1e-7
    assert abs(float(n['Z_Delta'])-float(r['Z_Delta'])) < 1e-7
    for k in ('me_1','me_2'):
        err=abs(float(n[k])-float(r[k]))
        assert err <= 1e-7 * max(1,abs(float(r[k]))), (key(r), k, err)
        controls.append(err)
assert len(controls)>=20, f'insufficient pure-source regression controls: {len(controls)}'
result=dict(status='ALL_PASS',rows=len(new),pure_source_part_controls=len(controls),
            max_control_difference=max(controls),sha256=hashlib.sha256(new_path.read_bytes()).hexdigest(),
            source_discarded_weight=0,normalization='raw_separate_parts_no_PH_or_CG_projection')
out=new_path.parent/'validation.json'
out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps(result))

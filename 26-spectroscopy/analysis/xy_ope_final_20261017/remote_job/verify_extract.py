from pathlib import Path
import csv,sys,json,math,hashlib,datetime,collections
source,target=map(Path,sys.argv[1:])
with source.open(newline='') as f: rows=list(csv.DictReader(f))
assert rows
for row in rows:
    assert int(row['N'])==10
    assert 0<=int(row['rank'])<=4
    for key in ('X_C2','X_Delta','X_sigmaE','Z_C2','Z_Delta','Z_sigmaE','me_1','me_2'):
        assert math.isfinite(float(row[key])), (key,row)
    assert float(row['X_Delta'])<=5.0+1e-8
    assert float(row['Z_Delta'])<=6.6+1e-8
    assert float(row['X_sigmaE'])>=0 and float(row['Z_sigmaE'])>=0
assert {int(row['rank']) for row in rows}==set(range(5))
assert {row['insertion'] for row in rows}=={'gamma2','tensorG','singlet'}
assert {row['sector'] for row in rows}=={'s0_s0','s1_s1','s2_s2','half'}
receipt=dict(status='PASS_matrix_export_schema_and_scope',N=10,rows=len(rows),
             by_sector=dict(collections.Counter(r['sector'] for r in rows)),
             by_rank=dict(collections.Counter(r['rank'] for r in rows)),
             by_insertion=dict(collections.Counter(r['insertion'] for r in rows)),
             source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
             completed_at=datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat(),
             scope='matrix export acceptance; CFT primary and independent normalization checks performed in final analysis')
tmp=target.with_suffix('.tmp');tmp.write_text(json.dumps(receipt,indent=2)+'\n');tmp.replace(target)
print(json.dumps(receipt,indent=2))

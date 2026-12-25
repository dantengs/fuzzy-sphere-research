"""Compare committed field replay with forced precision from the audited feature."""
import sys,os,math,json,tempfile
from pathlib import Path
from validation.replay import replay
from frontend.archive import digest,write_json
assert not sys.flags.optimize
d,R,blas=map(lambda s:Path(s).resolve(strict=True),sys.argv[1:])
label=('pilot','pilot_deep','pilot_deeper','base_hot','base_cold','deep_hot','deep_cold','half_hot','half_cold')[int(os.environ['SLURM_ARRAY_TASK_ID'])]
source=d/'audit'/label
result=d/'precision'/(label+'.json')
def load(path):
    return json.loads(path.read_bytes())
stats=load(source/'verified.json')
assert stats['accepted_raw_and_compact'] and stats['point']==label
out=[]
for cid in range(stats['replayed']):
    previous=load(source/f'replay-{cid}.json')
    folder=source/f'chain-{cid}'
    assert previous['archive']==digest(folder/'summary.json')
    before=previous['replay']
    with tempfile.TemporaryDirectory() as tmp:
        data=replay(folder,R/'build/dqcp_cpu_fields',Path(tmp)/'out',spot=R/'build/dqcp_cpu_spot',blas=blas)
    for k in ('source_sha256','decoder_sha256','receipt','sweeps','measurements','final_field_sha256','top'):
        assert before[k]==data[k],k
    assert data['measurement_digests_verified'] and data['receipt']['binary_sha256']==digest(R/'build/dqcp_cpu')
    assert len(data['selected'])==len(before['selected'])>0
    for x,y in zip(before['selected'],data['selected']):
        assert all(x[k]==y[k] for k in x)
        p=y['precision']
        for key,row in p['comparisons'].items():
            assert 0<=row['max_scaled']<1e-9,(label,cid,key,row)
            if key in ('energy','weight','m2'):
                assert 0<=row['archive_scaled']<1e-9,(label,cid,key,row)
    out.append(data)
assert not result.exists()
write_json(result,dict(label=label,n=stats['size'],job=os.environ['SLURM_JOB_ID'],reports=out,snapshot=digest(R/'freeze.sha256')))
print('PASS',label,stats['size'],len(out),sum(len(x['selected']) for x in out))

"""External audit of one point. No sampling or file changes to the raw chain."""
from pathlib import Path
import sys,os,json,tempfile,hashlib
import numpy as np
from frontend import archive,analysis,compact
from validation.replay import replay

N=Path(sys.argv[1]).resolve(strict=True)
R=Path(sys.argv[2]).resolve(strict=True)
blas=Path(sys.argv[3]).resolve(strict=True)
assert not sys.flags.optimize
i=int(os.environ["SLURM_ARRAY_TASK_ID"])
stage='pilot' if i<3 else 'production'
label=('pilot','pilot_deep','pilot_deeper','base_hot','base_cold','deep_hot','deep_cold','half_hot','half_cold')[i]
src=N/stage
pin=N/'pilot.pin' if stage=='pilot' else N/'q.receipt'
assert archive.digest(src/'release/freeze.sha256')==pin.read_text().split()[-1]
spec=json.loads((src/'release/plan.json').read_bytes())
cfg=spec['configs'][label]
folders=[src/'runs'/label/f"chain-{cid}" for cid in range(len(spec['inputs'][label]))]
initial=analysis.analyze(folders)
targets=sorted(set(initial["influence"][k]["top"][0]["chain_id"] for k in ("energy","m2")))
records=[]
exe=R/'build/dqcp_cpu'
out=N/'audit'/label
out.mkdir(parents=True,exist_ok=False)
packed=[]
for cid,folder in enumerate(folders):
    r,a=archive.generation(folder)
    assert r["input_sha256"]==spec["inputs"][label][cid]==archive.digest(folder/'input.bin')
    assert r['binary_sha256']==archive.digest(exe) and r['blas_sha256']==archive.digest(blas)
    log=json.loads((folder/'logs'/(r['attempt']+'.json')).read_bytes())
    assert log['status']=='COMPLETE' and log['snapshot']==pin.read_text().split()[-1]
    dest=out/f'chain-{cid}'
    compact.compact(folder,dest)
    packed.append(dest)
    check=cfg['n']==8 and cid in targets
    with tempfile.TemporaryDirectory() as tmp:
        final=Path(tmp)/'out'
        info=replay(dest,Path(str(exe)+'_fields'),final,spot=Path(str(exe)+'_spot') if check else None,blas=blas if check else None)
    assert info['measurement_digests_verified'] and info['sweeps']==r['sweep']
    assert info['final_field_sha256']==hashlib.sha256(a['fields'].tobytes()).hexdigest()
    assert info['measurements']==r['measurements']==3*cfg['block_length']
    assert a['field_sha256'].shape==(r['measurements'],32)
    assert a['accepted'].shape==(r['sweep'],cfg['slices'])
    assert np.isin(a['accepted'],[0,1]).all()
    assert np.all(a['weight']>0) and np.all(a['weight']<=1)
    rec=dict(cid=cid,sampling_job=log["slurm"]["JOB_ID"],rss_kib=log['max_rss_kib'],node=log['node'],solver=log['solver'],
        replay=info,maxima={name:float(a[name].max()) for name in ('condition','spread','projector_residual','qr_residual')},
        dd=int(a['dd'].sum()),refined=int(a['refined'].sum()),accept=float(a['accept'].mean()),
        collective=float(a['collective_accept'][cfg['warmup']:].mean()),archive=archive.digest(dest/'summary.json'))
    records.append(rec)
    archive.write_json(out/f'replay-{cid}.json',rec)
assert analysis.analyze(packed)==initial
report=dict(point=label,size=cfg['n'],slices=cfg['slices'],dt=cfg['dt'],replayed=len(records),job=os.getenv('SLURM_JOB_ID'),
    accepted_raw_and_compact=True,targets=targets,measurements=initial['measurements'],
    energy=initial['combined']['energy'],m2=initial['combined']['m2'],diagnostics={k:initial[k] for k in ('drift','kish_weight_ess','split_rhat','influence','chains')})
archive.write_json(out/'verified.json',report)
print("PASS",cfg['n'],label,report["job"],len(records),initial['measurements'])

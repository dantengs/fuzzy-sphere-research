"""N=8 main only. Audit IDs and jackknife sensitivity, no raw data export."""
import io,hashlib,json
from pathlib import Path
import numpy as np

root=Path('/nfs/work/researcher/DQCP_PQMC_current_20261211/campaign')
doc=json.loads((root/'points/N8_g1.0/N8_g1.0_main.json').read_bytes())
t=np.array(doc['plan']['taus'])
def coeff(lo,hi):
    m=(t>=lo-1e-10)&(t<=hi+1e-10)
    a=np.where(m,t[m].mean()-t,0.)
    return a/(a@a)
a=coeff(.48,.80)
b=coeff(.84,.96)-a
def evaluate(data):
    u=data.sum(axis=0)
    z=np.log(np.vstack((u,u-data)))@np.stack([a,b]).T
    return z[0], z[1:], np.std(z[1:],axis=0)*np.sqrt(len(data)-1)
def checked(rec):
    p=Path(rec['path'])
    assert root in p.parents
    data=p.read_bytes()
    assert hashlib.sha256(data).hexdigest()==rec['sha256']
    return np.load(io.BytesIO(data),allow_pickle=False)

X=np.empty((1024,len(t)))
for rec in doc['checkpoint_files']:
    i=rec['chain_ids'][0]
    with checked(rec) as z:
        X[i]=sum(z['B%d_channel_current_J'%k][0].real.reshape(-1,4).mean(axis=1) for k in (1,2,3))
ext,loo,se=evaluate(X)
sq=(loo-loo.mean(axis=0))**2
cid=int(np.argmax(sq[:,1]))
reduced,_,reduced_se=evaluate(np.delete(X,cid,axis=0))
rec=next(r for r in doc['checkpoint_files'] if r['chain_ids']==[cid])
with checked(rec) as z:
    w=z['series_weight'][0]
    vx=z['series_current_J_by_lag'][0].real*w[:,None]
    dx=np.log1p(-vx/X.sum(axis=0))@b
    j=int(np.argmax(abs(dx)))
    sweep=int(doc['warmup']+(j+1)*doc['measure_every'])
    worst=int(z['worst_max_condition_sweeps_including_warmup'][0])
    print(json.dumps(dict(N=8,arm='main',chain=cid,measurement_1based=j+1,sweep_including_warmup=sweep,
        worst_condition_sweep=worst,dd_count=int(z['dd_promoted_measurements'][0]),
        delta_tail_minus_full_if_measurement_excluded=float(dx[j]),share=float(sq[cid,1]/sq[:,1].sum()),
        full=ext.tolist(),se=se.tolist(),without_chain=reduced.tolist(),without_chain_se=reduced_se.tolist())))


"""Read-only streaming reduction. No ED inputs or checkpoint export."""
from pathlib import Path
import json,hashlib,io
import numpy as np

stage=Path('/nfs/work/researcher/DQCP_PQMC_20261211_so5_v2/campaigns/stage1_ed_closure_20261211/points')
cur=Path('/nfs/work/researcher/DQCP_PQMC_current_20261211')
def reduce_arm(n,arm,family):
    tag='N%d_g1.0'%n
    root=stage if family=='stage' else cur/('campaign' if n==8 else 'recovery9755/merged')/'points'
    manifest=root/tag/(tag+'_'+arm+'.json')
    buf=manifest.read_bytes()
    d=json.loads(buf)
    p=d['plan']
    t=np.asarray(p['taus'])
    assert p['g']==d['g']==1 and d['N']==n and d['block_length']==120
    assert np.allclose(t,.04*np.arange(len(t)))
    pairs=np.array(p['pairs']).reshape(len(t),4,2)
    assert np.allclose(np.diff(pairs,axis=2)[:,:,0]*d['dt'],t[:,None])
    assert np.allclose(pairs.sum(axis=2).mean(axis=1),d['slices'])
    keys=['phi_perp','dJ','tensor_T','dT','dphi','ddphi','current_J'] if family=='stage' else ['current_J']
    count=len(d['completed_chain_ids'])
    a=np.empty((count,len(keys),len(t),4))
    ids=[]
    for rec in d['checkpoint_files']:
        f=Path(rec['path'])
        assert root.parent in f.parents
        ix=rec['chain_ids']
        ids.extend(ix)
        if family=='stage':
            h=hashlib.sha256()
            with f.open('rb') as fp:
                for b in iter(lambda:fp.read(2**22),b''):h.update(b)
            inp=f
        else:
            data=f.read_bytes()
            h=hashlib.sha256(data)
            inp=io.BytesIO(data)
        assert h.hexdigest()==rec['sha256']
        with np.load(inp,allow_pickle=False) as z:
            assert z['chain_ids'].tolist()==ix
            for b in (1,2,3):
                assert (z[f'B{b}_count']==120).all() and (z[f'B{b}_weight_numerator'].real>0).all()
            for i,k in enumerate(keys):
                x=sum(z[f'B{b}_channel_{k}'].real for b in (1,2,3))
                a[ix,i]=x.reshape(len(ix),len(t),4)
    assert sorted(ids)==sorted(d['completed_chain_ids'])==list(range(count)) and np.isfinite(a).all()
    size=8 if family=='stage' else 16
    assert count%size==0
    def bins(x):return x.reshape(-1,size,len(t)).sum(axis=1).tolist()
    for i,k in enumerate(keys):
        x=a[:,i].mean(axis=2)
        mid=a[:,i,:,1:3].mean(axis=2)
        # Centered second moment sums on individual independent chains.
        u=x-x.mean(axis=0)
        r=dict(N=n,arm=arm,family=family,manifest=hashlib.sha256(buf).hexdigest(),n=count,planned=len(d['planned_chain_ids']),
               ch=k,t=t.tolist(),dt=d['dt'],theta=d['theta'],bin_size=size,bins=bins(x),mid=bins(mid),
               M2=(u.T@u).tolist(),base=p['multiplet_fit_window' if family=='stage' else 'current_fit_window'])
        print(json.dumps(r,allow_nan=False,separators=(',',':')),flush=True)
for N,arm in [(12,'main'),(12,'init_zeros'),(12,'theta_deep'),(8,'main')]:reduce_arm(N,arm,'stage')
for N in [12,8]:
    for arm in ['main','dt_half','theta_deep']:reduce_arm(N,arm,'current')


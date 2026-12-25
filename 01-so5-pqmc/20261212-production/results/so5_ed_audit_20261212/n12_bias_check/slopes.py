"""Read only. No ED table or target energy used. Output ensemble estimates and covariances only."""
import json,hashlib
from pathlib import Path
import numpy as np
root=Path('/nfs/work/researcher/DQCP_PQMC_20261211_so5_v2/campaigns/stage1_ed_closure_20261211/points/N12_g1.0')
names=['phi_perp','dJ','tensor_T','dT','current_J','dphi','ddphi']

def sums(x):
    u=x.sum(axis=0,keepdims=True)
    return np.concatenate([u,u-x],axis=0)
def fit(data,t,ix):
    x=t[ix]
    x=x-x.mean()
    assert (data[:,:,ix]>0).all()
    return -(np.log(data[:,:,ix])@x)/(x@x)
def summary(v):
    n=len(v)-1
    C=(n-1)*np.cov(v[1:].T,bias=True)
    ss=(v[1:]-v[1:].mean(axis=0))**2
    return dict(mean=v[0].tolist(),se=np.sqrt(np.diag(C)).tolist(),cov=C.tolist(),
                largest_chain_share=(ss.max(axis=0)/ss.sum(axis=0)).tolist())
def check(arm):
    path=root/('N12_g1.0_'+arm+'.json')
    d=json.loads(path.read_bytes())
    p=d['plan']
    t=np.asarray(p['taus'])
    assert d['g']==p['g']==1. and p['dt']==0.04
    lags=np.diff(p['pairs'],axis=1).ravel()
    assert np.allclose(lags*.04,np.repeat(t,4))
    acc=[]; ids=[]; ws=[]; energy=[]; m2=[]
    for rec in d['checkpoint_files']:
        f=Path(rec['path'])
        assert root in f.parents
        # Original checkpoint digests were fully verified in stage_audit.py.
        with np.load(f,allow_pickle=False) as z:
            assert z['chain_ids'].tolist()==rec['chain_ids']
            ids+=rec['chain_ids']
            def blocks(key):
                return np.stack([z['B%d_'%i+key].real for i in (1,2,3)],axis=1)
            w=blocks('weight_numerator')
            assert (w>0).all() and (blocks('count')==120).all()
            ws.append(w)
            energy.append(blocks('channel_energy'))
            m2.append(blocks('channel_m2'))
            parts=np.stack([blocks('channel_'+key) for key in names],axis=2)
            acc.append(parts.reshape(len(w),3,len(names),len(t),4).mean(axis=-1))
    assert ids==d['completed_chain_ids']==d['planned_chain_ids']==list(range(len(ids)))
    w=np.concatenate(ws)
    A=np.concatenate(acc)
    assert np.isfinite(A).all()
    # No reference to archived fit summaries. Reconstruct the complete ratio of sums.
    x=sums(A.sum(axis=1))/sums(w.sum(axis=1))[:,None,None]
    ix=np.where((t>=p['multiplet_fit_window'][0]-1e-8)&(t<=p['multiplet_fit_window'][1]+1e-8))[0]
    assert len(ix)==12 and np.allclose(t[ix[[0,-1]]],[.28,.72])
    l=np.where((t>=.6-1.e-8)&(t<=1.+1.e-8))[0]
    old=fit(x,t,ix)
    late=fit(x,t,l)
    left=fit(x,t,ix[:6]); right=fit(x,t,ix[6:])
    blockslopes=[fit(sums(A[:,b])/sums(w[:,b])[:,None,None],t,ix) for b in range(3)]
    # Fixed lower limit scan with a single common end. No optimum selected.
    scan={str(round(t[i],2)):summary(fit(x,t,np.arange(i,len(t)))) for i in range(7,19,2)}
    E=sums(np.concatenate(energy).sum(axis=1))/sums(w.sum(axis=1))
    M=sums(np.concatenate(m2).sum(axis=1))/sums(w.sum(axis=1))
    result=dict(arm=arm,manifest_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        n=len(ids),names=names+['energy','m2'],old=summary(np.column_stack((old,E,M))),
        late=summary(np.column_stack((late,E,M))),earlier_half=summary(left),later_half=summary(right),
        half_shift=summary(right-left),window_shift=summary(late-old),block_shift=summary(blockslopes[-1]-blockslopes[0]),
        fixed_end_scan=scan)
    print(json.dumps(result,allow_nan=False),flush=True)
for arm in ['main','init_zeros','theta_deep']:
    check(arm)


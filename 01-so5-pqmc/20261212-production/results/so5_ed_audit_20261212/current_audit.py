"""Read-only single-process review of six archived current arms. Prints aggregate statistics only."""
import json, io, hashlib
from pathlib import Path
import numpy as np

root = Path('/nfs/work/researcher/DQCP_PQMC_current_20261211')
arms = ['main','dt_half','theta_deep']

def loo(x):
    total = x.sum(axis=0)
    return np.vstack([total, total-x])

def desc(x):
    n = len(x)-1
    err = np.std(x[1:])*np.sqrt(n-1)
    return dict(val=float(x[0]), se=float(err), max_loo=float(np.max(abs(x[1:]-x[0]))))

def fit_coeff(t,ids):
    dt = t[ids] - np.mean(t[ids])
    a = np.zeros_like(t)
    a[ids] = -dt/(dt@dt)
    return a

def test_arm(n,arm,record):
    mp = Path(record['manifest'])
    assert root in mp.parents
    buf = mp.read_bytes()
    assert hashlib.sha256(buf).hexdigest()==record['manifest_sha256']
    d = json.loads(buf)
    p = d['plan']
    N = 1024 if n==8 else 1536
    assert sorted(d['completed_chain_ids'])==sorted(d['planned_chain_ids'])==list(range(N))
    assert len(d['checkpoint_files'])==N
    t = np.array(p['taus'])
    c = np.array(record['curve'])
    lo,hi = p['current_fit_window']
    idx = np.where((t>=lo-1e-10)&(t<=hi+1e-10))[0]
    h = len(idx)//2
    old = [0.24,0.60] if n==8 else [0.28,0.72]
    windows = dict(registered=idx, early=idx[:h],late=idx[-h:],tail=np.arange(idx[-1]+1,idx[-1]+1+h),
                   old=np.where((t>=old[0]-1e-10)&(t<=old[1]+1e-10))[0])
    a = {k:fit_coeff(t,v) for k,v in windows.items()}
    # The weight denominator drops out for a slope with a free intercept.
    kernels = np.stack([a['registered'],a['late']-a['early'],a['tail']-a['registered']])
    block = d['block_length']
    assert block==120 and p['n_anchors']==4
    steps=np.diff(p['pairs'],axis=1).ravel()
    assert np.allclose(steps*p['dt'], np.repeat(t,4))
    num = np.zeros((N,3,len(t)),complex)
    w = np.zeros((N,3))
    ss, mx = np.zeros(3),np.zeros(3)
    hits = np.zeros((3,len(t)))
    seen = set()
    dd = 0
    max_error = 0.
    for i,cp in enumerate(d['checkpoint_files']):
        path = Path(cp['path'])
        assert root in path.parents
        data = path.read_bytes()
        assert hashlib.sha256(data).hexdigest()==cp['sha256']==record['checkpoint_hashes'][i]
        cid = cp['chain_ids'][0]
        assert cid not in seen and 0<=cid<N
        seen.add(cid)
        with np.load(io.BytesIO(data),allow_pickle=False) as z:
            assert z['chain_ids'].tolist()==[cid]
            weights=z['series_weight'][0]
            series=z['series_current_J_by_lag'][0]
            assert np.isfinite(weights).all() and (weights>0).all() and np.isfinite(series).all()
            assert weights.shape==(360,) and series.shape==(360,len(t))
            obs=series * weights[:,None]
            num[cid]=obs.reshape(3,block,-1).sum(axis=1)
            w[cid]=weights.reshape(3,block).sum(axis=1)
            dd+=int(z['dd_promoted_measurements'][0])
            for b in range(3):
                prefix='B%d_'%(b+1)
                assert z[prefix+'count'].tolist()==[block]
                assert abs(z[prefix+'weight_numerator'][0]-w[cid,b]) < 1.e-10
                ref=z[prefix+'channel_current_J'].reshape(-1,4).mean(axis=1)
                scale=np.maximum(abs(ref),1.)
                max_error=max(max_error,float(np.max(abs(num[cid,b]-ref)/scale)))
            # First-order effect on the three slope statistics. No observation is dropped.
            inf=((obs.real-weights[:,None]*c)/c) @ kernels.T
            ss += (inf**2).sum(axis=0)
            peaks = np.argmax(abs(inf),axis=0)
            vals = abs(inf[peaks,np.arange(3)])
            bigger=vals>mx
            hits[bigger]=obs.real[peaks[bigger]]
            mx=np.maximum(mx,vals)
    total = num.sum(axis=1).real
    rc = num.sum(axis=(0,1))/w.sum()
    assert np.max(abs(rc.real-c))<1e-10 and max_error<1e-9
    logs=np.log(loo(total))
    estimates={k:logs@coef for k,coef in a.items()}
    for k,i,j in [('new_old','registered','old'),('late_early','late','early'),('tail_full','tail','registered')]:
        estimates[k]=estimates[i]-estimates[j]
    part = [np.log(loo(num[:,i].real))@a['registered'] for i in range(3)]
    estimates.update(B1=part[0],B2=part[1],B3=part[2],drift=part[2]-part[0],drift32=part[2]-part[1])
    assert np.isfinite(np.stack(list(estimates.values()))).all()
    out = {k:desc(x) for k,x in estimates.items()}
    out['verified']=len(seen)
    out['dd_count']=dd
    out['max_block_error']=max_error
    out['max_curve_diff']=float(abs(rc.real-c).max())
    out['max_abs_imag']=float(abs(rc.imag).max())
    out['top_measurement_linear_share']=(mx**2/ss).tolist()
    out['shift_without_top_measurement']=(np.log1p(-hits/total.sum(axis=0))*kernels).sum(axis=1).tolist()
    out['max_chain_jk_share']={}
    for key in ('registered','late_early','tail_full','drift'):
        u=estimates[key][1:]
        v=(u-u.mean())**2
        out['max_chain_jk_share'][key]=float(v.max()/v.sum())
    if n==12 and arm=='main':
        out['shift_without_367']=float(estimates['registered'][368]-estimates['registered'][0])
    if n==12 and arm=='dt_half':
        group = np.array(['snapshot' in x['origin'] for x in sorted(d['checkpoint_files'],key=lambda x:x['chain_ids'][0])])
        for name,mask in [('before_move',group),('after_move',~group)]:
            out[name]=dict(chains=int(mask.sum()),**desc(np.log(loo(total[mask]))@a['registered']))
    return out

if __name__=='__main__':
    for n in (8,12):
        base = root/('campaign' if n==8 else 'recovery9755/merged')
        report=json.loads((base/('reports/N%d_g1.0_current.json'%n)).read_bytes())
        for arm in arms:
            ans=test_arm(n,arm,report['records'][arm])
            print(json.dumps(dict(N=n,arm=arm,**ans),allow_nan=False),flush=True)


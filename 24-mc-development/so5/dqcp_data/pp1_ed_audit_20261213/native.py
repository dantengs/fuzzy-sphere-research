"""Post-hoc, every PP1 native channel, no reference spectrum access here.
Run from dqcp_standalone with PYTHONPATH=. under WSL. Require a fresh output directory.
"""
import csv, hashlib, json, sys
from pathlib import Path
import numpy as np
from frontend import analysis, plateau

root, out = map(Path, sys.argv[1:])
out.mkdir(exist_ok=False)
def read_pin(name, pin):
    b=(root/name).read_bytes()
    assert hashlib.sha256(b).hexdigest()==pin
    return json.loads(b)
plan=read_pin("plan.json","1a1e27a399868ff320bbe1a6815ee8d54d7ab9b7f639bdfd038f3e01740642e1")
seal=read_pin("seal.json","9c4e2f1c26ecd47a1343a48701722b28bb967658afc9655a827150d36afc0d0f")
rows=[]
def stat(v):
    m=len(v)-1
    failed=int((~np.isfinite(v[1:])).sum())
    return dict(mean=v[0] if np.isfinite(v[0]) else None,
                se=np.std(v[1:])*np.sqrt(m-1) if np.isfinite(v).all() else None,
                failed_deletions=failed)
def folds(data):
    # Center, then delete one whole chain. Rebuild each weighted ratio.
    def tot(k):
        x=np.stack([sum(b[k] for b in d[2].values()) for d in data])
        return np.concatenate([x.sum(0,keepdims=True),x.sum(0)-x])
    w=tot('weight')
    def get(k):
        x=tot(k)
        return x/w.reshape((-1,)+(1,)*(x.ndim-1))
    s=get('spin')
    names='phi_perp dphi ddphi current_J dJ phi_para tensor_T dT'.split()
    curves={k:s[:,:,i] for i,k in enumerate(names)}
    # Centered endpoints, one-point axes indexed from slice 176 to 208.
    j=np.arange(17)
    p=get('spin_one')[:,:,5]
    curves['phi_para']=s[:,:,5]-p[:,16+j]*p[:,16-j]
    p=get('singlet_one')
    t=get('singlet_two')
    cfg=data[0][0]['config']
    for i,k in enumerate(cfg['relatives']):
        curves[f'singlet_{k}']=t[:,:,i,i]-p[:,16+j,i]*p[:,16-j,i]
    check=plateau._curves(data,cfg)
    assert set(check)==set(curves)
    for k,u in curves.items():
        np.testing.assert_allclose(u,check[k],atol=1e-9,rtol=1e-10)
    return curves,{k:get(k)[:,0] for k in ('energy','m2')}
for n in (8,12):
    pt=plan['points'][str(n)]
    cfg=pt['config']
    assert cfg['n']==n and cfg['g']==1 and cfg['dt']==.04 and cfg['slices']==384
    assert cfg['pairs']==[[192-j,192+j] for j in range(17)]
    chains=analysis._checked([analysis._load(root/'runs'/f'n{n}-{i:04d}') for i in range(384)])
    assert [c[1] for c in chains]==[r['chain'] for r in seal['chains'][str(n)]]
    assert chains[0][0]['config']==cfg
    assert sorted(pt['train']+pt['hold'])==list(range(384))
    for label,group in [('all',chains),('hold',[chains[i] for i in sorted(pt['hold'])])]:
        obs,scalar=folds(group)
        raw={}
        for k,x in {**scalar,**obs}.items():
            raw[k]=x
            tag=dict(n=n,sample=label,count=len(group),channel=k)
            if x.ndim==1:
                rows.append(dict(**tag,window='static',tau_lo=None,tau_hi=None,min_snr=None,**stat(x.real)))
                continue
            signal=x[0].real/(np.std(x[1:].real,axis=0)*np.sqrt(len(group)-1))
            slopes=[]
            for a in range(1,13):
                y=x[:,a:a+5].real
                valid=(y>0).all(1)
                v=np.full(len(y),np.nan)
                v[valid]=-np.log(y[valid])@np.arange(-2.,3.)/.8
                slopes.append(v)
                rows.append(dict(**tag,window=a,tau_lo=.08*a,tau_hi=.08*(a+4),
                                 min_snr=signal[a:a+5].min(),**stat(v)))
            raw[k+'_slopes']=np.stack(slopes,axis=1)
            rows.append(dict(**tag,window='late-early',tau_lo=None,tau_hi=None,min_snr=None,
                             **stat(slopes[-1]-slopes[0])))
        np.savez_compressed(out/f'n{n}_{label}.npz',**raw)
    print(n,len(chains),'checked')
with (out/'native.csv').open('x',newline='') as f:
    w=csv.DictWriter(f,list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print(len(rows),'rows')

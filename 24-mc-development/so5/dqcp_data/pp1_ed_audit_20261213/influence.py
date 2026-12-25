"""Whole-chain energy stability and time-block contrasts, no chain removal in main estimates."""
import sys,json
from pathlib import Path
import numpy as np
from frontend import analysis
root,folder=map(Path,sys.argv[1:])
seal=json.loads((root/'seal.json').read_bytes())
def ratio(x,w):
    return np.r_[x.sum()/w.sum(),(x.sum()-x)/(w.sum()-w)]
def summary(v):
    s=(v[1:]-v[1:].mean())**2
    return dict(center=v[0],se=s.sum()**.5*((len(v)-2)/(len(v)-1))**.5,
                loo_min=v[1:].min(),loo_max=v[1:].max(),top_chain=int(s.argmax()),top_share=s.max()/s.sum())
result={}
for n in (8,12):
    obs=[]
    for i in range(384):
        _,source,_,rec=analysis._load(root/'runs'/f'n{n}-{i:04d}')
        assert source==seal['chains'][str(n)][i]['chain']
        obs.append(np.stack([rec[k].real for k in ('weight','energy','m2')]))
    w,e,m=np.stack(obs).transpose(1,0,2)
    result[n]={}
    with np.load(folder/f'n{n}_all.npz') as f:
        for k,x in [('energy',e),('m2',m)]:
            r=ratio((w*x).sum(1),w.sum(1))
            np.testing.assert_allclose(r,f[k].real,rtol=1e-12)
            h2=(w*(x-r[0]))**2
            b=[ratio((w[:,i:i+96]*x[:,i:i+96]).sum(1),w[:,i:i+96].sum(1)) for i in (0,96,192)]
            result[n][k]=dict(full=summary(r),last_minus_first=summary(b[2]-b[0]),
                block_means=[a[0] for a in b],top_observation_share=h2.max()/h2.sum(),
                top_observation=list(map(int,np.unravel_index(h2.argmax(),h2.shape))),raw_at_top=x.ravel()[h2.argmax()])
with (folder/'influence.json').open('x') as f:
    json.dump(result,f,indent=2)
print(json.dumps(result,indent=1))

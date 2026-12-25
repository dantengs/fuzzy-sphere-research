"""One prespecified repeat of the n=4 Casimir diagnostic at half time step.
Keep the original result separately. The ED values do not enter sampling.
"""
import flavor as f
from direct import OUT,G,np,estimate,QuadratureStrang2,THETAS
import json,hashlib

def main():
    n=4
    f.ROOT=2026121321
    f.DT=.02
    f.POP=384
    repeats=64
    p=QuadratureStrang2(n,G,f.DT,backend='numba')
    raw=np.stack([f.sample(p,k) for k in range(repeats)])
    assert np.isfinite(raw).all() and np.array_equal(raw[0],f.sample(p,0))
    result,se=estimate(raw)
    data=dict(n=n,g=G,theta=THETAS,dt=f.DT,root=f.ROOT,batches=repeats,walkers=f.POP,
              sha256={s:hashlib.sha256((OUT/s).read_bytes()).hexdigest() for s in ['direct.py','flavor.py','replicate.py']},
              values=result[:,:2].tolist(),se=se[:,:2].tolist(),raw=raw.tolist())
    (OUT/'repeat_flavor_n4.json').write_text(json.dumps(data,allow_nan=False,indent=1),encoding='utf-8')
    print('C2',result[:,:2],'SE',se[:,:2],sep='\n')
if __name__=='__main__':
    main()

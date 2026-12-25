"""Native solver, four-anchor OLS. Compare absolute curves and energies, with no GEVP."""
from pathlib import Path
import hashlib,json,sys
import numpy as np
from paired import CHANNELS,estimate,ols,stream
D=Path(__file__).resolve().parent
old=json.loads((D/'historical/historical.json').read_text())

def check(n,prefix='base'):
    path=D/f'{prefix}{n}.npz'
    info=json.loads(path.with_suffix('.json').read_text())
    plan=json.loads((D/f'n{n}.json').read_text())
    assert hashlib.sha256(path.read_bytes()).hexdigest()==info['sha256'] and info['study']==plan
    cfg=plan['config']
    with np.load(path,allow_pickle=False) as z: a=dict(z)
    k=len(a['id'])
    w=a['weight'].sum(axis=1)
    assert np.array_equal(a['id'],np.arange(k)) and k==plan['train']+plan['test']
    for key in ('streams','trajectory','checkpoint','run'):
        assert len(np.unique(a[key]))==k
    assert np.array_equal(a['streams'],[stream(cfg['root_seed'],cfg['task_id'],i) for i in range(k)])
    assert a['field_sha256'].shape==(k,360,32) and np.all(w>0)
    out=dict(sha256=info['sha256'],n=k,measurements=k*360,avg_weight=w.mean()/360,
             ess_weight=w.sum()**2/(w@w),ess_weight_per_measurement=w.sum()**2/a['w2'].sum(),
             accept=a['accept'].mean(),max_weight_fraction=w.max()/w.sum(),
             cpu_h=a['cpu'].sum()/3600,wall_range=np.percentile(a['wall'],[0,50,100]).tolist(),
             channels={})
    def ratio(x,b=slice(None)):
        y=x[:,b].real.sum(axis=1)
        weights=a['weight'][:,b].sum(axis=1)
        def delete(v): return np.concatenate((v.sum(axis=0,keepdims=True),v.sum(axis=0)-v))
        return delete(y)/delete(weights).reshape([-1]+[1]*(y.ndim-1))
    for name in ('energy','m2'):
        out[name]=estimate(ratio(a[name]),a['id'])
        out[name+'_drift']=estimate(ratio(a[name],slice(2,3))-ratio(a[name],slice(0,1)),a['id'])
    for name in CHANNELS:
        ref=old[str(n)]['channels'][name]
        x=a['native_'+name]
        y=ratio(x)
        t=np.array(ref['curve']['taus'])
        se=np.sqrt((k-1)/k*((y[1:]-y[1:].mean(axis=0))**2).sum(axis=0))
        z=(y[0]-ref['curve']['values'])/np.hypot(se,ref['curve']['se'])
        obj=dict(taus=t.tolist(),values=y[0].tolist(),se=se.tolist(),z=z.tolist(),
                 max_abs_z=abs(z).max(),largest_at=t[abs(z).argmax()])
        for key in ('original','delayed'):
            lo,hi=ref[key]['window']
            sel=(t>=lo-1.e-10)&(t<=hi+1.e-10)
            def fit(b):
                return ols(t,ratio(x,b),sel)
            obj[key]=estimate(fit(slice(None)),a['id'],ref=ref[key]['ols'])
            obj[key+'_drift']=estimate(fit(slice(2,3))-fit(slice(0,1)),a['id'])
        out['channels'][name]=obj
        v=obj['original']
        print(name,*(round(q,5) for q in (v['value'],v['se'],v['z_vs_historical'],obj['original_drift']['z_zero'],obj['max_abs_z'])))
    print(n,k,round(out['ess_weight'],2),out['wall_range'],out['energy_drift']['z_zero'],out['m2_drift']['z_zero'])
    return out

if __name__=='__main__':
    for arg in sys.argv[1:]:
        result=check(int(arg))
        (D/f'baseline{arg}.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')

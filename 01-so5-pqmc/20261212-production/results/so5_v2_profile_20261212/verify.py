"""Recheck the downloaded frozen/profiled and experimental chains with NumPy only."""
from pathlib import Path
from hashlib import sha256
import json
import sys
import numpy as np

root=Path(__file__).resolve().parent
prior=root.parent/'so5_v2_native_cluster_20261211'/'release'/'full'
tol=1e-9
params=('n','replica','chain_ids','seed','task_id','slices','pair_count','warmup','block_length',
        'measure_every','total_sweeps','measurements','source_sha256','library_sha256',
        'backend','bridge','green','host','python','numpy')
exact={'final_fields','final_step','collective_step','slice_steps','series_accept'}
variants=['current','sampler','both','guard','repeat','mean','rep_mean']
def js(p):
    return json.loads(p.read_text())
def dump(p,x):
    p.write_text(json.dumps(x,allow_nan=False,indent=2)+'\n')
def sha(p):
    return sha256(p.read_bytes()).hexdigest()
def paths(i):
    sub=Path('N%d_r%d'%((8,12)[i%2],i//2))/'greens'
    case=f'case{i}'
    return {'old':prior/sub,'profile':root/'full'/sub,
            **{mode:root/'paired'/case/mode/sub for mode in variants[:3]},
            'guard':root/'guarded'/case/'both'/sub,'repeat':root/'guard_comparison'/case/'both'/sub,
            'mean':root/'mean'/case/'both'/sub,'rep_mean':root/'mean_comparison'/case/'both'/sub}
def check_files(folder,mode,ref):
    meta=js(folder/'timing.json')
    if any(meta[k]!=ref[k] for k in params):
        raise ValueError('different plans or build '+str(folder))
    assert all(b['num_threads']==1 for b in meta['blas'])
    assert len(meta['cpu'])==1
    assert meta['dd_chain_measurements']==ref['dd_chain_measurements']
    if mode in variants:
        t=js(folder/'trial.json')
        for f,v in t['sources'].items():
            if f.endswith('.py'):
                assert sha(root/f)==v
        assert t['comparison']['passed']
        assert t['calls']['warmup']+t['calls']['production']==meta['total_sweeps']
        assert t['calls']['measure']==meta['measurements']==360
        assert sha(folder/'extra.npz')==t['extra_sha256']
        with np.load(folder/'extra.npz') as x:
            assert len(x.files)==12
            m=[x[k].shape for k in x if k.startswith('M_')]
            assert len(m)==8 and sum(shape[3] for shape in m)==22
            assert all(shape[:3]==(360,len(meta['chain_ids']),meta['pair_count']) for shape in m)
            assert x['collective_accept'].shape==(meta['total_sweeps'],len(meta['chain_ids']))
    for name in ('checkpoint','trace'):
        if sha(folder/(name+'.npz'))!=meta[name+'_sha256']:
            raise ValueError('bad raw digest '+str(folder))
    return meta
def compare(a,b,include_extra=True,strict=False):
    results={}
    for kind in (('checkpoint','trace','extra') if include_extra else ('checkpoint','trace')):
        with np.load(a/(kind+'.npz')) as x, np.load(b/(kind+'.npz')) as y:
            assert set(x.files)==set(y.files)
            for k in x.files:
                if k.startswith('worst_') and not strict:
                    continue
                u,v=x[k],y[k]
                assert u.shape==v.shape and u.dtype==v.dtype and np.isfinite(u).all() and np.isfinite(v).all()
                same=bool(np.array_equal(u,v))
                required=strict or k in exact or u.dtype.kind in 'iub'
                if same:
                    scaled=diff=0.
                else:
                    if u.dtype.kind in 'iub':
                        u,v=u.astype(float),v.astype(float)
                    delta=np.abs(u-v)
                    diff=float(delta.max())
                    scaled=float((delta/np.maximum(1.,np.maximum(abs(u),abs(v)))).max())
                results[kind+'/'+k]=dict(exact=same,required=required,max_abs=diff,max_scaled=scaled,
                       passed=same or (not required and scaled<=tol))
    keys=list(results)
    return dict(arrays=len(results),exact=sum(v['exact'] for v in results.values()),
        max_scaled=max((v['max_scaled'],k) for k,v in results.items()),
        max_abs=max((v['max_abs'],k) for k,v in results.items()),
        passed=all(v['passed'] for v in results.values()),values=results)
def rotation(folder):
    a=js(folder/'affinity.json')
    assert all(status==0 for status in a['status'].values())
    result={}
    cores=set(a['physical'].values())
    for row in a['history']:
        live=[v[0] for k,v in row.items() if k!='s']
        assert len(set(live))==len(live) and set(live)<=cores
    for key in a['status']:
        visits=[row[key][0] for row in a['history'] if key in row]
        result[key]=[visits.count(c) for c in sorted(cores)]
        assert max(result[key])-min(result[key])<=1
    return result

def main(i):
    p=paths(i)
    case=f'case{i}'
    ref=js(p['old']/'timing.json')
    metadata={k:check_files(v,k,ref) for k,v in p.items()}
    checks={}
    for a,b in [('old','profile'),('old','current'),('current','sampler'),('sampler','both'),
                ('current','both'),('both','guard'),('current','guard'),('both','repeat'),
                ('guard','mean'),('both','mean'),('current','mean'),('both','rep_mean')]:
        result=compare(p[a],p[b],a!='old', a=='old' or b in ('repeat','rep_mean'))
        checks[a+'_to_'+b]=result
        print(case,a,b,result['passed'],result['exact'],'/',result['arrays'],result['max_scaled'],flush=True)
    # Tie the independent worst-pair replay to each measured trajectory.
    for folder,key in ((root,'guard'),(root/'mean','mean')):
        evidence=js(folder/f'worst_{i}.json')
        assert evidence['passed'] and evidence['exact_trajectory_replay']
        if key=='mean':
            assert evidence['guard_sha256']==js(folder/f'case{i}_guard.json')['library_sha256']
        loc=(evidence['measurement_zero_based'],ref['chain_ids'].index(evidence['chain']),evidence['pair_index'])
        for mode,label in (('current','current'),('both','both'),(key,'guard')):
            with np.load(p[mode]/'trace.npz') as raw:
                assert raw['pair_'+evidence['channel']][loc]==complex(*evidence['results'][label]['value'])
    flips=0
    with np.load(p['current']/'extra.npz') as extra:
        flips=int(extra['collective_accept'].sum())
    m=ref['total_sweeps']*len(ref['chain_ids'])
    record=dict(meta=metadata,checks=checks,chain_ids=ref['chain_ids'],n=ref['n'],
        decisions=m*ref['slices'],collective=m,collective_accepted=flips,
        components=ref['pair_count']*22*360*len(ref['chain_ids']),
        rotations={k:rotation(root/k/case) for k in ('paired','guard_comparison','mean_comparison')},
        tolerance=tol,passed=all(r['passed'] for r in checks.values()))
    dump(root/f'verification_{i}.json',record)
    if not record['passed']:
        raise ValueError('raw arrays outside tolerance in '+case)

if __name__=='__main__':
    for i in (map(int,sys.argv[1:]) if len(sys.argv)>1 else range(4)):
        main(i)

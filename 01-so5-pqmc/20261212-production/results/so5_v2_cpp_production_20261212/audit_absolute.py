"""High-precision checks of the worst saved path from each chain, including actual DD."""
import sys
import os
from pathlib import Path
import json
from hashlib import sha256
from unittest.mock import patch

import mpmath as mp
import numpy as np
from threadpoolctl import threadpool_limits
from dqcp_v2 import model,propagator,cluster_stage1_campaign as camp,high_precision as hp
from dqcp_v2 import sampler as sa, correlators as co, stabilization as st
from dqcp_v2.native import spin, transport, runtime

KEYS = ("density_t2", "density_t1", "G_t2_t1", "H_t1_t2")

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def check(a,b):
    assert a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all()
    gap=abs(a-b)
    scaled=float((gap/np.maximum(1.,np.maximum(abs(a),abs(b)))).max())
    return dict(max_abs=float(gap.max()),max_scaled=scaled,passed=scaled<=1e-9)


root,index=Path(sys.argv[1]),int(sys.argv[2])
n=(8,12)[index%2]
group=Path(f'N{n}_r{index//2}')
src=root/'releasecheck'/group/'guarded'
plain=Path('/nfs/work/researcher/dqcp_v2_native_bench_20261211.F99AKB')/'release'/'full'/group/'greens'
meta=json.loads((src/'timing.json').read_text())
execution=json.loads((src/'execution.json').read_text())
for k in ('checkpoint','trace'):
    assert digest(src/(k+'.npz'))==meta[k+'_sha256']
assert digest(src/'extra.npz')==execution['extra_sha256']
base_meta=json.loads((plain/'timing.json').read_text())
assert digest(plain/'trace.npz')==base_meta['trace_sha256']
spec=camp.STAGE1_SPECS[f'N{n}_g1.0']
pairs=camp.build_point_plans(spec)['main']['pairs']
prop=propagator.QuadratureStrang2(n,1.,spec['dt'],backend='cpp')
trial=model.trial_frames(n)[0][None]
report={}
def matrix(a):
    return mp.matrix([[complex(x) for x in row] for row in a])


def evaluate(backend):
    bridge=sa.bridge_log_weights(layers,trial,_history=transport.history if backend=="cpp" else None)
    g=st.unequal_time_greens_qr_many(layers,trial,pairs,measurement_backend=backend)
    if backend=="cpp":
        rows,report['guard']=spin.multiplets(n,g['pairs'])
    else:
        rows=[co.spin_channels_multiplet(n,*(row[k] for k in KEYS),measurement_backend="python")
              for row in g['pairs']]
    return dict(g=g,spin=rows,logs=bridge['log_components'][:,0],weight=float(bridge['reweight'][0]))


def direct_tensor(g):
    # Dense definition, keeping all four traces separate.
    j=mp.diag([1,-1]*n)
    hdown=j*g.H*j
    _,a,groups,_=co._cached_multiplet_matrices(n)
    a=matrix(a)
    ag,ah=a.H*g,a*hdown
    tr=lambda x:mp.fsum(x[i,i] for i in range(2*n))
    result={}
    for key,mats in groups:
        for i,b in enumerate(mats):
            b=matrix(b)
            bg,bh=b.H*g,b*hdown
            result[f'{key}_{i}']=(tr(ag*ah)*tr(bg*bh)+tr(ag*bh)*tr(bg*ah)
                                    -tr(ag*ah*bg*bh)-tr(ag*bh*bg*ah))
    return result


def direct(digits,t1,t2):
    # Propagate without QR or either fast kernel at this precision.
    with mp.workdps(digits):
        mats=[matrix(b) for b in layers[:,0]]
        result=hp._eval_mpmath(mats,trial[0],t1,t2,digits-10)
        mid=len(mats)//2
        left=right=matrix(trial[0])
        for a in mats[:mid]:
            right=a*right
        for a in reversed(mats[mid:]):
            left=a.H*left
        logs=[2*mp.log(abs(mp.det(left.H*u*right))) for u in
              [mp.eye(2*n),*map(matrix,sa.unitary_bridges(n))]]
        weight=mp.exp(logs[0])/(mp.exp(logs[0])+(mp.exp(logs[1])+mp.exp(logs[2]))/8)
        result['log_weight_check']=abs(result['log_weight']-logs[0])
        result['weight']=weight
        result.update({f'branch_{i}':v for i,v in enumerate(logs)})
        result.update(direct_tensor(result['G_t2_t1']))
        result["mean_dT"]=mp.fsum(result[f"dT_{k}"] for k in range(3))/3
        return result


def flat(x):
    return list(x) if isinstance(x,mp.matrix) else [x]


def error(a,b):
    diff=[abs(p-q) for p,q in zip(flat(a),flat(b))]
    scaled=[d/max(1,abs(p),abs(q)) for d,p,q in zip(diff,flat(a),flat(b))]
    return dict(max_abs=float(max(diff)),max_scaled=float(max(scaled)))


def reconstruct(stop):
    # Replay only the recorded physical decisions. No new Metropolis step here.
    with np.load(src/'trace.npz') as t, np.load(src/'extra.npz') as x, np.load(src/'checkpoint.npz') as z:
        accept=np.unpackbits(t['accepted_bits'],axis=-1,count=meta['slices']).astype(bool)
        jump=x['collective_accept']
        steps=x['slice_steps']
        cs=t['collective_step']
        final=z['final_fields']
        fingerprints=x['rng_sha256']
    import hashlib
    B,L,w=final.shape
    rng=[sa.chain_rng(meta['seed'],meta['task_id'],cid) for cid in meta['chain_ids']]
    f=np.stack([r.standard_normal((L,w)) for r in rng])
    z=1/np.sqrt(float(L))
    noise=np.empty((B,L,w))
    for i in range(meta['total_sweeps']):
        for c,r in enumerate(rng):
            for t in range(L):
                noise[c,t]=r.standard_normal(w)
                r.random()
        a=steps[i-1,:,None,None] if i else np.full((B,1,1),.30)
        proposal=np.sqrt(1.-a**2)*f+a*noise
        f[accept[i]]=proposal[accept[i]]
        zero=np.sum(f,axis=1)*z
        eta=np.stack([r.standard_normal(w) for r in rng])
        for r in rng:
            r.random()
        b=cs[i-1,:,None] if i else np.full((B,1),.25)
        target=np.sqrt(1.-b*b)*zero+b*eta
        moved=f+((target-zero)*z)[:,None,:]
        f[jump[i]]=moved[jump[i]]
        if i+1==stop:
            chosen=f.copy()
        state=json.dumps([r.bit_generator.state for r in rng],sort_keys=True).encode()
        if not np.array_equal(fingerprints[i],np.frombuffer(hashlib.sha256(state).digest(),dtype=np.uint8)):
            raise ValueError('RNG mismatch')
    if not np.array_equal(f,final):
        raise ValueError('final fields mismatch')
    return chosen


with threadpool_limits(limits=1),mp.workdps(95):
    with np.load(plain/'trace.npz') as x, np.load(src/'trace.npz') as y:
        tests=[]
        for k in ('pair_tensor_T','pair_dT'):
            a,b=x[k],y[k]
            err=np.abs(a-b)
            loc=tuple(map(int,np.unravel_index(err.argmax(),err.shape)))
            tests.append((float(err[loc]),k,loc,a[loc],b[loc]))
    delta,key,(m,c,p),before,after=max(tests)
    ch=key[5:]
    stop=meta['warmup']+(m+1)*meta['measure_every']
    print('selected',n,m,c,p,stop,key,delta,flush=True)
    field=reconstruct(stop)[c]
    layers=prop.layer(field)[:,None]
    ref,fast=evaluate("python"),evaluate("cpp")
    guarded=fast['spin']
    with patch.dict(os.environ, DQCP_V2_TENSOR_MODE="plain"):
        basic,_=spin.multiplets(n,fast['g']['pairs'])
    assert ref['g']['dd_promoted_chains']==fast['g']['dd_promoted_chains']
    t1,t2=pairs[p]
    values=[result[p]['two_point'][ch][0] for result in (ref['spin'],basic,guarded)]
    assert before==values[0] and after==values[2]
    low,high=direct(50,t1,t2),direct(80,t1,t2)
    def average(z):
        arr=[v for k,v in z.items() if k.startswith(ch+'_')]
        return mp.fsum(arr)/len(arr)
    expected=average(high)
    report=dict(n=n,index=index,chain=meta['chain_ids'][c],job=os.environ['SLURM_JOB_ID'],pair_index=p,
        pair=[t1,t2],measurement_zero_based=m,production_sweep=stop-meta['warmup'],total_sweep=stop,
        channel=ch,absolute_error=delta,exact_trajectory_replay=True,
        dd=list(ref['g']['dd_promoted_chains']),condition=float(ref['g']['chain_max_condition'][0]),
        field_sha256=__import__('hashlib').sha256(field.tobytes()).hexdigest(),
        direct80=str(expected),precision_delta=error(average(low),expected),results={})
    for name,v in zip(('python','spin','guarded'),values):
        report['results'][name]=dict(value=[float(v.real),float(v.imag)],vs80=error(mp.mpc(complex(v)),expected))
    report['passed']=report['precision_delta']['max_scaled']<1e-20 and all(
        d['vs80']['max_scaled']<1e-9 for d in report['results'].values())
    report['guard_sha256']=runtime.get_library().sha256
    (root/f'absolute_{index}.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(report)
    if not report['passed']:
        raise SystemExit('outside tolerance')

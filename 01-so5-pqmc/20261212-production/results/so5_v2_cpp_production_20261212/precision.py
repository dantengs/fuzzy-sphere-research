"""High-precision checks of the worst saved path from each chain, including actual DD."""
import sys
import os
from pathlib import Path
import json
from hashlib import sha256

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


old,index=Path(sys.argv[1]),int(sys.argv[2])
out=Path(f'precision_{index}.json')
report=dict(index=index,job=os.environ['SLURM_JOB_ID'],mpmath=mp.__version__,
    scope="Direct products on the exact binary64 layers, with independent dense traces on selected pairs.")
if index==6:
    meta=json.loads((old/'precision/input.json').read_text())
    n=4
    dt=meta['dt']
    source=old/'precision/field.npy'
    assert digest(source)==meta['field_sha256']
    fields=np.load(source)
    pairs=meta['pairs']
    chain=meta['chain']
    step=meta['sweep']
    score=meta['stored_condition']
else:
    n=8 if index<4 else 12
    chain=index if n==8 else index-4
    r=chain//2 if n==8 else chain
    group=old/'release/full'/f'N{n}_r{r}'/'greens'
    meta=json.loads((group/'timing.json').read_text())
    source=group/'checkpoint.npz'
    assert digest(source)==meta['checkpoint_sha256']
    with np.load(source) as z:
        c,=np.flatnonzero(z['chain_ids']==chain)
        fields=z['worst_max_condition_fields'][c]
        step=int(z['worst_max_condition_sweeps'][c])
        score=float(z['worst_max_condition_scores'][c])
    spec=camp.STAGE1_SPECS[f'N{n}_g1.0']
    dt=spec['dt']
    pairs=camp.build_point_plans(spec)['main']['pairs']
pairs=list(map(tuple,pairs))
report.update(n=n,chain=chain,source_sha256=digest(source),sweep=step,stored_condition=score,dt=dt)
prop=propagator.QuadratureStrang2(n,1.,dt,backend='cpp')
layers=prop.layer(fields)[:,None]
trial=model.trial_frames(n)[0][None]
report.update(compute=runtime.compute_provenance("cpp","cpp"),field_sha256=sha256(fields.tobytes()).hexdigest())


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


with threadpool_limits(limits=1), mp.workdps(95):
    ref,fast=evaluate("python"),evaluate("cpp")
    for name,res in [('python',ref),('cpp',fast)]:
        g=res['g']
        cond=float(g['chain_max_condition'][0])
        assert abs(cond-score)/max(1,score)<1e-9
        report[name]=dict(actual_condition=cond,dd=list(g['dd_promoted_chains']),
                          spread=float(g['chain_max_cut_logdet_spread'][0]))
    assert report['python']['dd']==report['cpp']['dd']
    if n==4: assert report['cpp']['dd']==[0]
    gaps={}
    for k in ref['spin'][0]['components']:
        x,y=[np.stack([r['components'][k] for r in z['spin']]) for z in (ref,fast)]
        gap=np.abs(x-y)/np.maximum(1.,np.maximum(np.abs(x),np.abs(y)))
        loc=np.unravel_index(np.argmax(gap),gap.shape)
        gaps[k]=dict(**check(x,y),pair_index=int(loc[0]),m_index=int(loc[2]))
    report['components']=gaps
    worst=max(('dT','tensor_T'),key=lambda k:gaps[k]['max_scaled'])
    p=gaps[worst]['pair_index']
    t1,t2=pairs[p]
    report.update(selected_pair=[t1,t2],pair_index=p,worst_tensor=worst)
    print(n,chain,step,t1,t2,gaps[worst],flush=True)
    a=direct(50,t1,t2)
    b=direct(80,t1,t2)
    report['precision_delta']={k:error(a[k],b[k]) for k in b}
    report['direct_log_check']=float(b['log_weight_check'])
    for name,res in [('python',ref),('cpp',fast)]:
        x={k:matrix(res['g']['pairs'][p][k][0]) for k in KEYS}
        x.update({f'branch_{i}':mp.mpf(float(v)) for i,v in enumerate(res['logs'])})
        x['weight']=mp.mpf(res['weight'])
        for k in ('tensor_T','dT'):
            x.update({f'{k}_{i}':mp.mpc(complex(v)) for i,v in enumerate(res['spin'][p]['components'][k][0])})
        x["mean_dT"]=mp.mpc(complex(res["spin"][p]["two_point"]["dT"][0]))
        report[name]['vs80']={k:error(v,b[k]) for k,v in x.items()}
    report['passed']=(max(z['max_scaled'] for z in report['precision_delta'].values())<1e-20
        and report['direct_log_check']<1e-20 and all(v['passed'] for v in gaps.values())
        and all(v['max_scaled']<=1e-9 for k in ('python','cpp') for v in report[k]['vs80'].values()))
    out.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('precision pass',report['passed'])
    if not report['passed']:
        raise SystemExit('check details in '+str(out))

"""One independent point/time/step/repetition per task. No ED input."""
import argparse
import json
from pathlib import Path
import platform
import time

import numpy as np
import scipy
from scipy.linalg import expm

from benchmark import inputs, BATCH
from physics import projectors, boundaries, channels, measure
from estimates import analyze, observables, LABELS, AXES

VERSION = 'projection-r1'
SEED = 2026122707
BETAS = (.04, .08, .16, .32, .64)
DTS = (.0025, .00125)
REPS, BLOCKS, PAIRS = 3, 128, 64
TASKS = 9*len(BETAS)*len(DTS)*REPS
GROUPS = ('first', 'second', 'full')


def indices(task):
    p, i = divmod(task, len(BETAS)*len(DTS)*REPS)
    b, i = divmod(i, len(DTS)*REPS)
    d, r = divmod(i, REPS)
    return p,b,d,r


def slabs(rng, size, n, channel, h, steps, dt):
    """As in physics.histories, but expose every short product for QR."""
    a,b,_ = channel
    t = h*dt/2
    f = np.kron(np.eye(n), [[np.cosh(t),np.sinh(t)],[np.sinh(t),np.cosh(t)]])
    v = np.empty((2*size,2*n,2*n),complex)
    for _ in range(steps//2):
        x,y = rng.standard_normal((2,2*size,n*n))
        y[:,0] = 0
        z = (x+1j*y)*np.sqrt(dt/2)
        v[:,::2,::2] = np.einsum('kr,rij->kij',z,a)
        v[:,1::2,1::2] = -np.einsum('kr,rij->kij',z.conj(),b)
        yield f@expm(v)@f


def stabilized(products, bare, field, pairs, q, log_weight):
    # Each bare ket acquires its own determinant. Restore it BEFORE mixing.
    ket = bare
    phase, logs, worst = 1., 0., 1.
    for step, product in enumerate(products,1):
        ket = product[:,None]@ket
        if step%8 == 0:
            ket, tri = np.linalg.qr(ket)
            sign, logabs = np.linalg.slogdet(tri)
            phase = phase*sign
            logs = logs+logabs
            worst = max(worst,np.linalg.cond(tri).max())
    left,right = np.split(ket,2)
    lp,rp = np.split(phase,2)
    ll,rl = np.split(logs,2)
    exponent = ll[:,:,None]+rl[:,None,:]+log_weight
    factor = lp.conj()[:,:,None]*rp[:,None,:]*np.exp(exponent)
    raw = measure(left,right,field,pairs,np.eye(len(bare)))*factor[:,None]
    return q.T@raw@q, abs(q.T)@abs(raw)@abs(q), worst, exponent.min(), exponent.max()


def summarize(blocks, absolute, squares, maxima, triangle):
    # Input rows are block means, except maxima (single-path maxima).
    r = analyze(blocks,absolute[:,0].diagonal(axis1=1,axis2=2))
    m = len(blocks)
    count = m*PAIRS
    avg = r['complex_mean']
    loo = (m*avg-blocks)/(m-1)
    g = avg[0].real.diagonal()
    deleted_g = loo[:,0].real.diagonal(axis1=1,axis2=2)
    den = (m*r['mean_abs']-absolute[:,0].diagonal(axis1=1,axis2=2))/(m-1)
    deleted = observables(loo,den)
    w = absolute.mean(axis=0)
    with np.errstate(divide='ignore',invalid='ignore'):
        # Scale-free support in place of the short-time absolute floor.
        support = (g>0) & (deleted_g>0).all(axis=0)
        r.update(support=support, count=count,
                 ess=count*w**2/squares.mean(axis=0),
                 largest=maxima.max(axis=0)/(count*w),
                 cancellation=triangle.mean(axis=0)/w,
                 relative_g_se=r['matrix_se'][0].diagonal()/g,
                 max_delete_shift=abs(deleted-r['value']).max(axis=0))
    return r


def sample(n,p,b,d,r):
    _,_,v0,v1,h = inputs(n,p)
    beta,dt = BETAS[b],DTS[d]
    rng = np.random.Generator(np.random.PCG64([SEED,n,p,b,d,r]))
    size = BATCH[n]
    pairs = projectors(n,v0,v1)
    channel = channels(pairs)
    bare,q = boundaries(n)
    field = -h*np.kron(np.eye(n),[[0,1],[1,0]])
    steps = round(beta/dt)
    assert steps%16 == 0 and PAIRS%size == 0
    blocks = np.zeros((BLOCKS,2,4,4),complex)
    absolute,squares,maxima,triangle = np.zeros((4,)+blocks.shape)
    worst,low,high = 1.,np.inf,-np.inf
    for i in range(BLOCKS):
        for _ in range(PAIRS//size):
            products = slabs(rng,size,n,channel,h,steps,dt)
            x,bound,c,lo,hi = stabilized(products,bare,field,pairs,q,-beta*channel[2]*n/4)
            if not np.isfinite(x).all() or not np.isfinite(c):
                raise ArithmeticError('nonfinite propagation')
            worst,low,high = max(worst,c),min(low,lo),max(high,hi)
            blocks[i] += x.sum(axis=0)/PAIRS
            absolute[i] += abs(x).sum(axis=0)/PAIRS
            squares[i] += (abs(x)**2).sum(axis=0)/PAIRS
            maxima[i] = np.maximum(maxima[i],abs(x).max(axis=0))
            triangle[i] += bound.sum(axis=0)/PAIRS
    out = dict(qr_condition=worst,log_factor_min=low,log_factor_max=high)
    halves = (slice(0,BLOCKS//2),slice(BLOCKS//2,None),slice(None))
    for name,part in zip(GROUPS,halves):
        result = summarize(blocks[part],absolute[part],squares[part],maxima[part],triangle[part])
        out.update({name+'_'+k:v for k,v in result.items()})
    return out


def run(n, task, folder, source):
    p,b,d,r = indices(task)
    _,_,v0,v1,h = inputs(n,p)
    meta = dict(version=VERSION,source=source,N=n,task=task,point=p,h=h,V0=v0,V1=v1,
                beta=BETAS[b],dt=DTS[d],repeat=r,seed=[SEED,n,p,b,d,r],
                blocks=BLOCKS,pairs_per_block=PAIRS,batch=BATCH[n],labels=LABELS,axes=AXES,
                numpy=np.__version__,scipy=scipy.__version__,python=platform.python_version())
    start = time.monotonic()
    stem = folder/f't{task:03}'
    try:
        with np.errstate(over='raise',invalid='raise'):
            values = sample(n,p,b,d,r)
        with stem.with_suffix('.npz').open('xb') as f:
            np.savez(f,**values)
    except Exception as exc:
        meta['failure'] = type(exc).__name__+': '+str(exc)[:240]
    meta['wall_seconds'] = time.monotonic()-start
    with stem.with_suffix('.json').open('x') as f:
        json.dump(meta,f,indent=2)
    print(f'task {task} recorded',flush=True)
    if 'failure' in meta:
        raise SystemExit(1)


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('N',type=int,choices=BATCH)
    cli.add_argument('task',type=int,choices=range(TASKS),metavar='TASK')
    cli.add_argument('output',type=Path)
    cli.add_argument('--source',required=True)
    args = cli.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    run(args.N,args.task,args.output,args.source)

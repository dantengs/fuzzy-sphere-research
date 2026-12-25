"""N=5 finite-time Ising importance sampling. One independent chain per task."""
import argparse
import json
from pathlib import Path
import time

import numpy as np
import scipy
from scipy.linalg import expm

from benchmark import inputs
from physics import boundaries, projectors, channels
from convergence import stabilized
from estimates import jackknife, observables, LABELS, AXES

N, SEED = 5, 2026122808
BETAS, DTS = (.08, .16, .32), (.005, .0025)
WARM, KEEP, BLOCK = 1024, 4096, 128
CHAINS = 4
TASKS = 9*len(BETAS)*len(DTS)*CHAINS


def indices(task):
    group, chain = divmod(task, CHAINS)
    pair, d = divmod(group, len(DTS))
    p, b = divmod(pair, len(BETAS))
    return p,b,d,chain


def reweight(x, scale):
    w = np.linalg.norm(x[0]) + np.linalg.norm(x[1])/scale
    if not 0 < w < np.inf:
        raise ArithmeticError('invalid importance weight')
    return np.log(w), x/w


def integrand(p, beta, dt):
    _,_,v0,v1,h = inputs(N,p)
    pairs = projectors(N,v0,v1)
    a,b,scalar = channels(pairs)
    bare,q = boundaries(N)
    field = -h*np.kron(np.eye(N),[[0,1],[1,0]])
    t = h*dt/2
    f = np.kron(np.eye(N),[[np.cosh(t),np.sinh(t)],[np.sinh(t),np.cosh(t)]])
    scale = N*h+(N*N//4)*v0

    def evaluate(path):
        # Axes: time, independent Gaussian half, real/imaginary, channel.
        z = (path[:,:,0]+1j*path[:,:,1])*np.sqrt(dt/2)
        z[:,:,0] = z[:,:,0].real
        v = np.zeros((*z.shape[:2],2*N,2*N),complex)
        v[:,:,::2,::2] = np.einsum('thr,rij->thij',z,a)
        v[:,:,1::2,1::2] = -np.einsum('thr,rij->thij',z.conj(),b)
        x,_,cond,lo,hi = stabilized(f@expm(v)@f,bare,field,pairs,q,-beta*scalar*N/4)
        if not (cond <= 1e8 and -300 <= lo <= hi <= 300):
            raise ArithmeticError('QR range')
        return reweight(x[0],scale)
    return evaluate


def sample(rng, path, evaluate):
    # Whole-path pCN update and warmup logit rule from existing_sampler.py.
    state = evaluate(path)
    step = .3
    for i in range(WARM+KEEP):
        trial = np.sqrt(1-step**2)*path + step*rng.standard_normal(path.shape)
        uniform = rng.random()
        proposal = evaluate(trial)
        accept = np.log(uniform) < proposal[0]-state[0]
        if accept:
            path, state = trial, proposal
        if i < WARM:
            logit = np.log(step/(1-step))+(i+10)**(-.6)*(float(accept)-.45)
            step = 1/(1+np.exp(-logit))
        else:
            yield state[0], state[1], accept, step


def inefficiency(series):
    # Initial positive pairs of normalized autocovariances, g = 2*tau_int.
    x = series-series.mean(axis=0)
    n = len(x)
    fft = np.fft.rfft(x,n=2*n,axis=0)
    ac = np.fft.irfft(abs(fft)**2,axis=0)[:n//4]
    with np.errstate(invalid='ignore'):
        ac = ac/ac[0]
    pairs = ac[::2]+ac[1::2]
    keep = np.logical_and.accumulate(pairs>0,axis=0)
    g = np.maximum(1.,2*np.where(keep,pairs,0).sum(axis=0)-1)
    g[(~np.isfinite(ac[0])) | keep[-1]] = np.inf
    return g


def ratios(means, mass):
    g = means[...,0,:,:].trace(axis1=-2,axis2=-1).real
    with np.errstate(invalid='ignore',divide='ignore'):
        sym = (means.real+means.real.swapaxes(-2,-1))/2
        normalized = sym/np.where(g>0,g,np.nan)[...,None,None,None]
    return np.concatenate([observables(means,mass),
                           normalized.reshape(*g.shape,32)],axis=-1)


def estimate(x, logw):
    n = len(x)//BLOCK
    diagonal = x[:,0].diagonal(axis1=1,axis2=2)
    blocks = x.reshape(n,BLOCK,2,4,4).mean(axis=1)
    mass = abs(diagonal).reshape(n,BLOCK,4).mean(axis=1)
    avg, den = blocks.mean(axis=0), mass.mean(axis=0)
    loo = (n*avg-blocks)/(n-1)
    value = ratios(avg,den)
    deleted = ratios(loo,(n*den-mass)/(n-1))
    out = jackknife(value,deleted)
    g = diagonal.real
    k = x[:,1].real.diagonal(axis1=1,axis2=2)
    # Linearized ratios retain denominator and numerator correlations.
    with np.errstate(invalid='ignore',divide='ignore'):
        influence = (k-g*value[:4])/g.mean(axis=0)
        phase = g-abs(diagonal)*value[8:12]
        sym = (x.real+x.real.swapaxes(-1,-2)).reshape(len(x),32)/2
        normalized = sym-g.sum(axis=1)[:,None]*value[12:]
        monitors = np.column_stack([logw,g,influence,influence[:,1:]-influence[:,:1],
                                    phase,normalized])
        tau2 = inefficiency(monitors)
        drift = abs(deleted-value).max(axis=0)
        snr = g.mean(axis=0)/(blocks[:,0].real.diagonal(axis1=1,axis2=2).std(axis=0,ddof=1)/np.sqrt(n))
        raw = avg/avg[0].trace().real
    out.update(g=tau2, ess=len(x)/tau2, max_delete=drift, snr=snr,
               complex_normalized=raw, metric_min=np.min(value[12:28:5]),
               condition=np.linalg.cond(value[12:28].reshape(4,4))
               if np.isfinite(value[12:28]).all() else np.inf)
    return out


def run(task,folder,source):
    p,b,d,c = indices(task)
    beta,dt = BETAS[b],DTS[d]
    seed = [SEED,N,p,b,d,c]
    hot = c%2 == 1
    _,_,v0,v1,h = inputs(N,p)
    meta = dict(version='pqmc-r1',source=source,task=task,point=p,N=N,V0=v0,V1=v1,h=h,
                beta=beta,dt=dt,chain=c,hot=hot,seed=seed,warm=WARM,keep=KEEP,block=BLOCK,
                numpy=np.__version__,scipy=scipy.__version__,labels=LABELS,axes=AXES+[
                    f'{m}/{i}/{j}' for m in ('G','K') for i in LABELS for j in LABELS])
    folder.mkdir(parents=True,exist_ok=True)
    start = time.monotonic()
    try:
        rng = np.random.Generator(np.random.PCG64(seed))
        shape = (round(beta/dt)//2,2,2,N*N)
        path = rng.standard_normal(shape) if hot else np.zeros(shape)
        logw,x,accepted,steps = map(np.asarray,zip(*sample(rng,path,integrand(p,beta,dt))))
        meta.update(acceptance=float(accepted.mean()),step=float(steps[-1]))
        arrays = {}
        for name,part in [('first',slice(0,KEEP//2)),('second',slice(KEEP//2,None)),
                          ('full',slice(None))]:
            for k,v in estimate(x[part],logw[part]).items():
                arrays[name+'_'+k] = v
        with (folder/f't{task:03}.npz').open('xb') as f:
            np.savez(f,**arrays)
    except Exception as exc:
        meta['failure'] = type(exc).__name__+': '+str(exc)[:200]
    meta['seconds'] = time.monotonic()-start
    with (folder/f't{task:03}.json').open('x') as f:
        json.dump(meta,f,indent=2)
    print(f'task {task} recorded',flush=True)
    if 'failure' in meta:
        raise SystemExit(1)


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('task',type=int,choices=range(TASKS),metavar='TASK')
    cli.add_argument('out',type=Path)
    cli.add_argument('--source',required=True)
    args = cli.parse_args()
    run(args.task,args.out,args.source)

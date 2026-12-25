"""Split the residual BLAS/LAPACK costs, measuring instrumentation overhead separately."""
import ctypes as ct
import json,os,sys
from time import perf_counter
from pathlib import Path
from copy import deepcopy
from unittest.mock import patch
from threadpoolctl import threadpool_limits
import numpy as np
import native_hooks as H
from dqcp_v2 import cluster_stage1_campaign as camp,propagator
import spin_probe as spin

old,index=Path(sys.argv[1]),int(sys.argv[2])
n=(8,12)[index%2]
group=old/'release/full'/f'N{n}_r{index//2}'/'greens'
meta=json.loads((group/'timing.json').read_text())
trace=group/'trace.npz'
assert spin.digest(trace)==meta['trace_sha256']
steps=16
out=dict(job=os.environ['SLURM_JOB_ID'],index=index,n=n,steps=steps,seed=meta['seed'],
    chain_ids=meta['chain_ids'],cpus=sorted(os.sched_getaffinity(0)))
ordinary=H.lib
instrument=ct.CDLL(str(H.root/'diagnostics/libtimed.so'))
for fn in ('history','local_pass','start_probe'):
    getattr(instrument,fn).argtypes=getattr(ordinary,fn).argtypes
assert not instrument.start_probe(H.blas.encode())
instrument.get_stats.argtypes=[ct.c_void_p]*2
names=['gemm','geqrf','ungqr','gesdd','getrf','getrs','trsm','dgemm','gesvd']
times,counts=np.zeros((2,9))
layer_elapsed=0.
orig=H.layer_batch


def timed_layers(*a):
    global layer_elapsed
    t=perf_counter()
    result=orig(*a)
    layer_elapsed+=perf_counter()-t
    return result


with threadpool_limits(limits=1), np.load(trace) as saved:
    spec=camp.STAGE1_SPECS[f'N{n}_g1.0']
    prop=propagator.QuadratureStrang2(n,1.,spec['dt'],backend='cpp')
    a=H.sa.SlicePCNSampler(prop,meta['slices'],meta['seed'],meta['task_id'],meta['chain_ids'],
                            warmup=meta['warmup'],collective_step=.25)
    b=deepcopy(a)
    t0=t1=0.
    err=0.
    with patch.object(H.st,'_qr_history',H.history):
        for i in range(steps):
            for timed in (i%2,1-i%2):
                H.lib=instrument if timed else ordinary
                H.layer_batch=timed_layers if timed else orig
                start=perf_counter()
                if timed:
                    mask1=H.sweep(b)
                    t1+=perf_counter()-start
                else:
                    mask0=H.sweep(a)
                    t0+=perf_counter()-start
            assert np.array_equal(a.fields,b.fields) and np.array_equal(mask0,mask1)
            assert np.array_equal(a.log_target,b.log_target) and np.array_equal(a.reweight,b.reweight)
            assert np.array_equal(saved['accepted_bits'][i],np.packbits(mask0,axis=-1))
            assert np.array_equal(saved['collective_step'][i],b.collective_steps)
            err=max(err,spin.check(saved['target'][i],b.log_target)['max_scaled'])
        instrument.get_stats(times.ctypes.data,counts.ctypes.data)
    assert err<=1e-9
    # Query SVD & QR workspace sizes only once. Each QR, SVD and LU is per chain.
    L=meta['slices']
    total=steps*len(meta['chain_ids'])
    # Three collective overlaps remain in NumPy outside this instrumentation.
    print('instrumented calls',counts)
    assert counts[3]==total*(13*L+4)+1 and counts[4]==total*(13*L+4)
    assert counts[1]==counts[2]==total*(7*L+4)+1
    out.update(plain_s=t0,timed_s=t1,layer_s=layer_elapsed,blas_s=dict(zip(names,times)),
               calls=dict(zip(names,counts.astype(int).tolist())),max_target_scaled=err,
               remaining=t1-layer_elapsed-float(times.sum()))
    Path(f'diag_{index}.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(out)

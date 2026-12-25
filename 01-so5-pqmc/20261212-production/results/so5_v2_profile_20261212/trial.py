"""One unprofiled paired worker with low-frequency timing and extra diagnostics."""
from collections import defaultdict
from pathlib import Path
from time import perf_counter
import argparse
import hashlib
import json
import os
import sys
from unittest.mock import patch
import numpy as np
from threadpoolctl import threadpool_limits
import benchmark_native_chain as bench
import native_hooks as H
from spin_probe import SpinBatch

old, index, mode, group = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3], Path(sys.argv[4])
n,rep=(8,12)[index%2],index//2
args=argparse.Namespace(n=n,replica=rep,out=group/mode,stage='greens',short=False)
sub=Path(f'N{n}_r{rep}')/'greens'
dst=group/mode/sub
orig=old/'release/full'/sub
original_jit=bench.campaign.warmup_numba_jit
sa,st,co,pl=H.sa,H.st,H.co,bench.parallel
counters=defaultdict(float)
calls=defaultdict(int)
extras=defaultdict(list)
proof={}
fast=mode!='current'
both=mode=='both'
original_layer=H.layer_batch
original_green=st.unequal_time_greens_qr_many
original_measure=pl.measure_spin_all
original_bridge=sa.bridge_log_weights


def timer(fn,key):
    def invoke(*a,**kw):
        start=perf_counter()
        result=fn(*a,**kw)
        counters[key]+=perf_counter()-start
        calls[key]+=1
        return result
    return invoke


def capture_bridge(*a,**kw):
    # Record the proposed first layer so even the unmodified collective step
    # can be checked independently of the final path and log weight.
    if len(a[1])==len(proof['ids']) and kw['bridge_qr']=='shared':
        proof['candidate']=a[0][0].copy()
    return original_bridge(*a,**kw)


def sweep(obj):
    phase='warmup' if obj.sweeps<obj.warmup else 'production'
    proof.pop('candidate',None)
    st._qr_history=H.history if fast else H.reference_history
    t=perf_counter()
    mask=H.sweep(obj) if fast else H.reference_sweep(obj)
    counters[phase]+=perf_counter()-t
    calls[phase]+=1
    st._qr_history=H.history if both else H.reference_history
    same=(obj.layers[0]==proof.pop('candidate')).all(axis=(1,2))
    if fast and not np.array_equal(obj.col_accept,same):
        raise ValueError('collective inference failed')
    if fast:
        proof['margin']=min(proof.get('margin',np.inf),obj.min_margin)
    extras['collective_accept'].append(same)
    extras['slice_steps'].append(obj.steps.copy())
    extras['reweight'].append(obj.reweight.copy())
    state=json.dumps([r.bit_generator.state for r in obj.rng],sort_keys=True).encode()
    extras['rng_sha256'].append(np.frombuffer(hashlib.sha256(state).digest(),dtype=np.uint8))
    if obj.sweeps%100==0:
        bench.write_json(dst/'progress.json',dict(timers=counters,calls=calls))
    return mask


def start():
    original_jit()
    proof['ids']=json.loads((orig/'timing.json').read_text())['chain_ids']
    if both:
        batch=timer(SpinBatch(n,H.root/'libspin_probe.so'),'spin')
        measure=H.measurement(batch)
    else:
        measure=original_measure
    wrapped=timer(measure,'measure')
    def record(*a,**kw):
        result=wrapped(*a,**kw)
        rows=result['spin_channels']
        for k in rows[0]['components']:
            extras['M_'+k].append(np.stack([r['components'][k] for r in rows],axis=1))
        return result
    pl.measure_spin_all=record
    sa.SlicePCNSampler.sweep=sweep
    sa.bridge_log_weights=capture_bridge
    st.unequal_time_greens_qr_many=timer(original_green,'green')
    co.measure_spin_singlets=timer(co.measure_spin_singlets,'singlet')
    if fast:
        H.layer_batch=timer(original_layer,'layer_batch')
        H.local=timer(H.local,'local_total')


assert mode in ('current','sampler','both')
with threadpool_limits(limits=1), patch.object(bench.campaign,'warmup_numba_jit',start):
    bench.run_stage(args)
meta=json.loads((dst/'timing.json').read_text())
baseline=json.loads((orig/'timing.json').read_text())
for k in ('chain_ids','seed','task_id','slices','pair_count','warmup','block_length','measure_every',
          'total_sweeps','measurements','source_sha256','library_sha256','backend','bridge','green'):
    if meta[k]!=baseline[k]:
        raise ValueError('changed inputs: '+k)
np.savez(dst/'extra.npz',**{k:np.stack(v) for k,v in extras.items()})
comparison=bench.compare_pair(orig,dst)
files=['libspin_probe.so','libsampler_probe.so','spin_probe.py','native_hooks.py','trial.py','rotate.py']
data=dict(mode=mode,timers=counters,calls=calls,proof=proof,extra_sha256=bench.digest(dst/'extra.npz'),
    sources={f:bench.digest(H.root/f) for f in files},elapsed=meta['elapsed_s'],comparison=comparison)
bench.write_json(dst/'trial.json',data)
print('checked frozen greens',comparison['passed'],counters,flush=True)
if not comparison['passed']:
    raise ValueError('raw comparison failed')

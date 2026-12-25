"""Mutually exclusive timers around the frozen Stage-1 driver. No changes to arithmetic."""
import argparse
from collections import defaultdict
from contextlib import ExitStack
import json
import os
from pathlib import Path
import sys
from time import perf_counter
from unittest.mock import patch

import numpy as np
from threadpoolctl import threadpool_limits
import benchmark_native_chain as bench
from dqcp_v2 import correlators as co, stabilization as st, sampler as sa, parallel, _dd_linalg

out, ref, task = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])
n, rep = (8, 12)[task % 2], task // 2
args = argparse.Namespace(n=n, replica=rep, out=out, stage="greens", short=False)
sub = Path(f"N{n}_r{rep}") / "greens"
dst = out / sub
stats = defaultdict(lambda: [0, 0., 0.])
rows = []
phase = 'setup'
nest = []
child = [0.]
phase_start = None
original_jit = bench.campaign.warmup_numba_jit
stack = ExitStack()


def instrument(module, fun, key):
    original = getattr(module, fun)
    def invoke(*a, **kw):
        global phase, phase_start
        prev = phase
        if key == 'sweep':
            phase = 'warmup' if a[0].sweeps < a[0].warmup else 'production'
        if key == 'measurement':
            phase = 'measure'
        path = phase + '/' + '/'.join(nest + [key])
        nest.append(key)
        child.append(0.)
        t = perf_counter()
        value = original(*a, **kw)
        end = perf_counter()
        dt = end - t
        count = stats[path]
        count[0] += 1
        count[1] += dt
        count[2] += dt - child.pop()
        nest.pop()
        child[-1] += dt
        if key in ('measurement', 'sweep'):
            rows.append((phase, dt))
            if len(rows) % 200 == 0:
                bench.write_json(dst/'progress.json', dict(timers=stats, rows=len(rows)))
        phase = prev
        return value
    stack.enter_context(patch.object(module, fun, invoke))


def install():
    original_jit()
    for module, fun, key in (
        (sa.SlicePCNSampler, '__init__', 'init'),
        (sa.SlicePCNSampler, 'sweep', 'sweep'),
        (sa.SlicePCNSampler, '_backward_histories', 'back'),
        (bench.QuadratureStrang2, 'layer', 'layer'),
        (sa, 'bridge_log_weights', 'bridge'),
        (sa, '_advance_slice', 'advance'),
        (sa, '_bridge_overlap_log', 'overlap'),
        (sa, '_mix_bridge_logs', 'mix'),
        (st, '_qr_history', 'history'),
        (parallel, 'measure_spin_all', 'measurement'),
        (st, 'unequal_time_greens_qr_many', 'green'),
        (st, '_cut_greens_from_history', 'cuts'),
        (st, '_cached_interval_holes', 'interval'),
        (_dd_linalg, 'refine_unequal_greens_dd_single', 'dd'),
        (co, 'measure_spin_singlets', 'singlet'),
        (co, '_singlet_wick_sparse_nb', 'wick_nb'),
        (co, 'spin_channels_multiplet', 'spin'),
        (co, 'equal_time_spin_blocks', 'equal'),
    ):
        instrument(module, fun, key)


cpus = sorted(os.sched_getaffinity(0))
assert len({Path(f'/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list').read_text() for c in cpus}) == 1
os.sched_setaffinity(0, {cpus[0]})
with threadpool_limits(limits=1), stack, patch.object(bench.campaign, 'warmup_numba_jit', install):
    bench.run_stage(args)
meta = json.loads((dst/'timing.json').read_text())
old = json.loads((ref/sub/'timing.json').read_text())
for k in ('chain_ids','seed','task_id','slices','pair_count','warmup','block_length','measure_every',
          'total_sweeps','measurements','source_sha256','library_sha256','backend','bridge','green'):
    if old[k] != meta[k]:
        raise ValueError('inputs differ: '+k)
diff = bench.compare_pair(ref/sub, dst)
exact = {}
for name in ('checkpoint','trace'):
    if bench.digest(ref/sub/(name+'.npz')) != old[name+'_sha256']:
        raise ValueError('reference hash mismatch')
    with np.load(ref/sub/(name+'.npz')) as a, np.load(dst/(name+'.npz')) as b:
        for k in a.files:
            exact[name+'/'+k] = bool(np.array_equal(a[k], b[k]))
report = dict(metadata=meta, timers=stats, other=meta['elapsed_s']-child[0], exact=exact, paired=diff,
              schema=['calls','inclusive_s','exclusive_s'], original=old['elapsed_s'])
bench.write_json(dst/'rows.json',rows)
bench.write_json(dst/'profile.json',report)
print('same',sum(exact.values()),'of',len(exact), 'paired',diff['passed'],flush=True)
if not diff['passed'] or not all(exact.values()):
    raise SystemExit('mismatch')

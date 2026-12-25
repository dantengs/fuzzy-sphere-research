"""Compare isolated legacy/current CPU kernels without reading production data.

Supply preserved afqmc.py, correlators.py and mala.py via --baseline-source.
Other imports come from the current package; their hashes are recorded below.
Every numerical check stays enabled. An aborted run is reported, not repaired.
"""
import os

# Set thread controls before importing either numerical library.
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[key] = '1'
import argparse
from copy import copy
import importlib
import hashlib
import json
import math
from pathlib import Path
import platform
import sys
import time
import types
import numpy as np
import scipy
from threadpoolctl import threadpool_info, threadpool_limits

parser = argparse.ArgumentParser()
parser.add_argument('--baseline-source', type=Path,
                    help='Directory containing preserved pre-change engine modules; all numerical checks stay enabled')
parser.add_argument('--out', type=Path, required=True)
parser.add_argument('--prefix-only', action='store_true',
                    help='Time only the first four safe N=24 sweeps, without correlators')
args = parser.parse_args()
if args.baseline_source:
    required = ('afqmc.py', 'correlators.py', 'mala.py')
    missing = [name for name in required if not (args.baseline_source / name).is_file()]
    if missing:
        parser.error('Baseline source is missing preserved modules: ' + ', '.join(missing))
version = 'baseline' if args.baseline_source else 'after'
root = Path(__file__).resolve().parents[1]
pkg = types.ModuleType('timed_engine')
pkg.__path__ = ([str(args.baseline_source.resolve())] if args.baseline_source else [])
pkg.__path__.append(str(root / 'so5_sphere_qmc'))
sys.modules['timed_engine'] = pkg
af = importlib.import_module('timed_engine.afqmc')
co = importlib.import_module('timed_engine.correlators')
resources = importlib.import_module('timed_engine.resources')
banded = importlib.import_module('timed_engine.banded')
mala = importlib.import_module('timed_engine.mala')


def median_time(fn, repeats=5, number=1):
    """Warm once, then return per-operation times for independent samples."""
    fn()
    times = []
    for _ in range(repeats):
        start = time.perf_counter()
        for _ in range(number):
            fn()
        times.append((time.perf_counter() - start) / number)
    return dict(median_seconds=float(np.median(times)), samples_seconds=times, calls_per_sample=number)


def update_seconds(phases):
    """Production update phases, including amortized backward-stack rebuilds."""
    names = ('assemble', 'expm', 'pcn_weight', 'qr_left', 'qr_right')
    return sum(phases.get(name, {}).get('seconds', 0.) for name in names)


rows = []
with threadpool_limits(limits=1):
    runtime = dict(python=sys.version, executable=sys.executable, platform=platform.platform(),
                   numpy=np.__version__, scipy=scipy.__version__, pools=threadpool_info())
    for n, theta in ((12, 6.4), (24, 8.0)):
        if args.prefix_only and n != 24:
            continue
        dt, step = .05, .5
        slices = int(round(theta / dt))
        seed = 12345 + n
        lag_steps = [0, 1, 2, 4]
        midpoint = slices // 2
        fixed_pairs = [(midpoint - d // 2, midpoint + (d - d // 2)) for d in lag_steps]
        full_pairs, _ = co.build_time_pairs(slices, lag_steps, n_anchors=1)
        row = dict(n=n, theta=theta, slices=slices, dt=dt, g=1., chains=1,
                   seed=seed, warmup=5, sweeps=5, method='pcn', backend='banded',
                   step=step, auto_tune_step=False, bridge_weight=0.,
                   avg_spatial=True, n_anchors=1, min_buffer=0, measure_every=1,
                   correlator_tau_steps=lag_steps,
                   full_run_pairs=full_pairs, fixed_kernel_pairs=fixed_pairs,
                   pair_note='Full run uses five reflection-symmetric pairs; fixed kernel uses four pairs, one per lag.')
        timer = resources.PhaseTimer()
        start = time.perf_counter()
        if args.prefix_only:
            row.update(warmup=3, sweeps=1, correlator_tau_steps=[],
                       full_run_pairs=[], fixed_kernel_pairs=[], pair_note='No correlators in prefix mode.')
            try:
                af.run_chains_raw(n, 1., theta, slices, 3, 1, 1, seed, step,
                                 method='pcn', backend='banded', timer=timer)
                phases = timer.to_dict()
                updates = update_seconds(phases)
                row['common_valid_prefix'] = dict(
                    status='ok', seconds=time.perf_counter() - start,
                    phases=phases, slice_update_ms=1000 * updates / (4 * slices))
            except Exception as exc:
                row['common_valid_prefix'] = dict(
                    status='aborted', error=repr(exc), phases=timer.to_dict())
            rows.append(row)
            print(json.dumps(row), flush=True)
            continue
        try:
            af.run_chains_raw(n, 1., theta, slices, 5, 5, 1, seed, step,
                             method='pcn', backend='banded', timer=timer,
                             correlator_tau_steps=lag_steps, n_anchors=1)
            phases = timer.to_dict()
            updates = update_seconds(phases)
            corr = sum(phases.get(k, {}).get('seconds', 0.)
                       for k in ('correlator_greens', 'correlator_wick'))
            row['full_run'] = dict(
                status='ok', seconds=time.perf_counter() - start, phases=phases,
                slice_update_ms=1000 * updates / (10 * slices),
                correlator_ms_per_pair=1000 * corr / phases['correlator_wick']['calls'])
        except Exception as exc:
            phases = timer.to_dict()
            row['full_run'] = dict(status='aborted', error=repr(exc),
                                   seconds=time.perf_counter() - start, phases=phases)
            count = phases.get('assemble', {}).get('calls', 0)
            if count:
                updates = update_seconds(phases)
                row['full_run']['observed_pre_abort_slice_ms'] = 1000 * updates / count
                row['full_run']['observed_slice_calls'] = count
                row['full_run']['timing_note'] = (
                    'Partial run through failing sweep; not a completed sampler timing.')
        # The same seeded initial configuration is used in both versions.
        # Every legacy and current stability check remains enabled.
        rng = np.random.default_rng(seed)
        channels = banded.BandedChannels(n, 1., theta / slices)
        fields = rng.normal(size=(slices, 1, channels.n_fields))
        layers = np.stack([mala._batched_expm(channels.assemble(f)) for f in fields])
        try:
            cache = co.PropagatorCache(layers)
            t = midpoint
            right, left = cache.q_up[t], cache.l_up[t + 1]
            transport = None
            if hasattr(af, 'FrameTransport'):
                transport = af.FrameTransport(af._trial(n, 1))
                for layer in layers[:t]:
                    transport.advance(layer)
                right = transport.q

            def update_kernel():
                proposal = math.sqrt(1 - step**2) * fields[t] + step * rng.normal(size=fields[t].shape)
                new = mala._batched_expm(channels.assemble(proposal))
                old_tot = mala.eval_bridged_log_weights_and_drift(
                    fields[t], channels, left, right, layers[t], want_drift=False)[1]
                new_tot = mala.eval_bridged_log_weights_and_drift(
                    proposal, channels, left, right, new, want_drift=False)[1]
                accepted = np.log(rng.random(1)) < new_tot - old_tot
                selected = np.where(accepted[:, None, None], new, layers[t])
                if transport is None:
                    _, factor = np.linalg.qr(selected @ right)
                    af._log_abs_diag_det(factor)
                else:
                    copy(transport).advance(selected)
            row['fixed_input_slice_kernel'] = median_time(update_kernel, 11, 20)
            row['fixed_input_slice_kernel']['scope'] = (
                'Proposal RNG, assembly/expm, old/new production weight evaluator, '
                'accept/select layer, production right-frame advance; excludes '
                'field-state persistence and amortized left rebuild.')
            estimator = co.CorrelatorEstimator(n, 1.)

            def correlator_kernel():
                current = co.PropagatorCache(layers)
                for _, greens in current.iter_pairs(fixed_pairs):
                    estimator.evaluate_pair(greens)
            row['fixed_input_correlator_4_pairs_including_cache'] = median_time(correlator_kernel, 5)
            row['reference_cache_note'] = 'All stability checks enabled on seeded initial configuration.'
        except Exception as exc:
            row['fixed_input_error'] = repr(exc)
        rows.append(row)
        print(json.dumps(row), flush=True)

hashes = {name: hashlib.sha256(Path(module.__file__).read_bytes()).hexdigest()
          for name, module in (('afqmc.py', af), ('correlators.py', co), ('mala.py', mala),
                               ('banded.py', banded), ('resources.py', resources))}
if hasattr(af, 'FrameTransport'):
    source = Path(importlib.import_module('timed_engine.stabilization').__file__)
    hashes['stabilization.py'] = hashlib.sha256(source.read_bytes()).hexdigest()
hashes['benchmark_stability.py'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
out = dict(version=version, runtime=runtime, source_sha256=hashes, rows=rows)
args.out.parent.mkdir(parents=True, exist_ok=True)
args.out.write_text(json.dumps(out, indent=2), encoding='utf-8')

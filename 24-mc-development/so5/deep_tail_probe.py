"""Temporary read-only certificate instrumentation of short sampled paths."""
import json
import time
from pathlib import Path
import numpy as np
from so5_sphere_qmc.afqmc import run_chains_raw
from so5_sphere_qmc.stabilization import FrameTransport, MAX_CERTIFIED_RADIUS

original_update = FrameTransport._update
current = None


def observe(self, *args, **kwargs):
    global current
    result = original_update(self, *args, **kwargs)
    inflation = 1.0 + self.slack
    a = self.gain * self.constant * inflation
    b = self.gain * self.linear * inflation
    c = self.gain * self.quadratic * inflation
    a0 = a * inflation / (1.0 - b)
    a2 = c * inflation / (1.0 - b)
    current['updates'] += int(np.size(self.radius))
    current['radius_max'] = max(current['radius_max'], float(np.max(self.radius)))
    current['gain_max'] = max(current['gain_max'], float(np.max(self.gain)))
    current['discriminant_max'] = max(current['discriminant_max'], float(np.max(4*a0*a2)))
    current['linear_denominator_min'] = min(current['linear_denominator_min'], float(np.min(1-b)))
    current['normalized_contraction_margin_min'] = min(
        current['normalized_contraction_margin_min'], float(np.min(1-2*a2*self.radius)))
    current['ball_contraction_margin_min'] = min(
        current['ball_contraction_margin_min'], float(np.min(1-b-2*c*self.radius)))
    return result


FrameTransport._update = observe
started = time.perf_counter()
records = []
for seed in range(8300, 8332):
    current = dict(seed=seed, updates=0, radius_max=0.0, gain_max=0.0,
                   discriminant_max=0.0, linear_denominator_min=1.0,
                   normalized_contraction_margin_min=1.0,
                   ball_contraction_margin_min=1.0)
    one_started = time.perf_counter()
    try:
        raw = run_chains_raw(12, 1.0, 8.0, 400, 0, 3, 1, seed, 0.08,
                             method='mala', backend='banded', bridge_weight=0.25,
                             auto_tune_step=False)
        current['acceptance'] = float(np.mean(raw['accepts']) / 1200)
        current['status'] = 'completed'
    except Exception as exc:
        current['status'] = 'failed'
        current['exception'] = repr(exc)
    current['seconds'] = time.perf_counter() - one_started
    current['cap_headroom'] = (MAX_CERTIFIED_RADIUS / current['radius_max']
                               if current['radius_max'] else float('inf'))
    records.append(current)
    print(json.dumps(current, sort_keys=True), flush=True)
summary = dict(
    n=12, g=1.0, theta=8.0, dt=0.02, slices=400, chains_per_seed=1,
    seeds=[8300, 8331], independent_seeds=32, warmup=0, sweeps=3,
    step=0.08, bridge_weight=0.25, method='mala',
    scope='short empirical probe, not equilibrated and not production-tail coverage',
    total_seconds=time.perf_counter()-started,
    completed=sum(r['status']=='completed' for r in records),
    failed=sum(r['status']=='failed' for r in records),
    updates=sum(r['updates'] for r in records),
    radius_max=max(r['radius_max'] for r in records),
    cap_headroom_min=min(r['cap_headroom'] for r in records),
    discriminant_max=max(r['discriminant_max'] for r in records),
    gain_max=max(r['gain_max'] for r in records),
    linear_denominator_min=min(r['linear_denominator_min'] for r in records),
    normalized_contraction_margin_min=min(r['normalized_contraction_margin_min'] for r in records),
    ball_contraction_margin_min=min(r['ball_contraction_margin_min'] for r in records),
)
Path('.tmp_deep_tail_probe.json').write_text(json.dumps(dict(summary=summary, records=records), indent=2)+'\n', encoding='utf-8')
print(json.dumps(summary, sort_keys=True), flush=True)

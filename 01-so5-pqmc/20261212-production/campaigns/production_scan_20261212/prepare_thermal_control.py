#!/usr/bin/env python3
"""Construct the four additional N8 thermalization controls, without submission."""
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'dqcp_standalone'))
from frontend.config import validate
from frontend.rng import initial_state

OLD = ROOT / 'campaigns' / 'production_pilot_20261212_proposal'
OUT = ROOT / 'campaigns' / 'thermal_control_20261212'
NAMES = ('pilot_N8_g0p5_theta18p40_gaussian',
         'pilot_N8_g0p5_theta18p40_zeros',
         'pilot_N8_g1p0_theta13p76_gaussian',
         'pilot_N8_g1p0_theta13p76_zeros')
NEW_SEED = 2026121219001


def dump(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2)+'\n', encoding='utf8')


def main():
    OUT.mkdir(exist_ok=False)
    (OUT/'configs').mkdir()
    prior = json.loads((OLD/'plan.json').read_text(encoding='utf8'))
    prior_states = set()
    for point in prior['points']:
        cfg = json.loads((OLD/'configs'/point['config']).read_text(encoding='utf8'))
        for chain in point['chains']:
            prior_states.add(initial_state(cfg['root_seed'], cfg['task_id'], chain).tobytes())
    if len(prior_states) != 5120:
        raise ValueError('original plan contains repeated initial states')
    points, comparison, states = [], [], set()
    for old_name in NAMES:
        old_cfg = json.loads((OLD/'configs'/f'{old_name}.json').read_text(encoding='utf8'))
        cfg = dict(old_cfg)
        cfg['root_seed'] = NEW_SEED
        cfg['task_id'] = 'thermal3200_20261212_' + old_name
        cfg['warmup'] = 3200
        validate(cfg)
        name = old_name.replace('pilot_', 'thermal3200_', 1) + '.json'
        path = OUT/'configs'/name
        dump(path, cfg)
        for chain in range(16):
            state = initial_state(cfg['root_seed'], cfg['task_id'], chain).tobytes()
            if state in prior_states or state in states:
                raise ValueError('duplicate stream')
            states.add(state)
        points.append(dict(config=name, chains=list(range(16))))
        comparison.append(dict(original=old_name+'.json', new=name,
                               old_config_sha256=hashlib.sha256((OLD/'configs'/f'{old_name}.json').read_bytes()).hexdigest(),
                               new_config_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    dump(OUT/'plan.json', dict(points=points))
    dump(OUT/'registration.json', dict(
        scope='Exploratory controls; parameters selected after previous data; not blind.',
        previous_plan_sha256=hashlib.sha256((OLD/'plan.json').read_bytes()).hexdigest(),
        old_warmup=1600, new_warmup=3200, chains_per_group=16,
        root_seed=NEW_SEED, comparisons=comparison,
        primary_diagnostics=['energy', 'm2', 'phi_para', 'current_J'],
        windows=[[0.48, 0.8], [0.6, 1.0]],
        analysis='Compare each new group with its corresponding original group and compare zero-minus-gaussian at both warmups. Groups are independent; retain whole-chain jackknife errors, 4-group interactions and B3-B1 paired deletions. Record weights, acceptance, autocorrelation and numerical diagnostics.',
        limitations=['Only 16 chains per group; inconclusive comparisons must not count as convergence.',
                     'Selected after examining earlier outcomes; no global significance claim.',
                     'Different warmup can change adaptation history; do not claim paired trajectories.',
                     'Does not replace projection, time-step, plateau or 1024-chain production tests.']))
    print(json.dumps({'configs':len(points), 'new_streams':len(states),
                      'prior_streams':len(prior_states), 'output':str(OUT)}))


if __name__ == '__main__':
    main()

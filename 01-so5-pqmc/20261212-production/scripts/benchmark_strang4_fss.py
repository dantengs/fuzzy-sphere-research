"""Local finite-projection ED comparison of joint and discrete Strang sampling.

Run in WSL after make -C cpp_cpu. No scheduler or remote compute is used.
Whole independent chains, rather than individual sweeps, define the errors.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
from pathlib import Path
import sys
import time

os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from scipy.sparse.linalg import expm_multiply
from cpp_cpu.wrapper import run_chains_cpp
from so5_sphere_qmc.afqmc import _measurement_summary
from so5_sphere_qmc.angular import fss_observables_ed, summarize_fss
from so5_sphere_qmc.ed import hamiltonian

INTERPRETATION = (
    'Finite-theta ED reference; Monte Carlo errors may hide time-step bias. '
    'Cross-channel Strang splitting removes the leading mixed-channel error, '
    'but noncommuting within-channel Gaussian HS generators can retain O(dt) '
    'effective-Hamiltonian bias. Neither global second-order nor fourth-order '
    'convergence to the exact Hamiltonian is guaranteed by this construction.'
)


def endpoint_rates(rows):
    """Descriptive two-endpoint exponents only when both signed biases resolve."""
    result = []
    for n, mode in sorted({(row['n'], row['propagator']) for row in rows}):
        group = sorted((row for row in rows if row['n'] == n and row['propagator'] == mode),
                       key=lambda row: row['dt'])
        if len(group) < 2:
            continue
        low, high = group[0], group[-1]
        for observable in ('energy', 'm2'):
            a, b = low['comparisons'][observable], high['comparisons'][observable]
            entry = dict(n=n, propagator=mode, observable=observable,
                         dt_low=low['dt'], dt_high=high['dt'],
                         status='unresolved_endpoint_bias', exponent=None, exponent_se=None)
            if abs(a['z'] or 0) > 2 and abs(b['z'] or 0) > 2 and a['bias']*b['bias'] > 0:
                logscale = np.log(high['dt']/low['dt'])
                entry.update(status='descriptive_only_not_asymptotic_order',
                             exponent=float(np.log(b['bias']/a['bias'])/logscale),
                             exponent_se=float(np.hypot(a['se']/a['bias'], b['se']/b['bias'])/logscale))
            result.append(entry)
    return result


def ed_reference(n, g, theta):
    states, h = hamiltonian(n, g)
    trial = np.zeros(len(states))
    bits = sum((1 << (4*m)) | (1 << (4*m+3)) for m in range(n))
    trial[states.index(bits)] = 1.
    state = expm_multiply(-theta*.5*h, trial)
    state /= np.linalg.norm(state)
    return dict(energy=float(state @ (h @ state)),
                **fss_observables_ed(states, state, n, n-1))


def measure_case(task):
    n, dt, propagator, cfg, seed = task
    slices = round(cfg['theta']/dt)
    if slices < 2 or slices % 2 or not np.isclose(slices*dt, cfg['theta']):
        raise ValueError('theta/dt must be a positive even integer')
    start = time.perf_counter()
    raw = run_chains_cpp(n, cfg['g'], cfg['theta'], slices, cfg['warmup'], cfg['sweeps'],
                         cfg['chains'], seed, cfg['step'], method='pcn',
                         propagator=propagator, fss_lmax=n-1, bridge_weight=.25,
                         auto_tune_step=True, avg_spatial=True)
    stats = _measurement_summary(raw['samples'], raw['weights'])
    fss = summarize_fss(raw['fss_samples'], lmax=n-1, weights=raw['weights'])
    ref = ed_reference(n, cfg['g'], cfg['theta'])
    comparisons = {}
    for name in ('energy', 'm2', 'm5_pow4'):
        source = stats if name != 'm5_pow4' else fss
        value, error = source[name], source[name+'_se']
        comparisons[name] = dict(mean=value, se=error, ed=ref[name],
                                  bias=value-ref[name], z=(value-ref[name])/error if error else None)
    for name in ('s_para', 's_perp', 's_curr'):
        comparisons[name] = [dict(mean=v, se=e, ed=r, bias=v-r, z=(v-r)/e if e else None)
                             for v, e, r in zip(fss[name], fss[name+'_se'], ref[name])]
    return dict(n=n, dt=dt, slices=slices, propagator=propagator, seed=seed,
                seconds=time.perf_counter()-start, acceptance=float(np.mean(raw['accepts'])/(cfg['sweeps']*slices)),
                tuned_step=raw['tuned_step'], comparisons=comparisons,
                fss_chain_means=fss['fss_chain_means'],
                energy_chain_means=stats['energy_chain_means'],
                reweight_ess_fraction=stats['reweight_ess_fraction'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n', type=int, nargs='+', default=[2, 3, 4])
    parser.add_argument('--dts', type=float, nargs='+', default=[.025, .05, .1])
    parser.add_argument('--g', type=float, default=1.)
    parser.add_argument('--theta', type=float, default=.4)
    parser.add_argument('--chains', type=int, default=32)
    parser.add_argument('--sweeps', type=int, default=512)
    parser.add_argument('--warmup', type=int, default=128)
    parser.add_argument('--step', type=float, default=.6)
    parser.add_argument('--workers', type=int, default=3)
    parser.add_argument('--output', default='results/strang4_fss/benchmark.json')
    parser.add_argument('--refresh-metadata', action='store_true')
    args = parser.parse_args()
    cfg = vars(args).copy()
    output = Path(args.output)
    if args.refresh_metadata:
        document = json.loads(output.read_text())
        document['interpretation'] = INTERPRETATION
        document['endpoint_rates'] = endpoint_rates(document['rows'])
        output.write_text(json.dumps(document, indent=2, allow_nan=False)+'\n')
        print(json.dumps(document['endpoint_rates'], indent=2))
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    document = dict(configuration=cfg, rows=[], uncertainty='delete-one-independent-chain jackknife',
                    interpretation=INTERPRETATION,
                    completed=False)
    tasks = [(n, dt, mode, cfg, 128100+1000*n+100*i+j)
             for n in args.n for i, dt in enumerate(args.dts) for j, mode in enumerate(('joint', 'strang4'))]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = [pool.submit(measure_case, task) for task in tasks]
        for job in as_completed(jobs):
            row = job.result()
            document['rows'].append(row)
            output.write_text(json.dumps(document, indent=2, allow_nan=False)+'\n')
            print(json.dumps({k: row[k] for k in ('n', 'dt', 'propagator', 'seconds', 'acceptance')}
                             | {'energy': row['comparisons']['energy'], 'm2': row['comparisons']['m2']}), flush=True)
    document['rows'].sort(key=lambda r: (r['n'], r['dt'], r['propagator']))
    document['completed'] = True
    document['endpoint_rates'] = endpoint_rates(document['rows'])
    output.write_text(json.dumps(document, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()

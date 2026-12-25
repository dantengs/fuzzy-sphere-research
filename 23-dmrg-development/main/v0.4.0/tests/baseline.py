"""Post-run comparison for previously released vacuum/S pairs only (no solver imports)."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re

TRIALS = {4: 'N04-03', 5: 'N05-02', 6: 'N06-01', 7: 'N07-01', 8: 'N08-01', 10: 'N10-01'}
ARCHIVE = Path(__file__).resolve().parents[2] / 'v0.3.0' / 'results_cluster' / 'v0.3.0'
RESIDUALS = ('H_residual', 'L2_residual', 'C2_residual', 'parity_residual')


def baseline(N, archive=ARCHIVE, logs=None):
    """Extract the uninterrupted v0.3.0 run. Optional logs is the v0.3.0 cluster root."""
    name = TRIALS[N]
    data = (Path(archive) / (name + '.json')).read_bytes()
    raw = json.loads(data)
    cfg, pair = raw['config'], raw['runs']['pair']
    steps = [cfg['sweeps']] * len(cfg['dims']) + [2]
    if cfg['N'] != N or pair['bonds'] != sum(steps) * (2*N-1):
        raise ValueError('wrong or incomplete double-root baseline')
    out = dict(trial=name, sha256=hashlib.sha256(data).hexdigest(),
               N=N, g=cfg['g'], threads=cfg['threads'], sweeps=sum(steps),
               reference=raw['reference']['energies'][:2], energies=raw['prediction']['energies'][:2],
               checks=pair['final'], drift=pair['drift'], verification=pair.get('verification'),
               dmrg_s=pair['dmrg_s'], peak_kib=pair['peak_kib'], wall_s=pair['wall_s'],
               whole_trial_passed=raw['passed'])
    stages = []
    for m, count, stage in zip(cfg['dims']+[cfg['dims'][-1]], steps,
                               pair.get('stages', [dict(used=n) for n in pair['used']])):
        stages.append(dict(M=m, sweeps=count, dmrg_s=stage.get('sweep_s'),
                           scan=stage.get('scan'), used=stage.get('used')))
    if len(stages) != len(steps):
        raise ValueError('incomplete stages')
    if logs is not None:
        directory = Path(logs) / name / 'pair'
        result = (directory / 'result.json').read_bytes()
        log = (directory / 'full.log').read_bytes()
        run = json.loads(result)
        times = [float(t) for t in re.findall(rb'(?m)^Time sweep\s*=\s*([\d.]+)', log)]
        if (run['freeze_id'] != raw['freeze_id'] or run['target'] != 'pair' or run['resumed']
                or run['config'] != cfg or len(times) != sum(steps)
                or len(run['records']) != len(stages) or run['records'][-1]['energies'] != out['energies']
                or not math.isclose(sum(r['dmrg_s'] for r in run['records']),out['dmrg_s'],rel_tol=1e-13)):
            raise ValueError('cluster trace does not match archived baseline')
        out.update(result_sha256=hashlib.sha256(result).hexdigest(),
                   log_sha256=hashlib.sha256(log).hexdigest())
        start = 0
        for s, record in zip(stages, run['records']):
            end = start + s['sweeps']
            if record['M'] != s['M'] or len(record['aux_sweeps']) != s['sweeps']:
                raise ValueError('inconsistent block2 schedule')
            s.update(energies=record['energies'], used=record['used'], dmrg_s=record['dmrg_s'],
                     sweep_body_s=times[start:end], post_measure_hwm_kib=record['rss_kib'])
            start = end
    out['stages'] = stages
    return out


def compare(candidate, archive=ARCHIVE):
    """Compare independently verified *physical* observables, not auxiliary local Ritz values."""
    new = candidate
    old = baseline(new['N'], archive)
    if new['g'] != old['g'] or len(new['energies']) != 2:
        raise ValueError('expected reference coupling and two energies [vacuum, S]')
    for k in ('threads', 'dmrg_s', 'peak_kib', 'sweeps'):
        if not math.isfinite(new[k]) or new[k] <= 0:
            raise ValueError('invalid '+k)
    if any(type(new[k]) is not int for k in ('threads', 'sweeps')):
        raise ValueError('integer thread and one-way sweep counts required')
    if not all(map(math.isfinite, new['energies'])) or not new['energies'][0] < new['energies'][1]:
        raise ValueError('invalid or unordered physical energies')
    checks = new.get('checks') or []
    if len(checks) not in (0, 2):
        raise ValueError('expected zero or two verification records')
    strict, historical, missing = [], [], []
    errors = []

    def gate(name, value, tolerance, previous=0.):
        if not math.isfinite(value):
            raise ValueError('nonfinite '+name)
        if abs(value) > tolerance:
            strict.append(name)
        if abs(value) > max(tolerance, abs(previous)):
            historical.append(name)

    for i, root in enumerate(('vacuum.', 'S.')):
        err = abs(new['energies'][i] - old['reference'][i])
        errors.append(err)
        ref = old['checks'][i]
        gate(root+'energy', err, 1e-8, old['energies'][i] - old['reference'][i])
        row = checks[i] if checks else {}
        for k in ('energy', 'L2', 'C2', 'parity', *RESIDUALS):
            if row.get(k) is None:
                missing.append(root+k)
            elif k == 'energy':
                gate(root+'reconstruction', row[k] - new['energies'][i], 1e-8)
            elif k == 'parity':
                gate(root+k, abs(row[k])-1, 1e-7, abs(ref[k])-1)
            elif k in RESIDUALS:
                if row[k] < 0:
                    raise ValueError('negative '+k)
                gate(root+k, row[k], 1e-6, ref[k])
            else:
                gate(root+k, row[k], 1e-7, ref[k])
        if 'norm' in row:
            gate(root+'norm', row['norm']-1, 1e-8)
        if 'gram_error' in row:
            gate(root+'gram_error', row['gram_error'], 1e-7)
    if checks and all(row.get('parity') is not None for row in checks):
        gate('pair.relative_parity', checks[0]['parity']*checks[1]['parity']-1, 1e-7,
             old['checks'][0]['parity']*old['checks'][1]['parity']-1)
    matched = not (historical or missing)
    same_threads = new['threads'] == old['threads']
    # This quotient assumes a complete, cold-start trajectory on comparable hardware.
    return dict(trial=old['trial'], baseline_sha256=old['sha256'], energy_abs_error=errors,
                strict_pair_observables=not (strict or missing), strict_failures=strict,
                historical_noninferior=matched, historical_failures=historical, missing=missing,
                same_threads=same_threads, old_sweeps=old['sweeps'], new_sweeps=new['sweeps'],
                old_dmrg_s=old['dmrg_s'], new_dmrg_s=new['dmrg_s'],
                old_peak_kib=old['peak_kib'], new_peak_kib=new['peak_kib'],
                peak_no_growth=new['peak_kib'] <= old['peak_kib'],
                cold_scan_ratio_if_comparable=(old['dmrg_s']/new['dmrg_s']
                                               if matched and same_threads else None))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('result', nargs='?', type=Path)
    parser.add_argument('--N', type=int, choices=TRIALS, default=10)
    parser.add_argument('--archive', type=Path, default=ARCHIVE)
    parser.add_argument('--logs', type=Path)
    args = parser.parse_args()
    summary = (compare(json.loads(args.result.read_bytes()), args.archive) if args.result
               else baseline(args.N, args.archive, args.logs))
    print(json.dumps(summary, indent=2, allow_nan=False))

"""Mechanical post-lock comparison for PLAN_GROUND.md; no sampler imports."""
import argparse
from collections import Counter, defaultdict
import csv
from itertools import combinations
import json
import math
from pathlib import Path
from zipfile import BadZipFile

import numpy as np

BETAS, DTS = (.5, 1., 2., 4.), (.025, .0125)
GROUPS, BLOCKS, OBS = ('first', 'second', 'full'), (128, 256), ('E', 'x')
TASKS, KEEP = 288, 131072
MC_PIN = 'fee053a99b2f94d134de9dda417a5c2642627e66'
ED_PIN = '58f44b35f02e865319e8653f6f7ba7d528c1aece'


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float('nan')


def finite(*x):
    return all(math.isfinite(num(v)) for v in x)


def read(path, kind, errors):
    try:
        if kind == 'npz':
            with np.load(path, allow_pickle=False) as data:
                return {k: data[k] for k in data.files}
        with path.open(encoding='utf-8', newline='') as stream:
            return list(csv.DictReader(stream)) if kind == 'csv' else json.load(stream)
    except (OSError, ValueError, KeyError, EOFError, BadZipFile) as exc:
        errors.append(f'{path.name}: {type(exc).__name__}')
        return [] if kind == 'csv' else {}


def array(data, key, shape):
    try:
        a = np.asarray(data[key], dtype=float)
        if a.shape == shape:
            return a
    except (KeyError, TypeError, ValueError):
        pass
    return np.full(shape, np.nan)


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(x) if math.isfinite(x) else None
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def write_csv(path, rows):
    with path.open('x', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(clean(rows))


def indices(task):
    cell, chain = divmod(task, 4)
    pair, d = divmod(cell, 2)
    p, b = divmod(pair, 4)
    return p, b, d, chain


def task_id(p, b, d, chain):
    return ((4*p+b)*2+d)*4+chain


def agreement(delta, se, cap, allowance):
    tolerance = min(cap, 4*se+allowance) if finite(se) else num(None)
    return tolerance, bool(finite(delta, se) and se >= 0 and abs(delta) <= tolerance)


def reference_uncertainties(row):
    # Exact prospective diagnostics from REFERENCE_DIAGNOSTICS.md. These are
    # numerical consistency estimates, not certified exact-arithmetic errors.
    q, eta, gap, orth, r = (row[k] for k in ('q', 'eta', 'cluster_gap', 'orthogonality', 'projection_residual'))
    a = math.sqrt(q) if finite(q) and q >= 0 else num(None)
    da = min(1., orth+2*eta/(gap-2*eta)) if finite(eta, gap, orth) and gap > 2*eta else num(None)
    bound = 5*abs(row['h'])+6*max(9.5, abs(row['V1'])) if finite(row['h'], row['V1']) else num(None)
    return dict(E0_uncertainty=eta, x0_uncertainty=2*da/a if finite(a, da) and a > 0 else num(None),
                E_beta_uncertainty=2*bound*r, x_beta_uncertainty=2*r,
                support_amplitude=a, support_amplitude_uncertainty=da, hamiltonian_norm_bound=bound)


def compare(mc_dir, ed_dir, output):
    input_errors = []
    raw_ref = read(ed_dir/'ground.csv', 'csv', input_errors)
    if len(raw_ref) != 36:
        input_errors.append(f'ground.csv has {len(raw_ref)} rows; expected 36')
    references, ref_by_cell = [], {}
    for p in range(9):
        for b, beta in enumerate(BETAS):
            matches = [r for r in raw_ref if num(r.get('p')) == p and num(r.get('beta')) == beta]
            source = matches[0] if len(matches) == 1 else {}
            r = dict(p=p, beta=beta, V0=9.5, V1=(1.8, 2., 2.2)[p % 3], h=(2.844, 3.160, 3.476)[p // 3])
            identity = bool(source) and all(num(source.get(k)) == v for k, v in r.items())
            for key in ('E_beta', 'x_beta', 'E0', 'x0', 'q', 'multiplicity', 'q_low', 'q_high',
                        'cluster_gap', 'cluster_width', 'eta', 'hermiticity', 'eigen_residual',
                        'orthogonality', 'projection_residual'):
                r[key] = num(source.get(key))
            r.update(reference_uncertainties(r))
            r.update(source=source.get('source', ''), julia=source.get('julia', ''),
                     fuzzified=source.get('fuzzified', ''), ground_failure=source.get('ground_failure', 'missing'),
                     finite_failure=source.get('finite_failure', 'missing'))
            checks = dict(identity=identity and r['source'] == ED_PIN,
                          ground_flag=source.get('ground_failure') == '', finite_flag=source.get('finite_failure') == '',
                          support=finite(r['q'], r['q_low'], r['q_high'], r['support_amplitude'], r['support_amplitude_uncertainty']) and
                          0 < r['q_low'] <= r['q'] <= r['q_high'] <= 1 and r['support_amplitude'] > r['support_amplitude_uncertainty'],
                          multiplicity=finite(r['multiplicity'], r['cluster_gap'], r['cluster_width'], r['eta']) and
                          1 <= r['multiplicity'] <= 252 and r['multiplicity'].is_integer() and
                          0 <= r['cluster_width'] <= 2*r['eta'] and r['cluster_gap'] > 4*r['eta'],
                          residuals=finite(r['eta']) and r['eta'] >= 0 and r['projection_residual'] < 1 and
                          all(finite(r[k]) and 0 <= r[k] <= 1e-8 for k in
                              ('hermiticity', 'eigen_residual', 'orthogonality', 'projection_residual')),
                          targets=finite(r['E_beta'], r['x_beta'], r['E0'], r['x0']),
                          uncertainties=all(finite(r[k]) and 0 <= r[k] <= 1e-8 for k in
                                            ('E_beta_uncertainty', 'x_beta_uncertainty', 'E0_uncertainty', 'x0_uncertainty')))
            for observable, cap in zip(OBS, (.07, .014)):
                offset = r[observable+'_beta']-r[observable+'0']
                r[observable+'_projection_bias'] = offset
                checks[observable+'_deep_projection'] = b < 2 or (finite(offset) and abs(offset) <= cap)
            r.update({'check_'+k: bool(v) for k, v in checks.items()})
            r['failed_checks'] = ' | '.join(k for k, v in checks.items() if not v)
            r['passed'] = not r['failed_checks']
            references.append(r)
            ref_by_cell[p, b] = r
    rows, selected, task_errors, metadata = [], {}, {}, {}
    for task in range(TASKS):
        p, b, d, chain = indices(task)
        errors = []
        meta = read(mc_dir/f't{task:03}.json', 'json', errors)
        data = read(mc_dir/f't{task:03}.npz', 'npz', errors)
        expected = dict(task=task, p=p, N=5, V0=9.5, V1=(1.8, 2., 2.2)[p % 3],
                        h=(2.844, 3.160, 3.476)[p // 3], beta=BETAS[b], theta=BETAS[b]/2,
                        dt=DTS[d], warm=(512, 2048)[chain//2], keep=KEEP)
        if not all(num(meta.get(k)) == v for k, v in expected.items()) or meta.get('hot') != bool(chain % 2):
            errors.append('MC task identity missing/inconsistent')
        if meta.get('version') != 'ground-statistics-r2' or meta.get('seed') != [2026123001, 5, p, b, d, chain]:
            errors.append('MC version or stream identity differs')
        if meta.get('source') != MC_PIN:
            errors.append('MC source differs from reviewed pin')
        if meta.get('failure'):
            errors.append(meta['failure'])
        samples = np.asarray(data.get('samples', np.empty((0, 6))))
        if samples.ndim != 2 or samples.shape[1] != 6:
            samples = np.empty((0, 6))
            errors.append('sample columns missing/inconsistent')
        if len(samples) != KEEP or not np.isfinite(samples).all():
            errors.append('missing, partial or nonfinite production rows')
        acceptance = float(samples[:, 5].real.mean()) if len(samples) else num(None)
        condition = float(samples[:, 4].real.max()) if len(samples) else num(None)
        metadata[str(task)], task_errors[task] = meta, errors
        for group, part in zip(GROUPS, (samples[:KEEP//2], samples[KEEP//2:], samples)):
            stats, positive = {}, {}
            for block in BLOCKS:
                prefix = f'{group}_{block}_'
                stats[block] = {k: array(data, prefix+k, (3,)) for k in ('value', 'se', 'bias', 'max_delete')}
                stats[block].update(cov=array(data, prefix+'cov', (3, 3)),
                                    g=array(data, prefix+'g', (4,)), ess=array(data, prefix+'ess', (4,)))
                positive[block] = False
                if len(part) >= 2*block and len(part) % block == 0:
                    means = part[:, 0].real.reshape(-1, block).mean(axis=1)
                    mean = means.mean()
                    deleted = (len(means)*mean-means)/(len(means)-1)
                    positive[block] = bool(finite(mean) and mean > 0 and np.isfinite(deleted).all() and (deleted > 0).all())
            primary = stats[256]
            all_finite = all(np.isfinite(v).all() for s in stats.values() for v in s.values())
            mixing = all((s['g'] > 0).all() and (s['g'] <= 64).all() and
                         (s['ess'] >= (128 if group == 'full' else 64)).all() for s in stats.values())
            for j, observable in enumerate(OBS, 1):
                s128, s256 = stats[128]['se'][j], primary['se'][j]
                ratio = s256/s128 if finite(s128) and s128 > 0 else num(None)
                cap = ((.06, .012) if group == 'full' else (.09, .018))[j-1]
                checks = dict(files=not errors, acceptance=finite(acceptance) and .10 <= acceptance <= .99,
                    numerical=finite(condition) and condition <= 1e10, finite_statistics=all_finite,
                    mixing=bool(mixing), positive_denominators=all(positive.values()),
                    phase=finite(primary['value'][0], primary['se'][0]) and primary['value'][0]-4*primary['se'][0] >= .10,
                    block_stability=finite(s128, s256, ratio) and s128 > 0 and s256 > 0 and .60 <= ratio <= 1.65,
                    precision=finite(s256) and 0 < s256 <= cap,
                    bias=finite(primary['bias'][j], s256) and abs(primary['bias'][j]) <= .5*s256,
                    deletion=finite(primary['max_delete'][j], s256) and primary['max_delete'][j] <= .8*s256)
                for block in BLOCKS:
                    s = stats[block]
                    ref = ref_by_cell[p, b]
                    row = dict(task=task, p=p, beta=BETAS[b], dt=DTS[d], chain=chain,
                               start='hot' if chain % 2 else 'cold', warm=expected['warm'], group=group,
                               block=block, comparison_block=block == 256, observable=observable,
                               available_samples=len(part), value=s['value'][j], se=s['se'][j], bias=s['bias'][j],
                               max_delete=s['max_delete'][j], se128=s128, se256=s256, se_ratio_256_128=ratio,
                               phase=s['value'][0], phase_se=s['se'][0], phase_bias=s['bias'][0],
                               phase_observable_cov=s['cov'][0, j], E_x_cov=s['cov'][1, 2],
                               min_ess=s['ess'].min(), max_g=s['g'].max(), acceptance=acceptance,
                               max_condition=condition, positive_denominators=positive[block],
                               finite_target=ref[observable+'_beta'], ground_target=ref[observable+'0'],
                               minus_finite=s['value'][j]-ref[observable+'_beta'],
                               minus_ground=s['value'][j]-ref[observable+'0'],
                               exact_projection_bias=ref[observable+'_projection_bias'],
                               finite_reference_uncertainty=ref[observable+'_beta_uncertainty'],
                               ground_reference_uncertainty=ref[observable+'0_uncertainty'],
                               task_failures=' | '.join(errors), reference_failures=ref['failed_checks'])
                    for k, name in enumerate(('logmod', 'phase', 'E_influence', 'x_influence')):
                        row['g_'+name], row['ess_'+name] = s['g'][k], s['ess'][k]
                    row_checks = dict(checks, reference=ref['passed'])
                    for target in ('finite', 'ground'):
                        tolerance, passed = agreement(row['minus_'+target], row['se'], (.14, .028)[j-1], (.04, .008)[j-1])
                        row[target+'_tolerance'] = tolerance
                        required = group == 'full' and (target == 'finite' or b >= 2)
                        row[target+'_required'] = required and block == 256
                        row_checks[target] = not required or agreement(primary['value'][j]-row[target+'_target'],
                            s256, (.14, .028)[j-1], (.04, .008)[j-1])[1]
                    row.update({'check_'+k: bool(v) for k, v in row_checks.items()})
                    rows.append(row)
                    if block == 256:
                        selected[task, group, observable] = row
    changes = []
    def contrast(kind, a, ga, b, gb, required, caps, allowances):
        for i, observable in enumerate(OBS):
            x, y = selected[a, ga, observable], selected[b, gb, observable]
            delta, err = x['value']-y['value'], math.hypot(x['se'], y['se'])
            tolerance, passed = agreement(delta, err, caps[i], allowances[i])
            changes.append(dict(kind=kind, p=x['p'], task1=a, group1=ga, task2=b, group2=gb,
                observable=observable, delta=delta, se=err, cap=caps[i], allowance=allowances[i],
                tolerance=tolerance, required=required, passed=passed,
                missing_reason='' if finite(delta, err) else 'missing/nonfinite operand or SE'))
    for task in range(TASKS):
        p, b, d, c = indices(task)
        contrast('half', task, 'first', task, 'second', True, (.24, .048), (0, 0))
        if d == 0:
            contrast('dt', task, 'full', task_id(p, b, 1, c), 'full', True, (.14, .028), (.04, .008))
        if b < 3:
            contrast('last_beta' if b == 2 else 'earlier_beta', task, 'full', task_id(p, b+1, d, c),
                     'full', b == 2, (.14, .028), (.04, .008))
    spread = []
    for p in range(9):
        for b in range(4):
            for d in range(2):
                tasks = [task_id(p, b, d, c) for c in range(4)]
                for a, z in combinations(tasks, 2):
                    contrast('start_warm', a, 'full', z, 'full', True, (.18, .036), (0, 0))
                for observable in OBS:
                    cell = [selected[t, 'full', observable] for t in tasks]
                    sd = float(np.std([r['value'] for r in cell], ddof=1))
                    rms = float(np.sqrt(np.mean([r['se']**2 for r in cell])))
                    spread.append(dict(p=p, beta=BETAS[b], dt=DTS[d], observable=observable,
                        chain_sd=sd, rms_internal_se=rms, tolerance=2*rms,
                        passed=bool(finite(sd, rms) and sd <= 2*rms)))
    summaries = []
    for p in range(9):
        point_rows = [r for r in rows if r['p'] == p]
        point_changes = [c for c in changes if c['p'] == p and c['required']]
        point_spread = [s for s in spread if s['p'] == p]
        for r in point_rows:
            related = [c for c in point_changes if c['observable'] == r['observable'] and
                       (r['task'], r['group']) in ((c['task1'], c['group1']), (c['task2'], c['group2']))]
            r['check_contrasts'] = all(c['passed'] for c in related)
            r['check_spread'] = r['group'] != 'full' or all(s['passed'] for s in point_spread if
                (s['beta'], s['dt'], s['observable']) == (r['beta'], r['dt'], r['observable']))
            r['failed_checks'] = ' | '.join(k[6:] for k, v in r.items() if k.startswith('check_') and not v)
            r['passed'] = not r['failed_checks']
        summaries.append(dict(p=p, passed=all(r['passed'] for r in point_rows) and
            all(c['passed'] for c in point_changes) and all(s['passed'] for s in point_spread),
            passed_rows=sum(r['passed'] for r in point_rows), total_rows=len(point_rows),
            failed_checks=dict(Counter(k[6:] for r in point_rows for k, v in r.items() if k.startswith('check_') and not v)),
            failed_contrasts=sum(not c['passed'] for c in point_changes),
            failed_spread=sum(not s['passed'] for s in point_spread)))
    passed = not input_errors and all(p['passed'] for p in summaries)
    gates = dict(protocol='single-boundary ground projection r1', study_passed=passed,
        full_ground_validation_passed=passed, chains_pooled=False, mc_source=MC_PIN, ed_source=ED_PIN,
        input_failures=input_errors, task_failures={str(t): e for t, e in task_errors.items() if e},
        task_metadata=metadata, points=summaries,
        counts=dict(tasks=TASKS, block_observable_rows=len(rows), references=len(references),
                    contrasts=len(changes), required_contrasts=sum(c['required'] for c in changes), spread=len(spread)),
        scope='One trial determinant and two ground observables only. No sector spectrum, G/K or CFT inference. '
              'Passing mechanical screens cannot exclude unseen slow modes, rare poles or common step bias. '
              'Reference uncertainties are the numerical consistency diagnostics in REFERENCE_DIAGNOSTICS.md, '
              'not certified exact-arithmetic errors or exact-degeneracy certificates.')
    output.mkdir(parents=True, exist_ok=False)
    for name, content in (('comparison.csv', rows), ('references.csv', references),
                          ('changes.csv', changes), ('spread.csv', spread)):
        write_csv(output/name, content)
    (output/'gates.json').write_text(json.dumps(clean(gates), indent=2, allow_nan=False)+'\n', encoding='utf-8')
    report = ['# N5 single-boundary ground projection', '', f'Study: **{"PASS" if passed else "FAIL"}**.', '',
        'All 288 tasks, first/second/full groups and both 128/256 block statistics are retained. '
        'Comparisons use 256 blocks. Missing and nonfinite values remain blank in CSV or null in JSON, never zero. '
        'Finite-time and global ground targets, trial support and reference uncertainties are separate.', '',
        '| Point | Passed block-observable rows / total | Failed contrasts | Failed spread | Result | Failed checks |',
        '|---|---|---|---|---|---|']
    for p in summaries:
        report.append(f'| {p["p"]} | {p["passed_rows"]}/{p["total_rows"]} | {p["failed_contrasts"]} | '
            f'{p["failed_spread"]} | {"PASS" if p["passed"] else "FAIL"} | {", ".join(p["failed_checks"]) or "none"} |')
    report += ['', 'comparison.csv contains E, x, joint phase ratios, uncertainties, bias/deletion diagnostics, '
        'autocorrelation/ESS and every gate. references.csv retains global multiplicity, q support bounds, '
        'residuals and target uncertainties. changes.csv includes all start/warmup, half, dt and depth pairs; '
        'earlier depth comparisons are descriptive. spread.csv retains four-chain sample SD and RMS internal SE. '
        'No chain is pooled, and a passing contrast cannot override a failed local or reference gate. '
        'Reference uncertainty formulas are numerical consistency diagnostics, not rigorous accuracy or '
        'exact-degeneracy certificates.', '']
    if input_errors:
        report += ['Input failures: '+'; '.join(input_errors), '']
    (output/'report.md').write_text('\n'.join(report), encoding='utf-8')
    print(f'N5 ground study: {"PASS" if passed else "FAIL"}; reports: {output}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mc_dir', type=Path)
    parser.add_argument('ed_dir', type=Path)
    parser.add_argument('output_dir', type=Path)
    args = parser.parse_args()
    compare(args.mc_dir, args.ed_dir, args.output_dir)

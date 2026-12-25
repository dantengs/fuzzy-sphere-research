"""Post-authorization raw-scalar audit; run only in an epyc9755 Slurm allocation.

No sampler, production statistics, or comparator modules are imported.
The fixed scientific decisions come from PLAN_GROUND.md and
REFERENCE_DIAGNOSTICS.md. Direct time-domain autocorrelations independently
check the producer's FFT calculation. Numerical recomputation differences
are reported, not judged using a newly chosen scientific tolerance.

Usage after output locks AND explicit comparison authorization:
  python -B review_ground_raw.py MC_DIR ED_DIR NEW_OUT --comparison REPORT_DIR
This r2 mechanical port changes only count, stream, version and source pins.
This file was prepared from source and plans without opening r2 result data.
"""
import argparse
from collections import Counter, defaultdict
import csv
from itertools import combinations, product
import json
import math
import os
from pathlib import Path
import subprocess
from zipfile import BadZipFile

import numpy as np

BETAS = (.5, 1., 2., 4.)
DTS = (.025, .0125)
GROUPS = ('first', 'second', 'full')
BLOCKS = (128, 256)
OBS = ('E', 'x')
KEEP, TASKS = 131072, 288
MC_PIN = 'fee053a99b2f94d134de9dda417a5c2642627e66'
COMPARISON_PIN = 'adb40a76b43dc2ee9de8320f59a3be2542370e9a'
ED_PIN = '58f44b35f02e865319e8653f6f7ba7d528c1aece'


def number(x):
    try:
        return float(x)
    except (ValueError, TypeError):
        return float('nan')


def finite(*xs):
    return all(math.isfinite(number(x)) for x in xs)


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return float(x) if math.isfinite(x) else None
    return x


def write_csv(path, rows):
    with path.open('x', encoding='utf-8', newline='') as stream:
        out = csv.DictWriter(stream, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(clean(rows))


def read_csv(path, errors):
    try:
        with path.open(encoding='utf-8', newline='') as stream:
            return list(csv.DictReader(stream))
    except (OSError, ValueError) as exc:
        errors.append(f'{path.name}: {type(exc).__name__}')
        return []


def task_id(p, b, d, c):
    return ((4*p+b)*2+d)*4+c


def indices(t):
    return t//32, (t//8) % 4, (t//4) % 2, t % 4


def direct_g(samples, values):
    """Frozen positive-pair rule, computed by finite-lag scalar products."""
    n = len(samples)
    monitors = np.column_stack((samples[:, 3].real, samples[:, 0].real,
                               samples[:, 1].real-values[1]*samples[:, 0].real,
                               samples[:, 2].real-values[2]*samples[:, 0].real))
    answer = np.full(4, np.inf)
    for j in range(4):
        y = monitors[:, j]-monitors[:, j].mean()
        norm = np.dot(y, y)
        if not finite(norm) or norm <= 0:
            continue
        total = 0.
        for lag in range(0, n//4, 2):
            pair = (np.dot(y[:n-lag], y[lag:])
                    + np.dot(y[:n-lag-1], y[lag+1:]))/norm
            if not finite(pair):
                break
            if pair <= 0:
                answer[j] = max(1., 2*total-1)
                break
            total += pair
        # Exhausting the allowed lags leaves infinity, exactly as frozen.
    return answer


def estimate(part, block):
    """Independent joint delete-block ratios, covariance, bias and sensitivity."""
    empty = dict(value=np.full(3, np.nan), se=np.full(3, np.nan),
                 bias=np.full(3, np.nan), max_delete=np.full(3, np.nan),
                 cov=np.full((3, 3), np.nan), g=np.full(4, np.inf),
                 ess=np.zeros(4))
    if len(part) < 2*block or len(part) % block or not np.isfinite(part).all():
        return empty, False
    sums = part[:, :3].reshape(-1, block, 3).sum(axis=1).real
    count = len(sums)
    total = sums.sum(axis=0)
    means = np.vstack((total/(count*block),
                       (total[None, :]-sums)/((count-1)*block)))
    denominator = means[:, 0]
    values = means.copy()
    with np.errstate(divide='ignore', invalid='ignore'):
        values[:, 1:] /= np.where(denominator > 0, denominator, np.nan)[:, None]
    center, leave = values[0], values[1:]
    valid = np.isfinite(center) & np.isfinite(leave).all(axis=0)
    bias, covariance = np.full(3, np.nan), np.full((3, 3), np.nan)
    if valid.any():
        z = leave[:, valid]
        average = z.mean(axis=0)
        bias[valid] = (count-1)*(average-center[valid])
        centered = z-average
        covariance[np.ix_(valid, valid)] = (count-1)/count*(centered.T@centered)
    g = direct_g(part, center)
    result = dict(value=center, bias=bias, cov=covariance,
                  se=np.sqrt(np.diag(covariance)),
                  max_delete=np.max(abs(leave-center), axis=0),
                  g=g, ess=len(part)/g)
    return result, bool(np.isfinite(denominator).all() and (denominator > 0).all())


def agreement(delta, se, cap, allowance):
    tolerance = min(cap, 4*se+allowance) if finite(se) else float('nan')
    return tolerance, bool(finite(delta, se) and se >= 0 and abs(delta) <= tolerance)


def references(ed_dir, errors):
    source = read_csv(ed_dir/'ground.csv', errors)
    if len(source) != 36:
        errors.append('ED expected 36 rows')
    keyed = defaultdict(list)
    for row in source:
        keyed[number(row.get('p')), number(row.get('beta'))].append(row)
    out, selected = [], {}
    fields = ('E_beta', 'x_beta', 'E0', 'x0', 'q', 'multiplicity', 'q_low', 'q_high',
              'cluster_gap', 'cluster_width', 'eta', 'hermiticity', 'eigen_residual',
              'orthogonality', 'projection_residual')
    for p, b in product(range(9), range(4)):
        matches = keyed[p, BETAS[b]]
        raw = matches[0] if len(matches) == 1 else {}
        row = {k: number(raw.get(k)) for k in fields}
        q, eta, gap = (row[k] for k in ('q', 'eta', 'cluster_gap'))
        h, v1 = (2.844, 3.160, 3.476)[p//3], (1.8, 2., 2.2)[p % 3]
        a = math.sqrt(q) if finite(q) and q > 0 else float('nan')
        da = min(1., row['orthogonality']+2*eta/(gap-2*eta)) if finite(gap, eta) and gap > 2*eta else float('nan')
        bound = 5*abs(h)+6*max(9.5, abs(v1))
        uncertainties = dict(E0=eta, x0=2*da/a if finite(a) and a > 0 else float('nan'),
                             E_beta=2*bound*row['projection_residual'], x_beta=2*row['projection_residual'])
        checks = dict(row=len(matches) == 1,
            identity=all(number(raw.get(k)) == v for k, v in dict(p=p, V0=9.5, V1=v1, h=h, beta=BETAS[b]).items()),
            versions=raw.get('source') == ED_PIN and raw.get('julia') == '1.11.7' and raw.get('fuzzified') == '2.0.1',
            failures=raw.get('ground_failure') == '' and raw.get('finite_failure') == '',
            finite=all(finite(v) for v in row.values()),
            multiplicity=finite(row['multiplicity']) and row['multiplicity'].is_integer() and 1 <= row['multiplicity'] <= math.comb(10, 5),
            cluster=finite(eta, gap, row['cluster_width']) and eta >= 0 and 0 <= row['cluster_width'] <= 2*eta and gap > 4*eta,
            support=finite(a, da, q, row['q_low'], row['q_high']) and a > da and 0 < row['q_low'] <= q <= row['q_high'] <= 1,
            residuals=all(finite(row[k]) and 0 <= row[k] <= 1e-8 for k in ('hermiticity', 'eigen_residual', 'orthogonality', 'projection_residual')) and row['projection_residual'] < 1,
            uncertainty=all(finite(u) and 0 <= u <= 1e-8 for u in uncertainties.values()))
        for j, name in enumerate(OBS):
            row[name+'_projection_bias'] = row[name+'_beta']-row[name+'0']
            checks[name+'_projection'] = b < 2 or (finite(row[name+'_projection_bias']) and abs(row[name+'_projection_bias']) <= (.07, .014)[j])
        row.update(p=p, beta=BETAS[b], V1=v1, h=h, da=da,
                   **{k+'_uncertainty': v for k, v in uncertainties.items()},
                   failed_checks=' | '.join(k for k, v in checks.items() if not v), passed=all(checks.values()))
        selected[p, b] = row
        out.append(row)
    return out, selected


def audit(mc_dir, ed_dir, output, comparison=None):
    # Check allocation before opening result files, including missing-file probes.
    if not os.environ.get('SLURM_JOB_ID') or not os.environ.get('SLURMD_NODENAME'):
        raise RuntimeError('Run only in an authorized Slurm allocation on epyc9755')
    node = subprocess.check_output(['scontrol', 'show', 'node', os.environ['SLURMD_NODENAME'], '-o'], text=True)
    if 'epyc9755' not in node.lower():
        raise RuntimeError('Allocated node does not report epyc9755')
    errors, rows, selected, task_errors = [], [], {}, {}
    refs, ref_by_cell = references(ed_dir, errors)
    differences = defaultdict(lambda: dict(max_absolute_difference=0., location=None,
                                          nonfinite_pattern_mismatches=0, missing=0))
    raw_total = 0
    for task in range(TASKS):
        p, b, d, c = indices(task)
        problem, meta, saved = [], {}, {}
        try:
            meta = json.loads((mc_dir/f't{task:03}.json').read_text())
        except (OSError, ValueError) as exc:
            problem.append('metadata '+type(exc).__name__)
        try:
            with np.load(mc_dir/f't{task:03}.npz', allow_pickle=False) as archive:
                saved = {k: archive[k] for k in archive.files}
        except (OSError, ValueError, KeyError, EOFError, BadZipFile) as exc:
            problem.append('archive '+type(exc).__name__)
        expected = dict(version="ground-statistics-r2", source=MC_PIN, task=task, p=p, N=5, V0=9.5,
                        V1=(1.8, 2., 2.2)[p % 3], h=(2.844, 3.160, 3.476)[p//3],
                        beta=BETAS[b], theta=BETAS[b]/2, dt=DTS[d],
                        warm=(512, 2048)[c//2], hot=bool(c % 2), keep=KEEP,
                        seed=[2026123001, 5, p, b, d, c])
        if any(meta.get(k) != v for k, v in expected.items()):
            problem.append('task metadata does not match frozen contract')
        if meta.get('failure'):
            problem.append(str(meta['failure']))
        samples = np.asarray(saved.get('samples', np.empty((0, 6))))
        if samples.ndim != 2 or samples.shape[1] != 6:
            samples = np.empty((0, 6))
            problem.append('wrong sample shape')
        raw_total += len(samples)
        if samples.shape != (KEEP, 6) or not np.isfinite(samples).all():
            problem.append('missing, partial or nonfinite samples')
        acceptance = samples[:, 5].real.mean() if len(samples) else float('nan')
        condition = samples[:, 4].real.max() if len(samples) else float('nan')
        task_errors[str(task)] = problem
        for group, part in zip(GROUPS, (samples[:KEEP//2], samples[KEEP//2:], samples)):
            stats, positive = {}, {}
            stats[128], positive[128] = estimate(part, 128)
            stats[256], positive[256] = estimate(part, 256)
            for block, result in stats.items():
                for key, value in result.items():
                    record = differences[key]
                    old = np.asarray(saved.get(f'{group}_{block}_{key}', []))
                    if old.shape != value.shape:
                        record['missing'] += 1
                        continue
                    good = np.isfinite(value) & np.isfinite(old)
                    equal_nonfinite = (np.isnan(value) & np.isnan(old)) | (value == old)
                    record['nonfinite_pattern_mismatches'] += int(np.count_nonzero(~good & ~equal_nonfinite))
                    if good.any():
                        delta = float(np.max(abs(value[good]-old[good])))
                        if delta > record['max_absolute_difference']:
                            record.update(max_absolute_difference=delta, location=[task, group, block])
            main = stats[256]
            all_finite = all(np.isfinite(v).all() for z in stats.values() for v in z.values())
            mixing = all(np.all((z['g'] > 0) & (z['g'] <= 64)) and np.all(z['ess'] >= (128 if group == 'full' else 64)) for z in stats.values())
            for j, observable in enumerate(OBS, 1):
                se128, se256 = stats[128]['se'][j], main['se'][j]
                ratio = se256/se128 if finite(se128) and se128 > 0 else float('nan')
                checks = dict(files=not problem, acceptance=finite(acceptance) and .1 <= acceptance <= .99,
                    numerical=finite(condition) and condition <= 1e10, finite_statistics=all_finite,
                    mixing=mixing, positive_denominators=all(positive.values()),
                    phase=finite(main['value'][0], main['se'][0]) and main['value'][0]-4*main['se'][0] >= .1,
                    block_stability=finite(se128, se256, ratio) and se128 > 0 and se256 > 0 and .60 <= ratio <= 1.65,
                    precision=finite(se256) and 0 < se256 <= ((.06, .012) if group == 'full' else (.09, .018))[j-1],
                    bias=finite(main['bias'][j], se256) and abs(main['bias'][j]) <= .5*se256,
                    deletion=finite(main['max_delete'][j], se256) and main['max_delete'][j] <= .8*se256,
                    reference=ref_by_cell[p, b]['passed'])
                for target in ('finite', 'ground'):
                    required = group == 'full' and (target == 'finite' or b >= 2)
                    name = observable+('_beta' if target == 'finite' else '0')
                    checks[target] = not required or agreement(main['value'][j]-ref_by_cell[p, b][name], se256, (.14, .028)[j-1], (.04, .008)[j-1])[1]
                for block in BLOCKS:
                    z = stats[block]
                    ref = ref_by_cell[p, b]
                    row = dict(task=task, p=p, beta=BETAS[b], dt=DTS[d], chain=c,
                        start='hot' if c % 2 else 'cold', warm=expected['warm'], group=group,
                        block=block, observable=observable, available_samples=len(part),
                        value=z['value'][j], se=z['se'][j], bias=z['bias'][j], max_delete=z['max_delete'][j],
                        phase=z['value'][0], phase_se=z['se'][0], phase_observable_cov=z['cov'][0, j],
                        E_x_cov=z['cov'][1, 2], se_ratio_256_128=ratio,
                        max_g=z['g'].max(), min_ess=z['ess'].min(), acceptance=acceptance,
                        max_condition=condition, finite_target=ref[observable+'_beta'], ground_target=ref[observable+'0'],
                        minus_finite=z['value'][j]-ref[observable+'_beta'], minus_ground=z['value'][j]-ref[observable+'0'],
                        exact_projection_bias=ref[observable+'_projection_bias'],
                        task_failures=' | '.join(problem), reference_failures=ref['failed_checks'])
                    for monitor, name in enumerate(('logmod', 'phase', 'E_influence', 'x_influence')):
                        row['g_'+name], row['ess_'+name] = z['g'][monitor], z['ess'][monitor]
                    row.update({'check_'+k: bool(v) for k, v in checks.items()})
                    rows.append(row)
                    if block == 256:
                        selected[task, group, observable] = row
        print(f'raw audit task {task} complete', flush=True)

    changes, spreads = [], []
    def contrast(kind, a, ga, b, gb, required, caps, allowances):
        for j, obs in enumerate(OBS):
            u, v = selected[a, ga, obs], selected[b, gb, obs]
            delta, se = u['value']-v['value'], math.hypot(u['se'], v['se'])
            tolerance, passed = agreement(delta, se, caps[j], allowances[j])
            changes.append(dict(kind=kind, p=u['p'], task1=a, group1=ga, task2=b, group2=gb,
                observable=obs, delta=delta, se=se, cap=caps[j], allowance=allowances[j],
                tolerance=tolerance, required=required, passed=passed,
                missing_reason='' if finite(delta, se) else 'missing/nonfinite operand or SE'))
    for p, b, d, c in product(range(9), range(4), range(2), range(4)):
        t = task_id(p, b, d, c)
        contrast('half', t, 'first', t, 'second', True, (.24, .048), (0., 0.))
        if d == 0:
            contrast('dt', t, 'full', task_id(p, b, 1, c), 'full', True, (.14, .028), (.04, .008))
        if b < 3:
            contrast('last_beta' if b == 2 else 'earlier_beta', t, 'full', task_id(p, b+1, d, c), 'full', b == 2, (.14, .028), (.04, .008))
    for p, b, d in product(range(9), range(4), range(2)):
        ids = [task_id(p, b, d, c) for c in range(4)]
        for a, z in combinations(ids, 2):
            contrast('start_warm', a, 'full', z, 'full', True, (.18, .036), (0., 0.))
        for obs in OBS:
            cell = [selected[t, 'full', obs] for t in ids]
            sd = np.std([r['value'] for r in cell], ddof=1)
            rms = np.sqrt(np.mean([r['se']**2 for r in cell]))
            spreads.append(dict(p=p, beta=BETAS[b], dt=DTS[d], observable=obs,
                chain_sd=sd, rms_internal_se=rms, passed=bool(finite(sd, rms) and sd <= 2*rms)))
    points = []
    for p in range(9):
        pc = [z for z in changes if z['p'] == p and z['required']]
        ps = [z for z in spreads if z['p'] == p]
        pr = [z for z in rows if z['p'] == p]
        for row in pr:
            row['check_contrasts'] = all(z['passed'] for z in pc if z['observable'] == row['observable'] and (row['task'], row['group']) in ((z['task1'], z['group1']), (z['task2'], z['group2'])))
            row['check_spread'] = row['group'] != 'full' or all(z['passed'] for z in ps if (z['beta'], z['dt'], z['observable']) == (row['beta'], row['dt'], row['observable']))
            row['failed_checks'] = ' | '.join(k[6:] for k, v in row.items() if k.startswith('check_') and not v)
            row['passed'] = not row['failed_checks']
        points.append(dict(p=p, passed=all(z['passed'] for z in pr+pc+ps), total_rows=len(pr),
            passed_rows=sum(z['passed'] for z in pr), failed_contrasts=sum(not z['passed'] for z in pc),
            failed_spread=sum(not z['passed'] for z in ps),
            failed_checks=dict(Counter(k[6:] for z in pr for k, v in z.items() if k.startswith('check_') and not v))))

    decision_mismatches = []
    if comparison is not None:
        original = read_csv(comparison/'comparison.csv', errors)
        keyed = defaultdict(list)
        for r in original:
            keyed[number(r.get('task')), r.get('group'), number(r.get('block')), r.get('observable')].append(r)
        if len(original) != len(rows):
            errors.append('mechanical comparison row count differs')
        for r in rows:
            key = r['task'], r['group'], r['block'], r['observable']
            found = keyed[key]
            if len(found) != 1:
                decision_mismatches.append(dict(key=key, field='row_missing_or_duplicate'))
                continue
            for k, v in r.items():
                if k.startswith('check_') or k == 'passed':
                    if found[0].get(k) != str(bool(v)):
                        decision_mismatches.append(dict(key=key, field=k, recomputed=bool(v), stored=found[0].get(k)))
    counts = dict(tasks=TASKS, raw_samples_present=raw_total, expected_raw_samples=TASKS*KEEP,
                  block_observable_rows=len(rows), references=len(refs), contrasts=len(changes),
                  required_contrasts=sum(z['required'] for z in changes), spread=len(spreads))
    status = dict(scope='Independent raw-scalar post-lock review; one trial and E/x only',
        sources=dict(mc=MC_PIN, ed=ED_PIN, comparator=COMPARISON_PIN), node=os.environ['SLURMD_NODENAME'], job=os.environ['SLURM_JOB_ID'],
        counts=counts, points=points, study_passed=not errors and all(z['passed'] for z in points),
        input_failures=errors, task_failures={t: e for t, e in task_errors.items() if e},
        recomputation_differences=dict(differences), comparison_decision_mismatches=decision_mismatches,
        comparison_checked=comparison is not None, chains_pooled=False,
        interpretation='No size or sector progression is authorized by this audit. Direct time-domain g measures serial inefficiency, not contribution concentration. Finite-beta and true ground targets stay separate; passing screens does not exclude unseen slow modes, rare poles, or common discretization bias.')
    output.mkdir(parents=True, exist_ok=False)
    for name, table in [('raw_comparison.csv', rows), ('raw_references.csv', refs), ('raw_changes.csv', changes), ('raw_spread.csv', spreads)]:
        write_csv(output/name, table)
    (output/'raw_review.json').write_text(json.dumps(clean(status), indent=2, allow_nan=False)+'\n', encoding='utf-8')
    print(json.dumps(clean(dict(counts=counts, study_passed=status['study_passed'], decision_mismatches=len(decision_mismatches)))))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mc_dir', type=Path)
    cli.add_argument('ed_dir', type=Path)
    cli.add_argument('output', type=Path)
    cli.add_argument('--comparison', type=Path)
    args = cli.parse_args()
    audit(args.mc_dir, args.ed_dir, args.output, args.comparison)

"""Post-lock finite-projection screen; use the reviewed source directory.

Run pqmc_table.py first. Never pools chains or authorizes a larger size.
"""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import sys
from zipfile import BadZipFile

import numpy as np


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float('nan')


def finite(*x):
    return all(math.isfinite(num(v)) for v in x)


def read(path, kind, failures):
    try:
        if kind == 'npz':
            with np.load(path, allow_pickle=False) as data:
                return {k: data[k] for k in data.files}
        with path.open(encoding='utf-8', newline='') as stream:
            return list(csv.DictReader(stream)) if kind == 'csv' else json.load(stream)
    except (OSError, ValueError, KeyError, EOFError, BadZipFile) as exc:
        failures.append(f'{path.name}: {type(exc).__name__}')
        return [] if kind == 'csv' else {}


def array(data, name, shape):
    try:
        x = np.asarray(data[name], dtype=float)
        if x.shape == shape:
            return x
    except (KeyError, ValueError, TypeError):
        pass
    return np.full(shape, np.nan)


def one(rows):
    return rows[0] if len(rows) == 1 else {}


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (tuple, list)):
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


def compare(mc_dir, ed_dir, output, source_dir):
    sys.path.insert(0, str(source_dir.resolve()))
    from pqmc import N, TASKS, BETAS, DTS, CHAINS, indices, LABELS, AXES
    from pqmc_table import GROUPS, TARGETS, issues, contrasts

    failures = []
    levels = read(mc_dir/'levels.csv', 'csv', failures)
    raw_changes = read(mc_dir/'changes.csv', 'csv', failures)
    raw_spread = read(mc_dir/'spread.csv', 'csv', failures)
    li, ci, si = defaultdict(list), defaultdict(list), defaultdict(list)
    for r in levels:
        li[num(r.get('task')), r.get('group'), r.get('label')].append(r)
    for r in raw_changes:
        ci[r.get('kind'), num(r.get('task1')), r.get('group1'), num(r.get('task2')),
           r.get('group2'), r.get('axis')].append(r)
    for r in raw_spread:
        si[num(r.get('first_task')), r.get('axis')].append(r)
    if len(levels) != TASKS*len(GROUPS)*len(LABELS):
        failures.append('levels.csv row count differs from the complete task/group/label grid')
    refs, ref_matrices, ref_totals, ref_errors = {}, {}, {}, {}
    for p in range(9):
        errors = []
        table = read(ed_dir/f'point{p}.csv', 'csv', errors)
        meta = read(ed_dir/f'point{p}.json', 'json', errors)
        expected = dict(N=N, point=p, V0=9.5, V1=(1.8, 2., 2.2)[p % 3], h=(2.844, 3.160, 3.476)[p // 3])
        if not all(num(meta.get(k)) == v for k, v in expected.items()):
            errors.append('ED JSON point identity missing/inconsistent')
        for r in table:
            if not all(num(r.get(k)) == v for k, v in expected.items()):
                errors.append('ED CSV point identity missing/inconsistent')
            if r.get('ed_failure') is None or r.get('time_failure') is None:
                errors.append('ED failure cells missing')
        if len(table) != len(BETAS)*len(LABELS) or meta.get('labels') != list(LABELS):
            errors.append('ED row count or matrix labels missing/inconsistent')
        for b, beta in enumerate(BETAS):
            entry = one([r for r in meta.get('finite', []) if num(r.get('beta')) == beta])
            absolute = np.stack([array(entry, k, (4, 4)) for k in ('G', 'K')])
            total = float(np.trace(absolute[0]))
            valid_total = finite(total) and total > 0 and (absolute[0].diagonal() > 0).all()
            # Exactly the four-boundary trace; never normalize by a partial sum.
            ref_matrices[p, b] = absolute/total if valid_total else np.full((2, 4, 4), np.nan)
            ref_totals[p, b] = total
            if not valid_total or entry.get('normalization_failure'):
                errors.append(f'beta={beta}: invalid or missing four-boundary trace')
            for j, label in enumerate(LABELS):
                refs[p, b, j] = one([r for r in table if num(r.get('beta')) == beta and r.get('label') == label])
        ref_errors[p] = errors
    rows, matrices, diagnostics, metadata, task_errors = [], [], [], {}, {}
    for task in range(TASKS):
        p, b, d, chain = indices(task)
        errors = []
        meta = read(mc_dir/f't{task:03}.json', 'json', errors)
        data = read(mc_dir/f't{task:03}.npz', 'npz', errors)
        expected = dict(task=task, N=N, point=p, beta=BETAS[b], dt=DTS[d], chain=chain,
                        V0=9.5, V1=(1.8, 2., 2.2)[p % 3], h=(2.844, 3.160, 3.476)[p // 3])
        if not all(num(meta.get(k)) == v for k, v in expected.items()):
            errors.append('MC JSON task identity missing/inconsistent')
        if meta.get('failure'):
            errors.append(meta['failure'])
        metadata[str(task)], task_errors[task] = meta, errors
        er = [refs[p, b, j] for j in range(4)]
        ev = [bool(r) and r.get('ed_failure') == '' and finite(r.get('energy'), r.get('eigen_residual'))
              and 0 <= num(r.get('eigen_residual')) <= 1e-9 for r in er]
        tv = [bool(r) and r.get('time_failure') == '' and finite(r.get('finite'), r.get('time_check'))
              and 0 <= num(r.get('time_check')) <= 1e-9 for r in er]
        for group in GROUPS:
            full = group == 'full'
            x = {k[len(group)+1:]: v for k, v in data.items() if k.startswith(group+'_')}
            value, se = (array(x, k, (44,)) for k in ('value', 'se'))
            try:
                local = issues(meta, x, group)
            except (KeyError, ValueError, IndexError):
                local = 'aggregate diagnostics missing'
            diag = dict(task=task, point=p, beta=BETAS[b], dt=DTS[d], chain=chain,
                        start='hot' if chain % 2 else 'cold', group=group, warm=meta.get('warm'),
                        keep=meta.get('keep'), block=meta.get('block'), acceptance=num(meta.get('acceptance')),
                        frozen_step=num(meta.get('step')), condition=num(x.get('condition')),
                        metric_min=num(x.get('metric_min')), issues=local)
            for key in ('g', 'ess'):
                z = np.asarray(x.get(key, [np.nan]), dtype=float)
                diag['max_'+key], diag['min_'+key] = z.max(), z.min()
            diagnostics.append(diag)
            matrix_pass = True
            for k, name in enumerate(('G_over_T', 'K_over_T')):
                cap, allowance, precision = (.08, .01, .025) if k == 0 else (.8, .05, .25)
                for i in range(4):
                    for j in range(4):
                        index = 12+16*k+4*i+j
                        target = ref_matrices[p, b][k, i, j]
                        delta = value[index]-target
                        tolerance = min(cap, 4*se[index]+allowance) if finite(se[index]) else num(None)
                        ready = all(tv) and not ref_errors[p]
                        precise = finite(se[index]) and 0 <= se[index] <= precision
                        agreement = ready and finite(delta, se[index]) and se[index] >= 0 and abs(delta) <= tolerance
                        matrix_pass &= bool(precise and agreement)
                        matrices.append(dict(N=N, point=p, task=task, beta=BETAS[b], dt=DTS[d], chain=chain,
                            group=group, matrix=name, row_label=LABELS[i], column_label=LABELS[j],
                            mc=value[index], se=se[index], ed=target, reference_T=ref_totals[p, b],
                            difference=delta, precision_cap=precision, absolute_cap=cap,
                            allowance=allowance, tolerance=tolerance, precision_pass=bool(precise),
                            agreement_pass=bool(agreement), agreement_required=full))
            for j, label in enumerate(LABELS):
                m, e = one(li[task, group, label]), er[j]
                row_identity = all(num(m.get(k)) == v for k, v in expected.items())
                row = dict(N=N, task=task, point=p, V0=9.5, V1=(1.8, 2., 2.2)[p % 3],
                           h=(2.844, 3.160, 3.476)[p // 3], beta=BETAS[b], dt=DTS[d], chain=chain,
                           start=diag['start'], group=group, label=label, full=full)
                for k in ('energy', 'se', 'bias', 'gap', 'gap_se', 'gap_bias', 'phase', 'phase_se',
                          'phase_bias', 'G_norm', 'K_norm', 'accept', 'max_g', 'min_ess', 'condition'):
                    row[k] = num(m.get(k))
                row.update(issues=' | '.join(filter(None, [m.get('issues', ''), local,
                           '' if row_identity else 'MC CSV task identity missing/inconsistent'])),
                           warm=meta.get('warm'), keep=meta.get('keep'), block=meta.get('block'),
                           frozen_step=diag['frozen_step'], denominator_snr=array(x, 'snr', (4,))[j],
                           energy_max_delete=array(x, 'max_delete', (44,))[j],
                           gap_max_delete=array(x, 'max_delete', (44,))[4+j],
                           ed_failure=e.get('ed_failure', 'missing'), time_failure=e.get('time_failure', 'missing'),
                           eigen_residual=num(e.get('eigen_residual')), time_check=num(e.get('time_check')))
                checks = dict(row_present=bool(m) and row_identity, files=not errors and not ref_errors[p], local=not row['issues'],
                              reference=bool(ev[j] and tv[j] and ev[0] and tv[0]),
                              full_matrix=not full or matrix_pass)
                for kind, fk, mk, sk in (('energy', 'finite', 'energy', 'se'), ('gap', 'finite_gap', 'gap', 'gap_se')):
                    target, minimum, err = num(e.get(fk)), num(e.get(mk)), row[sk]
                    delta = row[kind]-target
                    tolerance = min(.35, 4*err+.05) if finite(err) else num(None)
                    row.update({kind+'_ed_finite': target, kind+'_ed_minimum': minimum,
                                kind+'_minus_finite': delta, kind+'_minus_minimum': row[kind]-minimum,
                                kind+'_ritz_offset': target-minimum, kind+'_finite_tolerance': tolerance})
                    checks[kind+'_finite'] = not full or (kind == 'gap' and j == 0) or (
                        checks['reference'] and finite(delta, err) and err >= 0 and abs(delta) <= tolerance)
                row['unresolved_gap'] = j > 0 and finite(row['gap'], row['gap_se']) and abs(row['gap']) <= 4*row['gap_se']
                row.update({'check_'+k: bool(v) for k, v in checks.items()})
                rows.append(row)
    changes, spread = [], []
    for kind, a, ga, b, gb in contrasts():
        for k in TARGETS:
            r = one(ci[kind, a, ga, b, gb, AXES[k]])
            changes.append(dict(kind=kind, task1=a, group1=ga, task2=b, group2=gb, axis=AXES[k],
                                delta=num(r.get('delta')), se=num(r.get('se')), status=r.get('status', 'missing'),
                                required=kind != 'beta', passed=r.get('status') == 'ok'))
    for first in range(0, TASKS, CHAINS):
        for k in TARGETS:
            r = one(si[first, AXES[k]])
            spread.append(dict(first_task=first, axis=AXES[k], chain_sd=num(r.get('chain_sd')),
                               rms_block_se=num(r.get('rms_block_se')), status=r.get('status', 'missing'),
                               passed=r.get('status') == 'ok'))
    if len(raw_changes) != len(changes) or len(raw_spread) != len(spread):
        failures.append('changes.csv or spread.csv row count differs from frozen comparisons')
    summary = []
    for p in range(9):
        pr = [r for r in rows if r['point'] == p]
        pc = [c for c in changes if indices(c['task1'])[0] == p and c['required']]
        ps = [s for s in spread if indices(s['first_task'])[0] == p]
        for r in pr:
            related = [c for c in pc if c['axis'].split('/')[1] == r['label'] and
                       (r['task'], r['group']) in ((c['task1'], c['group1']), (c['task2'], c['group2']))]
            r['check_contrasts'] = all(c['passed'] for c in related)
            r['check_chain_spread'] = not r['full'] or all(s['passed'] for s in ps if
                s['first_task'] == r['task']//CHAINS*CHAINS and s['axis'].split('/')[1] == r['label'])
            r['failed_checks'] = ' | '.join(k[6:] for k, v in r.items() if k.startswith('check_') and not v)
            r['passed'] = not r['failed_checks']
        summary.append(dict(point=p, screen_passed=all(r['passed'] for r in pr) and
            all(c['passed'] for c in pc) and all(s['passed'] for s in ps),
            passed_rows=sum(r['passed'] for r in pr), total_rows=len(pr),
            failed_checks=dict(Counter(k[6:] for r in pr for k, v in r.items() if k.startswith('check_') and not v)),
            failed_contrasts=sum(not c['passed'] for c in pc), failed_spread=sum(not s['passed'] for s in ps),
            reference_failures=ref_errors[p]))
    passed = not failures and all(p['screen_passed'] for p in summary)
    gate = dict(protocol='pqmc-r1 finite-projection screen', N=N, screen_passed=passed,
                groundstate_converged=False, enlargement_permitted=False, chains_pooled=False,
                source_directory=str(source_dir.resolve()), input_failures=failures, points=summary,
                task_failures={str(t): e for t, e in task_errors.items() if e}, task_metadata=metadata,
                counts=dict(level_rows=len(rows), matrix_entries=len(matrices), changes=len(changes), spread=len(spread)),
                scope='Finite-time estimation only. Beta changes and true-minimum discrepancies are descriptive. '
                'A separate reviewed convergence study is required; this screen cannot authorize N10.')
    output.mkdir(parents=True, exist_ok=False)
    for name, content in (('comparison.csv', rows), ('matrices.csv', matrices), ('diagnostics.csv', diagnostics),
                          ('changes.csv', changes), ('spread.csv', spread)):
        write_csv(output/name, content)
    (output/'gates.json').write_text(json.dumps(clean(gate), indent=2, allow_nan=False)+'\n', encoding='utf-8')
    lines = ['# N5 PQMC finite-projection screen', '', f'Screen: **{"PASS" if passed else "FAIL"}**. '
             '**Ground-state convergence is not established; N10 is not authorized.**', '',
             'All chains and first/second/full estimates remain separate. G/T and K/T share the exact '
             'four-boundary T=sum(Gaa); this is not a thermal trace or an absolute G,K estimate. '
             'Finite-time discrepancies, true sector minima and Ritz offsets are separate columns.', '',
             '| Point | Passed rows / total | Failed contrasts | Failed chain spreads | Screen | Failed checks |',
             '|---|---|---|---|---|---|']
    for p in summary:
        lines.append(f'| {p["point"]} | {p["passed_rows"]}/{p["total_rows"]} | {p["failed_contrasts"]} | '
                     f'{p["failed_spread"]} | {"PASS" if p["screen_passed"] else "FAIL"} | '
                     f'{", ".join(p["failed_checks"]) or "none"} |')
    lines += ['', 'comparison.csv contains every level/gap, joint SE, phase, local diagnostic and ED residual. '
              'matrices.csv contains every normalized coordinate and full-chain comparison gate. '
              'diagnostics.csv records acceptance, fixed warmup/production lengths, frozen proposal step, '
              'autocorrelation inefficiency and effective sample size. changes.csv and spread.csv reuse '
              'the reviewed MC table decisions; adjacent beta differences remain descriptive. '
              'The half comparison assumes only approximate independence subject to mixing checks, '
              'which cannot rule out unseen slower modes. All failures remain in gates.json.', '']
    if failures:
        lines += ['Input failures: '+'; '.join(failures), '']
    (output/'report.md').write_text('\n'.join(lines), encoding='utf-8')
    print(f'N5 finite-time screen: {"PASS" if passed else "FAIL"}; N10 not authorized; reports: {output}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mc_dir', type=Path)
    parser.add_argument('ed_dir', type=Path)
    parser.add_argument('output_dir', type=Path)
    parser.add_argument('--source-dir', type=Path, required=True,
                        help='reviewed frozen MC source directory containing pqmc.py and pqmc_table.py')
    args = parser.parse_args()
    compare(args.mc_dir, args.ed_dir, args.output_dir, args.source_dir)

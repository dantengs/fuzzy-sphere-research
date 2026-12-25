"""Post-lock PLAN_CONVERGENCE comparison: mc_dir ed_dir fresh_output_dir.

Run convergence_table.py first. Its local diagnostics and independent changes
are reused; repetitions are never pooled and half/full errors never combined.
"""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path

import numpy as np
from convergence import TASKS, BETAS, DTS, GROUPS, LABELS, indices
from convergence_table import issues, comparisons

NAN = float('nan')


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return NAN


def finite(*x):
    return all(math.isfinite(num(v)) for v in x)


def read(path, kind, failures):
    try:
        if kind == 'npz':
            with np.load(path, allow_pickle=False) as data:
                return {k: data[k] for k in data.files}
        with path.open(encoding='utf-8', newline='') as stream:
            return list(csv.DictReader(stream)) if kind == 'csv' else json.load(stream)
    except (OSError, ValueError, KeyError, EOFError) as exc:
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


def one(rows):
    return rows[0] if len(rows) == 1 else {}


def compare(mc_dir, ed_dir, output):
    failures = []
    levels = read(mc_dir/'levels.csv', 'csv', failures)
    source_changes = read(mc_dir/'changes.csv', 'csv', failures)
    level_index, change_index = defaultdict(list), defaultdict(list)
    for r in levels:
        level_index[num(r.get('task')), r.get('group'), r.get('label')].append(r)
    for r in source_changes:
        a = tuple(num(r.get(k)) for k in ('p1', 'b1', 'd1', 'r1'))
        b = tuple(num(r.get(k)) for k in ('p2', 'b2', 'd2', 'r2'))
        change_index[r.get('kind'), a, r.get('group1'), b, r.get('group2'), r.get('axis')].append(r)
    sizes = {num(r.get('N')) for r in levels if finite(r.get('N'))}
    n = int(next(iter(sizes))) if len(sizes) == 1 and next(iter(sizes)) in (5, 10, 15) else None
    if n is None:
        failures.append('N missing, inconsistent or unsupported')
    expected_levels = TASKS*len(GROUPS)*len(LABELS)
    if len(levels) != expected_levels:
        failures.append(f'levels.csv has {len(levels)} rows; expected {expected_levels}')
    ed, ed_matrices, ed_errors = {}, {}, {}
    for p in range(9):
        errors = []
        erows = read(ed_dir/f'point{p}.csv', 'csv', errors)
        meta = read(ed_dir/f'point{p}.json', 'json', errors)
        if len(erows) != len(BETAS)*len(LABELS) or meta.get('labels') != list(LABELS):
            errors.append('ED row count or matrix labels missing/inconsistent')
        for b, beta in enumerate(BETAS):
            entry = one([r for r in meta.get('finite', []) if num(r.get('beta')) == beta])
            ed_matrices[p, b] = np.stack([array(entry, k, (4, 4)) for k in ('G', 'K')])
            for j, label in enumerate(LABELS):
                ed[p, b, j] = one([r for r in erows if num(r.get('beta')) == beta and r.get('label') == label])
        ed_errors[p] = errors
    rows, matrices, task_errors = [], [], {}
    for task in range(TASKS):
        p, b, d, repeat = indices(task)
        errors = []
        meta = read(mc_dir/f't{task:03}.json', 'json', errors)
        data = read(mc_dir/f't{task:03}.npz', 'npz', errors)
        if meta.get('failure'):
            errors.append(meta['failure'])
        task_errors[task] = errors
        qr, lo, hi = (num(data.get(k)) for k in ('qr_condition', 'log_factor_min', 'log_factor_max'))
        numerical = finite(qr, lo, hi) and qr <= 1e8 and lo >= -300 and hi <= 300
        ref = ed_matrices[p, b]
        refs = [ed[p, b, j] for j in range(4)]
        ev = [bool(r) and not r.get('ed_failure') and finite(r.get('energy'), r.get('eigen_residual'))
              and 0 <= num(r.get('eigen_residual')) <= 1e-9 for r in refs]
        tv = [bool(r) and not r.get('time_failure') and finite(r.get('finite'), r.get('time_check'), ref[0, j, j])
              and 0 <= num(r.get('time_check')) <= 1e-9 and ref[0, j, j] > 0 for j, r in enumerate(refs)]
        for group in GROUPS:
            full = group == 'full'
            x = {k[len(group)+1:]: v for k, v in data.items() if k.startswith(group+'_')}
            mm, se = (array(x, k, (2, 4, 4)) for k in ('matrices', 'matrix_se'))
            matrix_pass = True
            for k, name in enumerate(('G', 'K')):
                cap = .05 if k == 0 else (.05*n if n else NAN)
                allowance = .01 if k == 0 else (.025*n if n else NAN)
                for i in range(4):
                    for j in range(4):
                        scale = math.sqrt(ref[0, i, i]*ref[0, j, j]) if tv[i] and tv[j] else NAN
                        delta = mm[k, i, j]-ref[k, i, j]
                        scaled, err = delta/scale, se[k, i, j]/scale
                        precision = finite(err) and 0 <= err <= cap
                        agreement = finite(scaled, err) and err >= 0 and abs(scaled) <= 4*err+allowance
                        passed = bool(precision and agreement)
                        matrix_pass &= passed
                        matrices.append(dict(N=n, point=p, task=task, beta=BETAS[b], dt=DTS[d],
                            repeat=repeat, group=group, matrix=name, row_label=LABELS[i], column_label=LABELS[j],
                            mc=mm[k, i, j], ed=ref[k, i, j], se=se[k, i, j], difference=delta,
                            scale=scale, scaled_difference=scaled, scaled_se=err, se_cap=cap,
                            allowance=allowance, tolerance=4*err+allowance, precision_pass=bool(precision),
                            agreement_pass=bool(agreement), required=full, passed=passed))
            for j, label in enumerate(LABELS):
                m = one(level_index[task, group, label])
                r = refs[j]
                try:
                    local = issues(x, j)
                except (KeyError, ValueError, IndexError):
                    local = ['aggregate diagnostics missing']
                row = dict(N=n, point=p, task=task, V0=9.5, V1=(1.8, 2., 2.2)[p % 3],
                           h=(2.844, 3.160, 3.476)[p // 3], beta=BETAS[b], dt=DTS[d], repeat=repeat,
                           group=group, label=label, full=full, deep=b >= 2)
                for k in ('energy', 'energy_se', 'energy_bias', 'gap', 'gap_se', 'gap_bias', 'phase',
                          'phase_se', 'relative_G_se', 'condition', 'ess_G', 'ess_K', 'max_G', 'max_K'):
                    row[k] = num(m.get(k))
                row.update(qr_condition=qr, log_factor_min=lo, log_factor_max=hi,
                           cancellation_G=array(x, 'cancellation', (2, 4, 4))[0, j, j],
                           cancellation_K=array(x, 'cancellation', (2, 4, 4))[1, j, j],
                           energy_max_delete_shift=array(x, 'max_delete_shift', (12,))[j],
                           gap_max_delete_shift=array(x, 'max_delete_shift', (12,))[4+j],
                           issues=' | '.join(filter(None, [m.get('issues', '')]+local)),
                           ed_failure=r.get('ed_failure', 'missing'), time_failure=r.get('time_failure', 'missing'),
                           eigen_residual=num(r.get('eigen_residual')), time_check=num(r.get('time_check')))
                checks = dict(mc_row=bool(m), files=not errors and not ed_errors[p], numerical=numerical,
                              local=not row['issues'], matrix=(not full or matrix_pass),
                              reference=bool(ev[j] and tv[j] and ev[0] and tv[0]))
                for kind, fk, mk in (('energy', 'finite', 'energy'), ('gap', 'finite_gap', 'gap')):
                    target, minimum = num(r.get(fk)), num(r.get(mk))
                    delta, low_delta = row[kind]-target, row[kind]-minimum
                    offset, err = target-minimum, row[kind+'_se']
                    exempt = kind == 'gap' and j == 0
                    ref_valid = ev[j] and tv[j] and (kind == 'energy' or ev[0] and tv[0])
                    row.update({kind+'_ed_finite': target, kind+'_ed_minimum': minimum,
                                kind+'_minus_finite': delta, kind+'_minus_minimum': low_delta,
                                kind+'_ritz_offset': offset, kind+'_finite_tolerance': 4*err+.025,
                                kind+'_minimum_tolerance': 4*err+.05})
                    checks[kind+'_finite'] = not full or exempt or (ref_valid and finite(delta, err) and
                        err >= 0 and abs(delta) <= .10 and abs(delta) <= 4*err+.025)
                    checks[kind+'_ritz_depth'] = b < 2 or exempt or (ref_valid and finite(offset) and abs(offset) <= .05)
                    checks[kind+'_minimum'] = not (full and b >= 2) or exempt or (ref_valid and
                        finite(low_delta, err) and err >= 0 and abs(low_delta) <= .10 and abs(low_delta) <= 4*err+.05)
                row['unresolved_gap'] = j > 0 and finite(row['gap'], row['gap_se']) and abs(row['gap']) <= 4*row['gap_se']
                row.update({'check_'+k: bool(v) for k, v in checks.items()})
                rows.append(row)
    changes = []
    for kind, a, ga, b, gb in comparisons():
        required = kind != 'beta' or a[1] >= 2
        for axis in [f'{kind}/{label}' for kind in ('energy', 'gap') for label in LABELS
                     if kind != 'gap' or label != 'L0+']:
            found = one(change_index[kind, a, ga, b, gb, axis])
            changes.append(dict(kind=kind, required=required, point=a[0], b1=a[1], d1=a[2], r1=a[3],
                                group1=ga, b2=b[1], d2=b[2], r2=b[3], group2=gb, axis=axis,
                                delta=num(found.get('delta')), se=num(found.get('se')),
                                status=found.get('status', 'missing'), passed=found.get('status') == 'ok'))
    if len(source_changes) != len(changes):
        failures.append(f'changes.csv has {len(source_changes)} rows; expected {len(changes)}')
    summaries = []
    for p in range(9):
        pr = [r for r in rows if r['point'] == p]
        pc = [c for c in changes if c['point'] == p and c['required']]
        for r in pr:
            _, bi, di, ri = indices(r['task'])
            related = [c for c in pc if c['axis'].split('/')[1] == r['label'] and (
                (bi, di, ri, r['group']) == (c['b1'], c['d1'], c['r1'], c['group1']) or
                (bi, di, ri, r['group']) == (c['b2'], c['d2'], c['r2'], c['group2']))]
            r['check_independent_changes'] = all(c['passed'] for c in related)
            r['failed_checks'] = ' | '.join(k[6:] for k, v in r.items() if k.startswith('check_') and not v)
            r['passed'] = not r['failed_checks']
        summaries.append(dict(point=p, passed=all(r['passed'] for r in pr) and all(c['passed'] for c in pc),
            passed_rows=sum(r['passed'] for r in pr), total_rows=len(pr),
            failed_checks=dict(Counter(k[6:] for r in pr for k, v in r.items() if k.startswith('check_') and not v)),
            required_changes=len(pc), failed_changes=sum(not c['passed'] for c in pc), ed_failures=ed_errors[p]))
    passed = not failures and all(p['passed'] for p in summaries)
    gate = dict(protocol='projection-r1 PLAN_CONVERGENCE', N=n, passed=passed,
                next_size={5: 10, 10: 15}.get(n), enlargement_permitted=passed and n in (5, 10),
                input_failures=failures, task_failures={str(t): e for t, e in task_errors.items() if e},
                points=summaries, rows=len(rows), matrix_entries=len(matrices), changes=len(changes),
                deep_beta=list(BETAS[2:]), repetitions_pooled=False,
                interpretation='All first/second/full estimates retained. Local and independent-change '
                'criteria reuse convergence_table.py. ED agreement and scaled matrix gates apply to full '
                'repetitions. Deep exact Ritz offsets are required at every fixed deep beta. '
                'Known earlier sector minima are not a new unseen validation. IID sampling has no burn-in.')
    output.mkdir(parents=True, exist_ok=False)
    for filename, content in (('comparison.csv', rows), ('matrices.csv', matrices), ('changes.csv', changes)):
        write_csv(output/filename, content)
    (output/'gates.json').write_text(json.dumps(clean(gate), indent=2, allow_nan=False)+'\n', encoding='utf-8')
    lines = [f'# N={n} projection convergence', '', f'Overall: **{"PASS" if passed else "FAIL"}**. '
             f'Enlargement permitted: **{"yes" if gate["enlargement_permitted"] else "no"}**.', '',
             'All independent repeats and both halves remain separate. Deep convergence uses every pair '
             'among beta 0.16, 0.32 and 0.64, plus exact Ritz offsets and sector-minimum agreement; '
             'a flat early interval is insufficient.', '',
             '| Point | Passed rows / total | Failed required changes | Result | Failed gates |',
             '|---|---|---|---|---|']
    for p in summaries:
        lines.append(f'| {p["point"]} | {p["passed_rows"]}/{p["total_rows"]} | {p["failed_changes"]} | '
                     f'{"PASS" if p["passed"] else "FAIL"} | {", ".join(p["failed_checks"]) or "none"} |')
    lines += ['', '| Point | Beta | Full rows | Finite-target failures | Exact Ritz-depth failures | Minimum failures |',
              '|---|---|---|---|---|---|']
    for p in range(9):
        for beta in BETAS:
            subset = [r for r in rows if r['point'] == p and r['beta'] == beta and r['full']]
            counts = [sum(not r['check_energy_'+k] or not r['check_gap_'+k] for r in subset)
                      for k in ('finite', 'ritz_depth', 'minimum')]
            lines.append(f'| {p} | {beta} | {len(subset)} | {counts[0]} | {counts[1]} | {counts[2]} |')
    lines += ['', 'comparison.csv preserves all energies, joint gap SE, signed finite/minimum differences, '
              'exact Ritz offsets and diagnostics. matrices.csv includes every G/K coordinate for every group; '
              'only full-group matrix gates are required. changes.csv retains descriptive early beta changes '
              'and every required independent comparison. gates.json records missing/failed inputs and the verdict.',
              '', 'These engineering thresholds do not exclude unseen rare tails or establish CFT data. '
              'A gap is a signed difference from L0+, not a claim that L0+ is the global ground.', '']
    if failures:
        lines += ['Input failures: '+'; '.join(failures), '']
    (output/'report.md').write_text('\n'.join(lines), encoding='utf-8')
    print(f'N={n}: {"PASS" if passed else "FAIL"}; reports: {output}')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mc_dir', type=Path)
    cli.add_argument('ed_dir', type=Path)
    cli.add_argument('output_dir', type=Path)
    args = cli.parse_args()
    compare(args.mc_dir, args.ed_dir, args.output_dir)

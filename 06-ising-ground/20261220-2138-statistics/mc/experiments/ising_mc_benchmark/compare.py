"""Post-lock arithmetic for PLAN.md. Usage: compare.py mc_dir ed_dir output_dir."""
import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path

import numpy as np

LABELS = ('L0+', 'L0-', 'L1-', 'L2-')
GRID = ((.01, .0025), (.01, .00125), (.02, .0025), (.02, .00125))
CHANGES = ((0, 1), (2, 3), (1, 3))
NAN = float('nan')


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return NAN


def finite(*values):
    return all(math.isfinite(number(x)) for x in values)


def difference(value, target, se, allowance, valid=True):
    delta, tolerance = value-target, 4*se+allowance
    passed = valid and finite(delta, se, tolerance) and se >= 0 and abs(delta) <= tolerance
    return delta, tolerance, bool(passed)


def read(path, kind, failures):
    try:
        if kind == 'npz':
            with np.load(path, allow_pickle=False) as data:
                return {key: data[key] for key in data.files}
        with path.open(encoding='utf-8', newline='') as stream:
            if kind == 'csv':
                return list(csv.DictReader(stream))
            if kind == 'json':
                return json.load(stream)
            return stream.read()
    except (OSError, ValueError, EOFError) as exc:
        failures.append(f'{path.name}: {type(exc).__name__}: {exc}')
        return [] if kind == 'csv' else ('' if kind == 'text' else {})


def select(rows, beta, label, dt=None):
    found = [r for r in rows if number(r.get('beta')) == beta and r.get('label') == label
             and (dt is None or number(r.get('dt')) == dt)]
    return found[0] if len(found) == 1 else {}


def array(data, key, shape):
    try:
        value = np.asarray(data[key], dtype=float)
        if value.shape == shape:
            return value
    except (KeyError, ValueError, TypeError):
        pass
    return np.full(shape, np.nan)


def identity(row, n, point):
    return all(number(row.get(k)) == v for k, v in dict(
        N=n, point=point, V0=9.5, V1=(1.8, 2., 2.2)[point % 3],
        h=(2.844, 3.160, 3.476)[point // 3]).items())


def clean(value):
    if isinstance(value, dict):
        return {k: clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return float(value) if math.isfinite(value) else None
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def write_csv(path, rows):
    with path.open('x', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(clean(rows))


def compare(mc_dir, ed_dir, output):
    points, input_failures = [], []
    settings = read(ed_dir/'settings.txt', 'text', input_failures)
    for p in range(9):
        errors = []
        points.append(dict(
            mc=read(mc_dir/f'p{p}.csv', 'csv', errors),
            meta=read(mc_dir/f'p{p}.json', 'json', errors),
            arrays=read(mc_dir/f'p{p}.npz', 'npz', errors),
            ed=read(ed_dir/f'point{p}.csv', 'csv', errors),
            ed_meta=read(ed_dir/f'point{p}.json', 'json', errors), errors=errors))
    sizes = {number(r.get('N')) for point in points for r in point['mc']+point['ed']
             if finite(r.get('N'))}
    n = int(next(iter(sizes))) if len(sizes) == 1 and next(iter(sizes)) in (5, 10, 15) else None
    if n is None:
        input_failures.append('Missing, inconsistent or unsupported N; expected one of 5, 10, 15')
    eigen_limit = 1e-9 if n == 5 else 1e-7
    rows, matrices, changes, summaries = [], [], [], []
    for p, data in enumerate(points):
        point_rows, point_matrices, point_changes = [], [], []
        if len(data['mc']) != 16:
            data['errors'].append(f'MC row count {len(data["mc"])}; expected 16')
        if len(data['ed']) != 8:
            data['errors'].append(f'ED row count {len(data["ed"])}; expected 8')
        if not identity(data['meta'], n, p) or not identity(data['ed_meta'], n, p):
            data['errors'].append('Missing or inconsistent point metadata')
        if data['meta'].get('errors'):
            data['errors'].append('MC failures: '+json.dumps(data['meta']['errors'], sort_keys=True))
        if data['ed_meta'].get('labels') != list(LABELS):
            data['errors'].append('ED matrix labels missing or inconsistent')
        for g, (beta, dt) in enumerate(GRID):
            mm = array(data['arrays'], f'g{g}_matrices', (2, 4, 4))
            ms = array(data['arrays'], f'g{g}_matrix_se', (2, 4, 4))
            support = array(data['arrays'], f'g{g}_support', (4,))
            imag = array(data['arrays'], f'g{g}_imaginary', (2,))
            anti = array(data['arrays'], f'g{g}_antihermitian', (2,))
            matches = [x for x in data['ed_meta'].get('finite', []) if number(x.get('beta')) == beta]
            em = np.stack([array(matches[0] if len(matches) == 1 else {}, name, (4, 4))
                           for name in ('G', 'K')])
            er = [select(data['ed'], beta, label) for label in LABELS]
            ev = [identity(r, n, p) and not r.get('ed_failure') and
                  finite(r.get('energy'), r.get('eigen_residual')) and
                  0 <= number(r.get('eigen_residual')) <= eigen_limit for r in er]
            tv = [identity(r, n, p) and not r.get('time_failure') and
                  finite(r.get('finite'), r.get('time_check'), em[0, j, j]) and
                  0 <= number(r.get('time_check')) <= 1e-9 and em[0, j, j] > 0
                  for j, r in enumerate(er)]
            matrix_ok = True
            for k, name in enumerate(('G', 'K')):
                allowance = .01 if k == 0 else (.05*n if n else NAN)
                for a in range(4):
                    for b in range(4):
                        delta, tolerance, agreement = difference(
                            mm[k, a, b], em[k, a, b], ms[k, a, b], allowance, tv[a] and tv[b])
                        precision = finite(ms[k, a, b]) and 0 <= ms[k, a, b] <= allowance
                        item = dict(N=n, point=p, beta=beta, dt=dt, matrix=name,
                                    row_label=LABELS[a], column_label=LABELS[b],
                                    mc=mm[k, a, b], se=ms[k, a, b], ed=em[k, a, b],
                                    difference=delta, allowance=allowance, tolerance=tolerance,
                                    reference_valid=bool(tv[a] and tv[b]), precision_pass=bool(precision),
                                    agreement_pass=agreement, passed=bool(precision and agreement))
                        point_matrices.append(item)
                        matrix_ok &= item['passed']
            floor = max(1e-12, 1e-9*mm[0].diagonal().max()) if np.isfinite(mm[0].diagonal()).all() else NAN
            for j, label in enumerate(LABELS):
                m, e = select(data['mc'], beta, label, dt), er[j]
                row = dict(N=n, point=p, V0=9.5, V1=(1.8, 2., 2.2)[p % 3],
                           h=(2.844, 3.160, 3.476)[p // 3], grid=g, beta=beta, dt=dt,
                           label=label, primary=g == 3)
                for key in ('energy', 'energy_se', 'energy_bias', 'gap', 'gap_se', 'gap_bias',
                            'phase', 'phase_se', 'G', 'K', 'condition'):
                    row[key] = number(m.get(key))
                row.update(support=bool(support[j] == 1), support_floor=floor,
                           gap_status=m.get('gap_status', 'unavailable'), mc_issues=m.get('mc_issues', ''),
                           ed_failure=e.get('ed_failure', 'missing reference row'),
                           time_failure=e.get('time_failure', 'missing reference row'),
                           eigen_residual=number(e.get('eigen_residual')), time_check=number(e.get('time_check')),
                           G_imaginary_norm=imag[0], K_imaginary_norm=imag[1],
                           G_antihermitian_norm=anti[0], K_antihermitian_norm=anti[1])
                checks = dict(input_rows=identity(m, n, p) and identity(e, n, p),
                              mc_local=bool(m) and not row['mc_issues'],
                              metric_support=row['support'] and finite(floor, row['G']) and row['G'] > floor,
                              phase=finite(row['phase']) and row['phase'] >= .1,
                              diagnostics=finite(row['phase_se'], row['condition']) and row['phase_se'] >= 0,
                              matrix_entries=matrix_ok, reference_minimum=ev[j], reference_time=tv[j])
                for kind, ef, emin in (('energy', 'finite', 'energy'), ('gap', 'finite_gap', 'gap')):
                    value, se, bias = (row[kind+suffix] for suffix in ('', '_se', '_bias'))
                    self_gap = kind == 'gap' and j == 0
                    checks[kind+'_precision'] = finite(value, se) and (se >= 0 if self_gap else 0 < se <= .1)
                    checks[kind+'_bias'] = self_gap or (finite(bias, se) and abs(bias) <= .5*se)
                    time_valid = tv[j] and (kind == 'energy' or tv[0])
                    min_valid = ev[j] and (kind == 'energy' or ev[0])
                    target, minimum = number(e.get(ef)), number(e.get(emin))
                    row[kind+'_ed_finite'], row[kind+'_ed_minimum'] = target, minimum
                    row[kind+'_ritz_offset'] = target-minimum if time_valid and min_valid else NAN
                    delta, tolerance, passed = difference(value, target, se, .05, time_valid)
                    row[kind+'_minus_finite'], row[kind+'_finite_tolerance'] = delta, tolerance
                    checks[kind+'_finite'] = passed
                    delta, tolerance, passed = difference(value, minimum, se, .10, min_valid)
                    row[kind+'_minus_minimum'], row[kind+'_minimum_tolerance'] = delta, tolerance
                    row[kind+'_minimum_agreement'] = passed
                    checks[kind+'_primary_minimum'] = g != 3 or passed
                checks['gap_reference_support'] = bool(support[0] == 1 and support[j] == 1)
                row['unresolved_gap'] = j > 0 and finite(row['gap'], row['gap_se']) and abs(row['gap']) <= 4*row['gap_se']
                row.update({'check_'+key: bool(value) for key, value in checks.items()})
                point_rows.append(row)
        for a, b in CHANGES:
            for j, label in enumerate(LABELS):
                ra, rb = point_rows[4*a+j], point_rows[4*b+j]
                for kind in ('energy', 'gap'):
                    se = math.hypot(ra[kind+'_se'], rb[kind+'_se'])
                    delta, tolerance, passed = difference(ra[kind], rb[kind], se, .05)
                    point_changes.append(dict(N=n, point=p, label=label, observable=kind,
                                              grid_a=a, grid_b=b, difference=delta, se=se,
                                              tolerance=tolerance, passed=passed))
        for row in point_rows:
            related = [c for c in point_changes if c['label'] == row['label'] and
                       row['grid'] in (c['grid_a'], c['grid_b'])]
            row['check_grid_changes'] = all(c['passed'] for c in related)
            row['check_point_files'] = not data['errors']
            row['failed_checks'] = ' | '.join(k[6:] for k, v in row.items() if k.startswith('check_') and not v)
            row['passed'] = not row['failed_checks']
        passed = not data['errors'] and all(r['passed'] for r in point_rows)
        summaries.append(dict(point=p, V1=(1.8, 2., 2.2)[p % 3], h=(2.844, 3.160, 3.476)[p // 3],
                              passed=passed, passed_level_rows=sum(r['passed'] for r in point_rows),
                              passed_matrix_entries=sum(r['passed'] for r in point_matrices),
                              passed_changes=sum(r['passed'] for r in point_changes),
                              input_failures=data['errors'], mc_metadata=data['meta'],
                              failed_checks=dict(Counter(k[6:] for r in point_rows for k, v in r.items()
                                                         if k.startswith('check_') and not v))))
        rows.extend(point_rows)
        matrices.extend(point_matrices)
        changes.extend(point_changes)
    passed = not input_failures and all(p['passed'] for p in summaries)
    gates = dict(protocol='ising-finite-r1 PLAN post-lock comparison', N=n, passed=passed,
                 next_requested_size={5: 10, 10: 15}.get(n),
                 enlargement_permitted=passed and n in (5, 10),
                 expected_counts=dict(level_rows=144, matrix_entries=1152, grid_changes=216, primary_rows=36),
                 thresholds=dict(phase_min=.1, energy_nontrivial_gap_se_max=.1,
                                 absolute_bias_over_se_max=.5, self_gap_exempt=True,
                                 support_absolute_floor=1e-12, support_relative_floor=1e-9,
                                 G_allowance=.01, absolute_K_allowance=.05*n if n else None,
                                 finite_energy_gap_allowance=.05, grid_change_allowance=.05,
                                 primary_sector_minimum_allowance=.10, standard_errors=4,
                                 eigen_residual_max=eigen_limit, finite_time_residual_max=1e-9),
                 input_failures=input_failures, ed_settings=settings, points=summaries, grid_changes=changes,
                 interpretation='L0+ is a signed-difference reference, not an assumed global ground. '
                 'Unresolved signed gaps are flagged, not an extra rejection criterion. '
                 'Allowances are prospective engineering goals, not simultaneous confidence intervals. '
                 'N=10/15 sector searches retain their documented completeness limitations.')
    output.mkdir(parents=True, exist_ok=False)
    write_csv(output/'comparison.csv', rows)
    write_csv(output/'matrices.csv', matrices)
    with (output/'gates.json').open('x', encoding='utf-8') as stream:
        json.dump(clean(gates), stream, indent=2, allow_nan=False)
        stream.write('\n')
    def fmt(value):
        return f'{value:.6g}' if finite(value) else 'missing'
    report = [f'# Ising N={n} post-lock comparison', '',
              f'Overall: **{"PASS" if passed else "FAIL"}**. Enlargement permitted: '
              f'**{"yes" if gates["enlargement_permitted"] else "no"}**.', '',
              'All 144 level rows, 1152 absolute G/K entries and 216 grid changes are retained. '
              'Finite-time targets and sector minima are separate; no CFT dimensions are inferred.', '',
              '| Point | V1 | h | Passed levels / 16 | Matrices / 128 | Changes / 24 | Result | Failed checks |',
              '|---|---|---|---|---|---|---|---|']
    for p in summaries:
        reasons = ', '.join(p['failed_checks']) or '; '.join(p['input_failures']) or 'none'
        report.append(f'| {p["point"]} | {p["V1"]} | {p["h"]} | {p["passed_level_rows"]} | '
                      f'{p["passed_matrix_entries"]} | {p["passed_changes"]} | '
                      f'{"PASS" if p["passed"] else "FAIL"} | {reasons} |')
    report += ['', 'Primary grid: beta=0.02, dt=0.00125. Every difference is signed. '
               'Ritz offsets mean exact finite-time value minus sector-minimum value. '
               'The gap is relative to L0+ and uses the joint jackknife SE.', '',
               '| Point | Label | MC E ± SE | ED finite E | ED min E | E−finite | E−min | Ritz E | '
               'MC gap ± SE | ED finite gap | ED min gap | Gap−finite | Gap−min | Ritz gap | Status | Result |',
               '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    for r in rows:
        if not r['primary']:
            continue
        cells = [str(r['point']), r['label']]
        for kind in ('energy', 'gap'):
            cells.append(fmt(r[kind])+' ± '+fmt(r[kind+'_se']))
            cells.extend(fmt(r[kind+suffix]) for suffix in
                         ('_ed_finite', '_ed_minimum', '_minus_finite', '_minus_minimum', '_ritz_offset'))
        cells.extend([r['gap_status'], 'PASS' if r['passed'] else 'FAIL'])
        report.append('| '+' | '.join(cells)+' |')
    report += ['', 'See comparison.csv for biases, phase/support, ED residuals and row-level gates; '
               'matrices.csv for every G/K SE, signed difference, allowance and gate; '
               'gates.json for all grid changes, file failures and frozen thresholds. '
               'Flagged or missing reference values fail their comparison gates; raw available numbers remain visible.', '']
    if input_failures:
        report += ['Input failures: '+'; '.join(input_failures), '']
    (output/'report.md').write_text('\n'.join(report), encoding='utf-8')
    print(f'N={n}: {"PASS" if passed else "FAIL"}; reports: {output}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mc_dir', type=Path)
    parser.add_argument('ed_dir', type=Path)
    parser.add_argument('output_dir', type=Path)
    args = parser.parse_args()
    compare(args.mc_dir, args.ed_dir, args.output_dir)

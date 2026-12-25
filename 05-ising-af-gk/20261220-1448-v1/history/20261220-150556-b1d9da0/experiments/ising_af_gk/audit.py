"""Private post-lock reporting. Descriptive evidence cannot promote an attempt."""
from math import hypot
import os
import traceback
import numpy as np
from model import LABELS, GRID
from evidence import require, check_ed, collect, recover, intact, numeric, covariance
from transport import save, encode

COUNTS = dict(zip(LABELS, (2, 1, 1)))
TIMES = [steps*dt for steps, dt in GRID]


def mapping(value):
    return value if isinstance(value, dict) else {}


def sequence(values, n, metric=None, require_metric=False):
    count = len(values) if isinstance(values, list) else None
    d = dict(count=count, values=values, reason='missing or malformed', groups=[])
    if count is None:
        return d
    try:
        a = numeric(values, (count,))
        require((np.diff(a) >= 0).all())
        start = 0
        for end in range(1, count+1):
            if end == count or a[end]-a[end-1] > 1e-10:
                if end-start > 1:
                    d['groups'].append([start, end-1])
                start = end
        if count != n or not n:
            d['reason'] = 'unexpected or incomplete count'
        elif require_metric:
            d['reason'] = 'missing or deficient metric'
            e = numeric(metric, (n,))
            require((np.diff(e) >= 0).all() and e[0] > max(1e-12, 1e-9*e[-1]))
            d['reason'] = None
        else:
            d['reason'] = None
    except Exception:
        pass
    return d


def finite_index(matrices):
    entries = matrices.get('finite')
    entries = entries if isinstance(entries, list) else []
    selected, metadata = {}, []
    for j, f in enumerate(entries):
        t = mapping(f).get('beta')
        valid = type(t) in (float, int) and t in TIMES
        if valid:
            selected.setdefault(t, []).append(j)
        metadata.append(dict(index=j, beta=t, valid=valid))
    for m in metadata:
        m['unique'] = m['valid'] and len(selected[m['beta']]) == 1
    return list(map(mapping, entries)), metadata, {
        t: ids[0] for t, ids in selected.items() if len(ids) == 1}


def statistics(s, n, j, item):
    try:
        require(s['unstable'] is False)
        se, bias, stream = [numeric(s[k], (n,))[j] for k in ('se', 'bias', 'chain_se')]
        require(se >= 0 and stream >= 0)
        item.update(se=float(se), bias=float(bias), stream=float(stream))
        item['precision'] = bool(not any(s['unresolved']) and s['residual'] <= 1e-10
                                 and 0 < se <= .05 and stream <= 2*se and abs(bias) <= .5*se)
    except Exception:
        item['uncertainty_issue'] = 'unstable or unavailable'


def ledger(report, entries, metadata, by_time):
    predictions = report['predictions']
    targets = {'full': mapping(report.get('spectra')),
               'projected': mapping(mapping(report.get('matrices')).get('projected'))}
    metrics = {}
    for k, f in enumerate(entries):
        name = f'finite-{k}'
        targets[name] = mapping(f.get('roots'))
        metrics[name] = mapping(f.get('metric'))
    sectors = [mapping(p.get('sectors')) for p in predictions]
    locked = [mapping(mapping(g.get('locked')).get('sectors'))
              for g in report['mc_coverage']['grids']]
    labels = set(COUNTS).union(*targets.values(), *metrics.values(), *sectors, *locked)
    rows = report['rows'] = []
    coverage = report['coverage'] = {}
    for label in sorted(labels):
        n = COUNTS.get(label, 0)
        ed = {key: sequence(obj.get(label), n, metrics.get(key, {}).get(label), key in metrics)
              for key, obj in targets.items()}
        for m in metadata:
            if not m['unique']:
                ed["finite-%d" % m['index']]['reason'] = 'unknown or duplicate beta'
        records = [mapping(s.get(label)) for s in sectors]
        mc = [sequence(s.get('energies'), n, s.get('metric'), True) for s in records]
        for d, s in zip(mc, records):
            if not d['reason'] and s.get('missing') != 0:
                d['reason'] = 'invalid support'
        originals = [sequence(mapping(s.get(label)).get('energies'), n,
                              mapping(s.get(label)).get('metric'), True) for s in locked]
        for d, g in zip(originals, report['mc_coverage']['grids']):
            if g['source'] != 'verified':
                d['reason'] = 'not replay verified'
        coverage[label] = dict(expected=n, targets=ed, mc=mc, locked=originals)
        size = max([n]+[v['count'] or 0 for v in list(ed.values())+mc+originals])
        for j in range(size):
            row = dict(label=label, index=j, grids=[], changes=[], deterministic={})
            rows.append(row)
            for key, d in ed.items():
                if j < n and not d['reason'] and not ed['full']['reason']:
                    row['deterministic'][key] = d['values'][j]-ed['full']['values'][j]
            for i, (d, s) in enumerate(zip(mc, records)):
                k = by_time.get(TIMES[i])
                item = dict(grid=i, reason=d['reason'], passed=False, deltas={},
                            finite_index=k, precision=False)
                item['source'] = report['mc_coverage']['grids'][i]['source']
                row['grids'].append(item)
                if j < (d['count'] or 0):
                    item['value'] = d['values'][j]
                if j >= n:
                    item['reason'] = 'extra ordinal'
                if item['reason']:
                    continue
                statistics(s, n, j, item)
                keys = ['full', 'projected']
                if k is not None:
                    keys.append(f'finite-{k}')
                for key in keys:
                    if not ed[key]['reason']:
                        item['deltas'][key] = item['value']-ed[key]['values'][j]
                item['passed'] = (item['precision'] and len(item['deltas']) == 3
                                  and not any(ed[key]['groups'] for key in keys)
                                  and all(abs(item['deltas'][key]) <= 4*item['se']+.005
                                          for key in ('full', f'finite-{k}')))
            for a, b in ((0, 1), (2, 3), (1, 3)):
                x, y = [row['grids'][i] for i in (a, b)]
                change = dict(pair=[a, b], passed=False)
                if not x['reason'] and not y['reason']:
                    delta = x['value']-y['value']
                    change.update(delta=delta)
                    if 'se' in x and 'se' in y:
                        change.update(passed=abs(delta) <= 4*hypot(x['se'], y['se'])+.005)
                row['changes'].append(change)


def describe(report):
    entries, metadata, by_time = finite_index(mapping(report.get('matrices')))
    report['finite_index'] = metadata
    report['missing_or_ambiguous_beta'] = sorted(set(TIMES)-set(by_time))
    checks = report['matrix_checks'] = []
    for i, p in enumerate(report['predictions']):
        for idx, (name, limit) in enumerate((('G', .005), ('K', .05))):
            check = dict(grid=i, matrix=name, passed=False)
            checks.append(check)
            try:
                target = entries[by_time[TIMES[i]]][name]
                delta = numeric(p['mean'][idx], (4, 4))-numeric(target, (4, 4))
                check.update(delta=delta)
                c = covariance(p['matrix_cov'], 32)
                require((c.diagonal() >= 0).all())
                se = np.sqrt(c.diagonal()).reshape(2, 4, 4)[idx]
                check.update(se=se, passed=bool((abs(delta) <= 4*se+limit).all()
                                                 and (se <= limit).all()))
            except Exception:
                check['reason'] = 'unavailable or invalid matrix, beta or covariance'
    ledger(report, entries, metadata, by_time)


def decide(report):
    check_ed(report['spectra'], report['matrices'], report['diagnostics'])
    require(report['attestation']['scheduler_success'] is True)
    require(all(intact(report[k+'_coverage']) for k in ('mc', 'ed')))
    require(not any(t['groups'] for c in report['coverage'].values()
                    for t in c['targets'].values()))
    passed = all(item['passed'] for row in report['rows'] for item in row['grids']+row['changes'])
    passed &= all(c['passed'] for c in report['matrix_checks'])
    for p in report['predictions']:
        require(len(p['axes']) == 4 and not any(any(s['unresolved']) for s in p['sectors'].values()))
        passed &= min(p['phase']) >= .2 and min(p['denominator']) > 0
    report['status'] = 'passed' if passed else 'failed'


def assess(mc_key, ed_key, attestation):
    report = dict(status='inconclusive', attestation=attestation)
    try:
        for k in ('reviewed', 'attempts_reconciled', 'authorized', 'locks_verified',
                  'independent', 'origins_verified'):
            require(attestation[k] is True)
        mc, ed = [mapping(attestation.get(k)) for k in ('mc', 'ed')]
        records, report['ed_coverage'] = collect('ed', ed_key, ed)
        report.update(records)
        # Optional failure envelope. Never overwrite a separately sealed section.
        failure = mapping(report['ed_coverage']['failed'].get('failure'))
        partial = mapping(failure.get('partial'))
        report['partial_sections'] = []
        for name in ('spectra', 'matrices', 'diagnostics'):
            if name not in report and name in partial:
                report[name] = partial[name]
                report['partial_sections'].append(name)
        records, detail = collect('mc', mc_key, mc)
        report['mc_coverage'] = detail
        report['predictions'] = recover(records, detail, mc)
        describe(report)
        require(mc['manifest'] != ed['manifest'])
        decide(report)
        encode(report)
    except Exception:
        report.update(status='inconclusive', error=traceback.format_exc())
    return report


def audit_once(target, mc_key, ed_key, audit_key, attestation):
    os.mkdir(target, 0o700)
    save(target, 'audit', audit_key, assess(mc_key, ed_key, attestation))

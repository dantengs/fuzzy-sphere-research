"""Post-lock only. The sole decision entry is audit_once."""
from math import hypot
from pathlib import Path
import os
import traceback
import numpy as np
from model import LABELS
from evidence import require, check_ed, reader, load_mc
from transport import save, encode


def ledger(predictions, ref, matrices):
    rows = []
    labels = set(LABELS) | set(ref)
    for p in predictions:
        labels.update(p['sectors'])
    for label in sorted(labels):
        n = dict(zip(LABELS, (2, 1, 1))).get(label, 0)
        exact = ref.get(label, [])
        records = [p['sectors'].get(label, {}) for p in predictions]
        counts = [len(s.get('energies', [])) for s in records]
        for j in range(max([n, len(exact)]+counts)):
            row = dict(label=label, index=j, expected=n, observed=counts,
                       reference_count=len(exact), grids=[], changes=[])
            rows.append(row)
            for i, s in enumerate(records):
                r = s.get('energies', [])
                item = dict(grid=i, matched=False, passed=False,
                            value=r[j] if j < len(r) else None)
                row['grids'].append(item)
                finite = matrices['finite'][i//2]['roots'].get(label, [])
                if not (j < n == len(exact) == len(r) == len(finite)) or s.get('missing', True):
                    continue
                x = r[j]
                item.update(matched=True, delta=x-exact[j], finite_delta=x-finite[j])
                if s['unstable']:
                    continue
                u = s['se'][j]
                item.update(se=u, passed=bool(
                    not any(s['unresolved']) and all(b-a > 1e-10 for a, b in zip(exact, exact[1:]))
                    and s['residual'] <= 1e-10 and 0 < u <= .05
                    and 0 <= s['chain_se'][j] <= 2*u and abs(s['bias'][j]) <= .5*u
                    and max(abs(x-exact[j]), abs(x-finite[j])) <= 4*u+.005))
            for a, b in ((0, 1), (2, 3), (1, 3)):
                x, y = [row['grids'][k] for k in (a, b)]
                change = dict(pair=[a, b], passed=False)
                if x['matched'] and y['matched']:
                    delta = x['value']-y['value']
                    change.update(delta=delta)
                    if 'se' in x and 'se' in y:
                        change.update(passed=abs(delta) <= 4*hypot(x['se'], y['se'])+.005)
                row['changes'].append(change)
    return rows


def evaluate(report):
    predictions, ref, matrices = [report[k] for k in ('predictions', 'spectra', 'matrices')]
    rows = report['rows'] = ledger(predictions, ref, matrices)
    check_ed(ref, matrices, report['diagnostics'])
    passed = all(item['passed'] for row in rows for item in row['grids']+row['changes'])
    matrices_ok = []
    for i, p in enumerate(predictions):
        f = matrices['finite'][i//2]
        delta = np.asarray(p['mean'])-np.array([f['G'], f['K']])
        se = np.sqrt(np.diag(p['matrix_cov'])).reshape(delta.shape)
        limits = np.array([.005, .05])[:, None, None]
        check = bool((abs(delta) <= 4*se+limits).all() and (se <= limits).all())
        matrices_ok.append(dict(grid=i, delta=delta, se=se, passed=check))
        passed &= check and min(p['phase']) >= .2 and min(p['denominator']) > 0
    report['matrix_checks'] = matrices_ok
    if all(len(p['axes']) == 4 and not any(any(s['unresolved'])
           for s in p['sectors'].values()) for p in predictions):
        report['status'] = 'passed' if passed else 'failed'


def failure_inventory(report, mc_key, ed_key):
    """Describe authenticated records without matching partial samples."""
    from model import GRID, BLOCKS, CHAINS
    for role, box in (('mc', mc_key), ('ed', ed_key)):
        lock = report['attestation'][role]
        detail = report[role+'_coverage'] = dict(records={}, absent=[], invalid=[])
        try:
            read, remaining = reader(Path(lock['folder']), box, lock)
        except Exception:
            detail['unverified'] = True
            continue
        names = ['spectra', 'matrices', 'diagnostics']
        if role == 'mc':
            names = ['environment', 'complete'] + [f'prediction-{i}' for i in range(len(GRID))]
            names += [f'block-{i}-{j}-{b}' for i in range(len(GRID))
                      for j in range(CHAINS) for b in range(BLOCKS)]
        for name in names:
            if name+'.box' not in remaining:
                detail['absent'].append(name)
                continue
            try:
                value = read(name)
                if not name.startswith('block-'):
                    detail['records'][name] = value
            except Exception:
                detail['invalid'].append(name)
        detail['extra'] = sorted(remaining)


def audit_once(target, mc_key, ed_key, audit_key, attestation):
    """Custodian passes verified read-only attestation and distinct Fernet objects."""
    os.mkdir(target, 0o700)
    report = dict(status='inconclusive', attestation=attestation)
    trusted = False
    try:
        for k in ('reviewed', 'attempts_reconciled', 'authorized', 'locks_verified',
                  'independent', 'origins_verified'):
            require(attestation[k] is True)
        mc, ed = [attestation[k] for k in ('mc', 'ed')]
        require(mc['manifest'] != ed['manifest'])
        for role in (mc, ed):
            require(len(bytes.fromhex(role['manifest'])) == 32)
        trusted = True
        require(attestation['scheduler_success'] is True)
        read, extra = reader(Path(ed['folder']), ed_key, ed)
        for name in ('spectra', 'matrices', 'diagnostics'):
            report[name] = read(name)
        require(not extra)
        report['predictions'] = load_mc(Path(mc['folder']), mc_key, mc)
        evaluate(report)
        encode(report)
    except BaseException:
        report.update(status='inconclusive', error=traceback.format_exc())
        if trusted:
            failure_inventory(report, mc_key, ed_key)
    save(target, 'audit', audit_key, report)

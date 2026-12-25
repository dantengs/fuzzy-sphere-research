"""Private post-lock reporting. Descriptive evidence cannot promote an attempt."""
from math import hypot
import os
import traceback
import numpy as np
from model import LABELS, GRID, WIDTHS, DIM, ENTRIES, CHAINS, BLOCKS
from evidence import require, inspect_ed, check_ed, collect, recover, intact, numeric, covariance
from transport import save, encode

COUNTS = dict(zip(LABELS, WIDTHS))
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
        item['checks'] = dict(se=bool(0 < se <= .05), stream=bool(stream <= 2*se),
                              bias=bool(abs(bias) <= .5*se), resolved=not any(s['unresolved']),
                              residual=bool(s['residual'] <= 1e-10))
        item['precision'] = all(item['checks'].values())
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
            if 'roots' not in entries[m['index']]:
                ed["finite-%d" % m['index']]['reason'] = 'matrix-only checkpoint, no pencil roots'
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
                item['target_reasons'] = {key: ed[key]['reason'] for key in ('full', 'projected')}
                item['target_reasons']['finite'] = (
                    'missing or ambiguous beta' if k is None else ed[f'finite-{k}']['reason'])
                item['source'] = report['mc_coverage']['grids'][i]['source']
                row['grids'].append(item)
                if j < (d['count'] or 0):
                    item['value'] = d['values'][j]
                if j >= n:
                    item['reason'] = 'extra ordinal'
                item['descriptive'] = {}
                for key, values in mapping(s.get('descriptive')).items():
                    if isinstance(values,list) and j < len(values):
                        item['descriptive'][key] = values[j]
                if item['reason']:
                    continue
                statistics(s, n, j, item)
                keys = ['full', 'projected']
                if k is not None:
                    keys.append(f'finite-{k}')
                for key in keys:
                    if not ed[key]['reason']:
                        item['deltas'][key] = item['value']-ed[key]['values'][j]
                item['accuracy'] = {key: (abs(item['deltas'][key]) <= 4*item['se']+.005
                                          if key in item['deltas'] and 'se' in item else None)
                                    for key in keys if key != 'projected'}
                item['passed'] = (item['precision'] and len(item['deltas']) == 3
                                  and not any(ed[key]['groups'] for key in keys)
                                  and all(abs(item['deltas'][key]) <= 4*item['se']+.005
                                          for key in ('full', f'finite-{k}')))
            for a, b in ((0, 1), (2, 3), (1, 3)):
                x, y = [row['grids'][i] for i in (a, b)]
                change = dict(pair=[a, b], passed=False, reason='unmatched roots')
                if not x['reason'] and not y['reason']:
                    delta = x['value']-y['value']
                    change.update(delta=delta, reason='uncertainty unavailable')
                    if 'se' in x and 'se' in y:
                        change.update(reason=None, passed=abs(delta) <= 4*hypot(x['se'], y['se'])+.005)
                row['changes'].append(change)


def correlations(value, axes):
    """Null rows/columns mark zero variance. Missing axes are named separately."""
    try:
        require(isinstance(axes,list) and all(isinstance(x,str) for x in axes))
        require(len(set(axes)) == len(axes) and 0 < len(axes) <= ENTRIES)
        c = covariance(value,len(axes))
        require((c.diagonal() >= 0).all())
        sd = np.sqrt(c.diagonal())
        den = np.outer(sd,sd)
        corr = np.divide(c,den,out=np.zeros_like(c),where=den>0).astype(object)
        corr[den == 0] = None
        return dict(axes=axes, values=corr.tolist(),
                    undefined=[k for k,v in zip(axes,sd) if not v])
    except Exception:
        return dict(axes=axes, reason='unavailable or invalid covariance or axes')


def describe(report):
    entries, metadata, by_time = finite_index(mapping(report.get('matrices')))
    report['finite_index'] = metadata
    report['missing_or_ambiguous_beta'] = sorted(set(TIMES)-set(by_time))
    checks = report['matrix_checks'] = []
    report['grid_checks'] = []
    matrix_axes = [f'{name}/{a}/{b}' for name in ('G','K')
                   for a in range(DIM) for b in range(DIM)]
    expected = [f'{k}/{j}' for k,n in COUNTS.items() for j in range(n)]
    expected_tests = {f'stream-{j}' for j in range(CHAINS)}
    expected_tests.update(f'delete-{j}-{b}' for j in range(CHAINS) for b in range(BLOCKS))
    for i,p in enumerate(report['predictions']):
        axes = p.get('axes')
        corr = correlations(p.get('cov'),axes)
        corr['unsupported'] = [k for k in expected if not isinstance(axes,list) or k not in axes]
        info = dict(grid=i, root_correlation=corr,
                    descriptive_correlation=correlations(p.get('descriptive_cov'),p.get('descriptive_axes')),
                    matrix_correlation=correlations(p.get('matrix_cov'),matrix_axes),
                    axes_valid=axes == expected, sectors={})
        report['grid_checks'].append(info)
        for label in COUNTS:
            sector = mapping(mapping(p.get('sectors')).get(label))
            tests = mapping(sector.get('replicates'))
            info['sectors'][label] = dict(
                missing_replicates=sorted(expected_tests-set(tests)) if tests else 'all unavailable',
                unexpected_replicates=sorted(set(tests)-expected_tests),
                central=sequence(sector.get('energies'),COUNTS[label],
                                 sector.get('metric'),True)['reason'],
                error=sector.get('error'), statistics_error=sector.get('statistics_error'),
                unsupported=sector.get('unsupported','unavailable'),
                stable=sector.get('unstable') is False, unresolved=sector.get('unresolved'))
        for key in ('phase','denominator'):
            try:
                x = numeric(p[key], (DIM,))
                info[key] = (x >= .2 if key=='phase' else x>0).tolist()
            except Exception:
                info[key] = 'unavailable or malformed'
        for idx,(name,limit) in enumerate((('G',.005),('K',.05))):
            check = dict(grid=i, matrix=name, passed=False, unattempted=[])
            checks.append(check)
            try:
                c = covariance(p['matrix_cov'],ENTRIES)
                require((c.diagonal() >= 0).all())
                se = np.sqrt(c.diagonal()).reshape(2,DIM,DIM)[idx]
                check.update(se=se, precision=se<=limit)
            except Exception:
                check['unattempted'].append('SE: invalid or missing covariance')
            try:
                target = entries[by_time[TIMES[i]]][name]
                delta = numeric(p['mean'][idx],(DIM,DIM))-numeric(target,(DIM,DIM))
                require(np.isfinite(delta).all())
                check.update(delta=delta)
            except Exception:
                check['unattempted'].append('delta: missing or invalid matrix or beta')
            if not check['unattempted']:
                ok = abs(delta) <= 4*se+limit
                check.update(agreement=ok,passed=bool((ok & check['precision']).all()))
            else:
                check['reason'] = 'agreement unavailable'
    ledger(report, entries, metadata, by_time)


def decide(report):
    # Collect the independent vetoes before enforcing any one of them.
    gates = report['gates'] = {}
    def gate(name, fn):
        try:
            gates[name] = 'passed' if fn() else 'failed'
        except Exception as exc:
            gates[name] = 'unattempted: '+type(exc).__name__

    gate('manifests', lambda: report.get('distinct_manifests', True))
    gate('scheduler', lambda: report['attestation']['scheduler_success'] is True)
    for role in ('mc','ed'):
        gate(role+'.inventory', lambda: intact(report[role+'_coverage']))
    for label,c in report.get('coverage',{}).items():
        for key,t in c['targets'].items():
            gate(label+'.'+key+'.resolved', lambda: not t['groups'])
    numeric_checks = report['numerical_gates'] = {}
    for i,p in enumerate(report.get('predictions',[])):
        gate(f'{i}.axes', lambda: len(p['axes']) == DIM)
        for label,s in mapping(p.get('sectors')).items():
            gate(f'{i}.{label}.resolved', lambda: not any(s['unresolved']))
        for name in ('phase','denominator'):
            try:
                v = numeric(p[name],(DIM,))
                ok = (v >= .2 if name == 'phase' else v > 0).all()
                numeric_checks[f'{i}.{name}'] = 'passed' if ok else 'failed'
            except Exception:
                gates[f'{i}.{name}'] = 'unattempted: missing or malformed'
    for i,c in enumerate(report.get('matrix_checks',[])):
        numeric_checks[f'matrix.{i}'] = ('passed' if c['passed'] else
                                         'unattempted' if c.get('reason') else 'failed')
    for j,row in enumerate(report.get('rows',[])):
        for part in ('grids','changes'):
            for i,item in enumerate(row[part]):
                unavailable = (item.get('reason') or item.get('uncertainty_issue') or
                               any(item.get('target_reasons',{}).values()))
                numeric_checks[f'row.{j}.{part}.{i}'] = (
                    'passed' if item['passed'] else 'unattempted' if unavailable else 'failed')
    args = [report.get(key) for key in ('spectra','matrices','diagnostics')]
    if report['ed_coverage'].get('failed'):
        report['ed_checks'] = inspect_ed(*args)
        raise ValueError('failed ED attempt')
    check_ed(*args, report.setdefault('ed_checks', {}))
    require(all(v == 'passed' for v in gates.values()))
    require('unattempted' not in numeric_checks.values())
    report['status'] = 'failed' if 'failed' in numeric_checks.values() else 'passed'


STAGES = ('key_read crypto_import key_init destination reference_import spectra '
          'unsplit H0 projected finite_0_matrices finite_0 finite_1_matrices '
          'finite_1 diagnostics assemble seal_spectra seal_matrices seal_diagnostics').split()


def partial_sections(report, envelope, stage, done):
    # Descriptive snapshots only.
    conflicts = report['ed_conflicts']
    partial = envelope.get('partial', {})
    report['partial_sources'] = {}
    if not isinstance(partial, dict):
        conflicts.append('malformed partial envelope')
        return {}
    if not partial:
        return {}
    if conflicts or set(partial) != {stage} or stage not in (
            'spectra','projected','finite_0','finite_1'):
        conflicts.append('unbound partial stage')
        return {}
    obj = partial[stage]
    if not isinstance(obj, dict):
        conflicts.append('malformed partial stage')
        return {}
    prefix = 'failure.box.partial.'+stage

    def select(values, field):
        if not isinstance(values, dict):
            conflicts.append(prefix+' invalid '+field)
            return {}
        out = {}
        for label, arr in values.items():
            if label not in COUNTS or sequence(arr, COUNTS.get(label,0))['reason']:
                conflicts.append(prefix+' invalid '+field+' '+label)
                continue
            out[label] = arr
            path = prefix+'.'+field if field in obj else prefix
            report['partial_sources'][field+'.'+label] = path+'.'+label
        return out

    if stage in ('spectra','projected'):
        if stage in obj and set(obj) & set(COUNTS):
            conflicts.append(prefix+' ambiguous direct and wrapped labels')
            return {}
        return {stage: select(obj.get(stage,obj),stage)}
    checkpoint = mapping(done.get(stage+'_matrices'))
    beta = sorted(set(TIMES))[int(stage[-1])]
    if (checkpoint.get('beta') != beta or obj.get('beta',beta) != beta
            or set(checkpoint) != {'beta','G','K'}):
        conflicts.append(prefix+' invalid checkpoint or beta')
        return {}
    try:
        for name in ('G','K'):
            numeric(checkpoint[name], (DIM,DIM))
            if name in obj:
                require(encode(obj[name]) == encode(checkpoint[name]))
    except Exception:
        conflicts.append(prefix+' invalid or conflicting matrices')
        return {}
    metric = select(obj.get('metric',{}),'metric')
    roots = select(obj.get('roots',{}),'roots')
    for label in list(roots):
        if sequence(roots[label],COUNTS[label],metric.get(label),True)['reason']:
            conflicts.append(prefix+' deficient support '+label)
            del roots[label]
    return {stage:dict(metric=metric,roots=roots)}


def ingest_ed(report, records):
    """Adapt only authenticated snapshots. Preserve originals in ed_coverage."""
    report.update(records)
    report['partial_sections'] = []
    sources = report['ed_sources'] = {name: name+'.box' for name in records}
    failed = report['ed_coverage']['failed']
    if 'failure' not in failed:
        return
    envelope = mapping(failed['failure'])
    conflicts = report['ed_conflicts'] = []
    completed = mapping(envelope.get('completed'))
    stage = envelope.get('failed')
    if stage not in STAGES:
        conflicts.append('unknown failed stage')
        return
    stop = STAGES.index(stage)
    expected = STAGES[5:min(stop, 14)]
    sealed = [s[5:] for s in STAGES[:stop] if s.startswith('seal_')]
    if not isinstance(envelope.get('completed'),dict):
        conflicts.append('malformed completed map')
    if envelope.get('eligible') is not False:
        conflicts.append('invalid eligibility flag')
    if envelope.get('unattempted') != STAGES[stop+1:]:
        conflicts.append('unattempted stage mismatch')
    if envelope.get('sealed') != sealed or set(records) != set(sealed):
        conflicts.append('sealed inventory mismatch')
    for key in sorted(set(completed) ^ set(expected)):
        conflicts.append(('unexpected stage ' if key in completed else 'missing stage ')+key)
    done = {k: completed[k] for k in expected if k in completed}
    prefix = 'failure.box.completed.'

    def reconcile(name, value, origin):
        if name in records:
            if encode(records[name]) != encode(value):
                conflicts.append(name+'.box differs from '+origin)
            return
        report[name] = value
        report['partial_sections'].append(name)
        sources[name] = origin

    extra = partial_sections(report, envelope, stage, done)
    if 'spectra' in extra:
        reconcile('spectra', extra['spectra'], 'failure.box.partial.spectra')
    full = mapping(done.get('spectra'))
    if 'spectra' in done:
        report['ed_spectrum_metadata'] = {k: full.get(k) for k in ('dimension', 'multiplicities')}
        if isinstance(full.get('spectra'), dict):
            reconcile('spectra', full['spectra'], prefix+'spectra.spectra')
        else:
            conflicts.append('malformed spectra stage')
    if 'diagnostics' in done:
        diagnostics = mapping(done['diagnostics'])
        if diagnostics:
            reconcile('diagnostics', diagnostics, prefix+'diagnostics')
            for k in ('dimension', 'multiplicities'):
                if k in full and full[k] != diagnostics.get(k):
                    conflicts.append('diagnostics differs from spectra '+k)
        else:
            conflicts.append('malformed diagnostics stage')

    matrices = {}
    origins = {}
    if 'projected' in extra:
        matrices['projected'] = extra['projected']
        origins['projected'] = 'failure.box.partial.projected'
    for key in ('H0', 'projected'):
        if key in done:
            matrices[key] = done[key]
            origins[key] = prefix+key
    finite = []
    for index, beta in enumerate(sorted(set(TIMES))):
        base = f'finite_{index}'
        chosen = None
        for key in (base+'_matrices', base):
            if key not in done:
                continue
            value = mapping(done[key])
            if type(value.get('beta')) not in (float, int) or value['beta'] != beta:
                conflicts.append(key+' beta mismatch')
                continue
            fields = {'beta', 'G', 'K'}
            if key == base:
                fields.update(('metric', 'roots'))
            if set(value) != fields:
                conflicts.append(key+' field mismatch')
            # A matrix-only checkpoint cannot supply a pencil, even if it
            # contains spurious keys. Keep independently usable matrix data.
            snapshot = {k: value[k] for k in fields if k in value}
            if chosen is not None:
                for k in ('G', 'K'):
                    if encode(chosen.get(k)) != encode(snapshot.get(k)):
                        conflicts.append(base+' checkpoint differs for '+k)
                    if k not in snapshot and k in chosen:
                        snapshot[k] = chosen[k]
                        origins[f'finite-{len(finite)}.{k}'] = prefix+base+'_matrices'
            chosen = snapshot
            origins[f'finite-{len(finite)}'] = prefix+key
        if chosen is not None:
            if base in extra:
                chosen.update(extra[base])
                origins[f'finite-{len(finite)}.pencil'] = 'failure.box.partial.'+base
            finite.append(chosen)
    if finite:
        matrices['finite'] = finite
    if matrices:
        if 'matrices' in records:
            normal = mapping(records['matrices'])
            for key, value in matrices.items():
                if encode(normal.get(key)) != encode(value):
                    conflicts.append('matrices.box differs from completed '+key)
            report['alternate_matrix_sources'] = origins
        else:
            reconcile('matrices', matrices, origins)



def assess(mc_key, ed_key, attestation):
    report = dict(status='inconclusive', attestation=attestation)
    try:
        for k in ('reviewed', 'attempts_reconciled', 'authorized', 'locks_verified',
                  'independent', 'origins_verified'):
            require(attestation[k] is True)
        mc, ed = [mapping(attestation.get(k)) for k in ('mc', 'ed')]
        records, report['ed_coverage'] = collect('ed', ed_key, ed)
        ingest_ed(report, records)
        records, detail = collect('mc', mc_key, mc)
        report['mc_coverage'] = detail
        report['predictions'] = recover(records, detail, mc)
        describe(report)
        report['distinct_manifests'] = bool(mc.get('manifest') and ed.get('manifest')
                                            and mc['manifest'] != ed['manifest'])
        decide(report)
        encode(report)
    except Exception:
        report.update(status='inconclusive', error=traceback.format_exc())
    for category in ('gates','numerical_gates','ed_checks'):
        report.setdefault(category, {'all':'unattempted: earlier stage unavailable'})
    report['exceptions'] = {k: {name:v for name,v in report[k].items() if v != 'passed'}
                            for k in ('gates','numerical_gates','ed_checks')}
    return report


def audit_once(target, mc_key, ed_key, audit_key, attestation):
    os.mkdir(target, 0o700)
    save(target, 'audit', audit_key, assess(mc_key, ed_key, attestation))

#!/usr/bin/env python3
"""Independent sealed comparison for the N=5 one-point study."""
import argparse
import csv
import hashlib
import json
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import scipy

MC_PIN = 'c526b83da0b9eb3ebdb887d6f956f9a868fd5bcc'
ED_PIN = '4b38d211788554bb598158ecfc089fcd439865bc'
CONTRACT = 'A44F2D47D6242FB23070F7E46E8E5BF1A17552641E7C59B4B43CCE2A8C47327A'
SCHEMA_SHA256 = '8315dab005f543e5b20d9c14bc12eeca8f8c0703b8da192ef57ddb638b61ffd6'
STAGES = ('pilot', 'warm', 'middle', 'long', 'fine')
SETTINGS = {
    'pilot': (0.5, 0.025, 64, '0.5'),
    'warm': (0.5, 0.025, 128, '0.5'),
    'middle': (1.0, 0.025, 128, '1'),
    'long': (2.0, 0.025, 128, '2'),
    'fine': (2.0, 0.0125, 128, '2'),
}
TRIALS = ('even', 'odd')
OBS = ('even', 'odd', 'gap')
KEEP = 512
ERRORS = (OSError, ValueError, ArithmeticError, TypeError, KeyError,
          IndexError, UnicodeError, csv.Error, Warning)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def number(x):
    require(type(x) in (int, float), 'expected real number')
    x = float(x)
    require(math.isfinite(x), 'nonfinite number')
    return x


def real(x):
    return number(float(x))


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, 'duplicate JSON key ' + key)
        result[key] = value
    return result


def load_json(path):
    with path.open(encoding='utf-8') as f:
        return json.load(f, object_pairs_hook=unique_object)


def clean(value):
    if isinstance(value, dict):
        return {k: clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if isinstance(value, np.generic):
        return clean(value.item())
    if isinstance(value, float):
        require(math.isfinite(value), 'nonfinite derived result')
    return value


def write_json(path, value):
    data = json.dumps(clean(value), allow_nan=False, indent=2, sort_keys=True)
    with path.open('x', encoding='utf-8') as f:
        f.write(data + '\n')


def flags(record, fields):
    if not isinstance(record, dict):
        return ['missing status record']
    return ['missing or failed ' + k for k in fields if record.get(k) is not True]


def precheck(doc, digest):
    require(isinstance(doc, dict), 'invalid operational document')
    errors = []
    for k, expected in (('schema', 'onegap-precheck-v1'), ('mc_pin', MC_PIN),
                        ('ed_pin', ED_PIN), ('contract', CONTRACT),
                        ('ed_schema_sha256', SCHEMA_SHA256),
                        ('comparator_sha256', digest)):
        if doc.get(k) != expected:
            errors.append(k + ' mismatch')
    errors.extend(flags(doc, ('source_reviews_passed', 'comparator_review_passed',
                              'inputs_locked', 'epyc9755_confirmed')))
    for name, required in (
            ('mc_check', ('clean_exit', 'all_tests_run', 'no_skips', 'no_warnings', 'passed')),
            ('ed_check', ('clean_exit', 'no_warnings', 'assembly_passed', 'trials_passed', 'passed'))):
        errors.extend(name + ': ' + e for e in flags(doc.get(name), required))
    if not isinstance(doc.get('stages'), dict):
        errors.append('missing stage attestations')
    return errors


def read_trial(path, warm):
    kept = []
    with path.open(encoding='utf-8') as f:
        for i, line in enumerate(f):
            t = i - warm
            require(t < KEEP, 'extra record')
            row = json.loads(line)
            require(isinstance(row, list) and len(row) == (2 if t < 0 else 7),
                    'record shape at sweep ' + str(t))
            require(type(row[0]) is int and row[0] == t,
                    'missing, repeated or unordered sweep ' + str(t))
            values = [number(v) for v in row[1:]]
            require(0 <= values[0] <= 1, 'invalid acceptance at sweep ' + str(t))
            if t >= 0:
                kept.append(values)
    require(len(kept) == KEEP, 'incomplete retained sequence')
    return np.asarray(kept, dtype=np.float64)


def jackknife(z, n, block):
    bz = z.reshape(-1, block).mean(axis=1)
    bn = n.reshape(-1, block).mean(axis=1)
    count = len(bz)
    mz, mn = float(bz.mean()), float(bn.mean())
    require(mz > 0, 'nonpositive full denominator')
    dz = (count * mz - bz) / (count - 1)
    dn = (count * mn - bn) / (count - 1)
    require(bool(np.all(dz > 0)), 'nonpositive deleted denominator')
    energy = mn / mz
    deleted = dn / dz
    def stats(center, x):
        mean = x.mean()
        return dict(value=center,
                    se=float(np.sqrt((count - 1) / count * np.sum((x - mean) ** 2))),
                    bias=float((count - 1) * (mean - center)),
                    max_delete=float(np.max(np.abs(x - center))))
    return clean(dict(block=block, blocks=count, phase=stats(mz, dz),
                      energy=stats(energy, deleted), min_delete_denominator=float(dz.min())))


def ess(series):
    # Direct lag sums implement the same biased ACF as zero-padded FFT.
    x = np.asarray(series, dtype=np.float64)
    x = x - x.mean()
    denominator = float(np.dot(x, x))
    if denominator == 0:
        return dict(value=0.0, reason='constant_series')
    require(math.isfinite(denominator) and denominator > 0, 'invalid autocovariance')
    total = 0.0
    for lag in range(0, len(x) // 4, 2):
        pair = sum(float(np.dot(x[:len(x)-k], x[k:])) / denominator
                   for k in (lag, lag + 1))
        require(math.isfinite(pair), 'nonfinite autocorrelation')
        if pair <= 0:
            return dict(value=len(x) / max(1.0, 2 * total - 1),
                        reason=None, first_nonpositive_pair=lag // 2)
        total += pair
    return dict(value=0.0, reason='positive_pairs_reach_cutoff')


def screen(delta, se, allowance=0.0):
    delta, se, allowance = number(delta), number(se), number(allowance)
    require(se >= 0 and allowance >= 0, 'negative uncertainty')
    limit = 4 * se + allowance
    return clean(dict(delta=delta, se=se, allowance=allowance,
                      limit=limit, passed=abs(delta) <= limit))


def block_zero(x):
    means = x.reshape(16, 32).mean(axis=1)
    return screen(float(x.mean()), float(means.std(ddof=1) / math.sqrt(16)))


def trial_statistics(a):
    # Acceptance, Re z, Im z, Re n, Im n, log|D|.
    z, n = a[:, 1], a[:, 3]
    out = dict(acceptance=float(a[:, 0].mean()), windows={}, ess={}, checks={},
               halves={}, imaginary={}, se_ratio=None, errors=[])
    checks = out['checks']
    checks['acceptance'] = 0.05 <= out['acceptance'] <= 0.995
    for name, sl, size in (('main', slice(None), 32), ('short', slice(None), 16),
                           ('first', slice(0, 256), 32), ('last', slice(256, 512), 32)):
        try:
            w = jackknife(z[sl], n[sl], size)
            out['windows'][name] = w
            checks[name + '_positive_energy_se'] = w['energy']['se'] > 0
        except ERRORS as exc:
            out['windows'][name] = None
            out['errors'].append(name + ': ' + str(exc))
    main, short, first, last = (out['windows'][k] for k in ('main', 'short', 'first', 'last'))
    for key in ('log_modulus', 'phase', 'linearized_energy'):
        try:
            if key == 'linearized_energy':
                require(main is not None, 'main energy undefined')
                x = n - main['energy']['value'] * z
            else:
                x = a[:, 5] if key == 'log_modulus' else z
            stat = ess(x)
            out['ess'][key] = stat
            checks['ess_' + key] = stat['value'] >= 64
        except ERRORS as exc:
            out['ess'][key] = None
            out['errors'].append(key + ': ' + str(exc))
    if main is not None:
        e, phase = main['energy'], main['phase']
        checks['phase_significance'] = phase['value'] > 5 * phase['se']
        checks['bias'] = abs(e['bias']) <= 0.5 * e['se']
        checks['maximum_deletion'] = e['max_delete'] <= 2 * e['se']
    if main is not None and short is not None and short['energy']['se'] > 0:
        out['se_ratio'] = main['energy']['se'] / short['energy']['se']
        checks['se_ratio'] = 0.5 <= out['se_ratio'] <= 2
    else:
        out['errors'].append('undefined main/short energy SE ratio')
    for key in ('energy', 'phase'):
        if first is None or last is None:
            out['halves'][key] = None
            out['errors'].append('undefined half comparison ' + key)
        else:
            x, y = first[key], last[key]
            test = screen(x['value'] - y['value'], math.hypot(x['se'], y['se']))
            out['halves'][key] = test
            checks['halves_' + key] = test['passed']
    for key, col in (('phase', 2), ('numerator', 4)):
        try:
            test = block_zero(a[:, col])
            out['imaginary'][key] = test
            checks['imaginary_' + key] = test['passed']
        except ERRORS as exc:
            out['imaginary'][key] = None
            out['errors'].append('imaginary ' + key + ': ' + str(exc))
    out['errors'].extend(k for k, passed in checks.items() if not passed)
    out['passed'] = not out['errors']
    return clean(out)


def parse_reference(rows, key):
    require([r[0] for r in rows] == ['meta', 'assembly', 'global', 'odd', 'gap',
            'finite', 'complete'], 'missing, duplicate, extra or unordered ED records')
    meta, assembly, ground, odd, gap, finite, complete = rows
    require(len(meta) == 15 and meta[1] == ED_PIN and meta[2] == CONTRACT,
            'ED source or contract mismatch')
    require(meta[3:6] == ['1.11.7', '2.0.1', key], 'ED version or stage mismatch')
    require([real(x) for x in meta[6:11]] == [5, 5, 3.160, 9.5, 2.0], 'ED model mismatch')
    require(meta[11:] == ['absolute_total', 'D', 'sum_Di_over_sqrt5', 'half_beta'],
            'ED convention mismatch')
    require(len(assembly) == 5 and len(complete) == 1, 'assembly/completion schema')
    dim = int(assembly[1])
    require(0 < dim <= 252, 'invalid odd dimension')
    signs, herm, comm = [real(x) for x in assembly[2:]]
    require(0 <= signs < 1e-10 and 0 <= herm < 1e-10 and 0 <= comm < 1e-9,
            'ED assembly diagnostics')
    asym, support = {}, {}
    for name, row, expected in (('even', ground, 252), ('odd', odd, dim)):
        require(len(row) == 13, 'ED eigensystem row')
        energy, dimension, multiplicity, width = real(row[1]), int(row[2]), int(row[3]), real(row[4])
        sep = float(row[5])
        residual, orth, eta, weight, low, high = [real(x) for x in row[6:12]]
        require(dimension == expected and 1 <= multiplicity <= dimension, 'ED dimensions')
        require((math.isfinite(sep) and sep > 0 and multiplicity < dimension) or
                (row[5] == 'Inf' and multiplicity == dimension), 'ED separation')
        require(0 <= residual < 1e-9 and 0 <= orth < 1e-10 and eta >= 0,
                'ED residual, orthogonality or uncertainty')
        require(row[12] == 'supported', name + ' support: ' + row[12])
        require(multiplicity == 1 and width == 0 and sep > 4 * eta and
                weight >= 0 and 0 < low <= high <= 1, 'inconsistent supported target')
        support[name] = dict(state=row[12], dimension=dimension, multiplicity=multiplicity,
                             width=width, separation='Inf' if math.isinf(sep) else sep,
                             residual=residual, orth=orth, weight=weight, low=low, high=high)
        asym[name] = dict(value=energy, uncertainty=eta)
    require(len(gap) == 3, 'ED asymptotic gap row')
    g, ug = real(gap[1]), real(gap[2])
    require(g == asym['odd']['value'] - asym['even']['value'] and
            ug == asym['odd']['uncertainty'] + asym['even']['uncertainty'] and
            ug >= 0 and g >= -ug, 'inconsistent asymptotic gap or uncertainty')
    asym['gap'] = dict(value=g, uncertainty=ug)
    require(len(finite) == 13, 'ED finite row requires 13 fields')
    beta, theta, zp, ep, rp, zm, em, rm, eg, up, um, ueg = [real(x) for x in finite[1:]]
    require(beta == float(key) and theta == beta / 2, 'ED beta or theta')
    require(zp >= sys.float_info.min and zm >= sys.float_info.min and
            0 <= rp < 1e-9 and 0 <= rm < 1e-9, 'ED projected norms or vector diagnostics')
    require(up >= 0 and um >= 0 and ueg >= 0 and ueg == up + um and eg == em - ep,
            'ED finite difference or uncertainty sum')
    projected = {'even': dict(value=ep, uncertainty=up),
                 'odd': dict(value=em, uncertainty=um),
                 'gap': dict(value=eg, uncertainty=ueg)}
    return clean(dict(beta=beta, asymptotic=asym, finite=projected, support=support,
                      assembly=dict(odd_dimension=dim, signs=signs, asymmetry=herm,
                                    commutator=comm), norms=[zp, zm],
                      vector_discrepancies=[rp, rm]))


def read_reference(path, key, refs):
    result = dict(valid=False, errors=[], rows=[], support_states=[], parsed=None)
    try:
        with path.open(encoding='utf-8', newline='') as f:
            for row in csv.reader(f, strict=True):
                result['rows'].append(row)
                if not row:
                    result['errors'].append('blank ED record')
                elif row[0] == 'failure':
                    result['errors'].append('ED failure: ' + repr(row[1:]))
                elif row[0] in ('global', 'odd') and len(row) == 13:
                    result['support_states'].append([row[0], row[12]])
                    if row[12] != 'supported':
                        result['errors'].append(row[0] + ' support: ' + row[12])
        require(all(result['rows']), 'empty ED row')
        parsed = parse_reference(result['rows'], key)
        result['parsed'] = parsed
        for other in refs.values():
            if other['valid']:
                old = other['parsed']
                require(parsed['asymptotic'] == old['asymptotic'] and
                        parsed['support'] == old['support'],
                        'inconsistent repeated ED asymptotic records or dimensions')
        result['valid'] = not result['errors']
    except ERRORS as exc:
        result['errors'].append(str(exc))
    return result


def blank_stage(stage, reason=None):
    beta, dt, warm, key = SETTINGS[stage]
    errors = [] if reason is None else [reason]
    trials = {k: dict(passed=None, errors=errors.copy()) for k in TRIALS}
    rows = {q: dict(stage=stage, observable=q, beta=beta, dt=dt, discard=warm,
                    keep=KEEP, mc=None, finite_ed=None, asymptotic_ed=None,
                    finite_comparison=None, projection=None, asymptotic_comparison=None,
                    stage_difference=None, errors=errors.copy()) for q in OBS}
    return dict(stage=stage, ed_beta=key, trials=trials, rows=rows,
                errors=errors, passed=None, state=reason)


def compare_stage(stage, root, doc, previous, refs):
    beta, dt, warm, key = SETTINGS[stage]
    record = blank_stage(stage)
    att = doc['stages'].get(stage)
    access = flags(att, ('authorized', 'mc_locked', 'ed_locked', 'inputs_verified',
                         'stage_metadata_verified', 'trial_metadata_verified'))
    if isinstance(att, dict):
        for k, expected in (('mc_pin', MC_PIN), ('ed_pin', ED_PIN), ('ed_beta', key),
                            ('stage', stage), ('stream', STAGES.index(stage) + 101),
                            ('beta', beta), ('dt', dt), ('discard', warm), ('keep', KEEP)):
            if isinstance(att.get(k), bool) or att.get(k) != expected:
                access.append('stage metadata mismatch: ' + k)
    if access:
        record = blank_stage(stage, 'UNVERIFIED_OR_UNAUTHORIZED_INPUTS')
        record['errors'].extend(access)
        record['passed'] = False
        return record
    execution_errors = flags(att, ('mc_clean_exit', 'ed_clean_exit', 'no_warnings'))
    record['errors'].extend(execution_errors)
    mc = {}
    for name in TRIALS:
        try:
            a = read_trial(root / 'mc' / stage / (name + '.jsonl'), warm)
            stat = trial_statistics(a)
            record['trials'][name] = stat
            if not stat['passed']:
                record['errors'].append(name + ' diagnostics failed')
            main = stat['windows']['main']
            if main is not None:
                e = main['energy']
                mc[name] = dict(value=e['value'], se=e['se'])
        except ERRORS as exc:
            record['trials'][name] = dict(passed=False, errors=[str(exc)])
            record['errors'].append(name + ': ' + str(exc))
    if all(k in mc for k in TRIALS):
        mc['gap'] = dict(value=mc['odd']['value'] - mc['even']['value'],
                         se=math.hypot(mc['odd']['se'], mc['even']['se']))
    if key not in refs:
        refs[key] = read_reference(root / 'ed' / key / 'reference.csv', key, refs)
    ed = refs[key]
    ref = ed['parsed'] if ed['valid'] else None
    if ref is None:
        record['errors'].extend('ED: ' + e for e in ed['errors'])
    for q, row in record['rows'].items():
        try:
            row['mc'] = mc.get(q)
            if q not in mc:
                row['errors'].append('missing or undefined MC estimate')
            if ref is None:
                row['errors'].append('missing or invalid ED reference')
            else:
                finite, asym = ref['finite'][q], ref['asymptotic'][q]
                row['finite_ed'], row['asymptotic_ed'] = finite, asym
                p = finite['value'] - asym['value']
                u = finite['uncertainty'] + asym['uncertainty']
                row['projection'] = clean(dict(delta=p, uncertainty=u, allowance=abs(p) + u))
                if q in mc:
                    m = mc[q]
                    test = screen(m['value'] - finite['value'], m['se'], finite['uncertainty'])
                    row['finite_comparison'] = test
                    if not test['passed']:
                        row['errors'].append('finite-beta compatibility failed')
                    row['asymptotic_comparison'] = clean(dict(delta=m['value'] - asym['value'],
                        mc_se=m['se'], ed_uncertainty=asym['uncertainty']))
            if previous is not None:
                old = previous['rows'][q]['mc']
                if old is None or q not in mc:
                    row['errors'].append('undefined preceding-stage difference')
                else:
                    diff = mc[q]['value'] - old['value']
                    se = math.hypot(mc[q]['se'], old['se'])
                    change = dict(previous=previous['stage'], delta=diff, se=se)
                    if stage in ('warm', 'fine'):
                        change.update(screen(diff, se))
                        if not change['passed']:
                            row['errors'].append('discard or step compatibility failed')
                    if stage == 'fine':
                        change['sensitivity'] = abs(diff) + 4 * se
                    row['stage_difference'] = clean(change)
        except ERRORS as exc:
            row['errors'].append('undefined comparison: ' + str(exc))
        if execution_errors:
            row['errors'].extend(execution_errors)
        if row['errors']:
            record['errors'].append(q + ': ' + ', '.join(row['errors']))
    record['passed'] = not record['errors']
    return clean(record)


def positivity(lower, valid):
    if lower is None or not valid:
        return 'UNDEFINED_OR_INVALID_INPUT'
    return 'POSITIVE' if lower > 0 else 'UNRESOLVED_NONZERO_GAP'


def final_assessment(fine, chain_passed, att):
    result = dict(finite_setting_status='UNDEFINED_OR_INVALID_INPUT',
                  ed_status='UNDEFINED_OR_INVALID_INPUT', projection_adequate=None,
                  step_compatible=None, finite_compatible=None,
                  unconditional_status='INSUFFICIENT_SYSTEMATIC_CONTROL',
                  unconditional_systematic_control=False,
                  conditional_assumption='UNVERIFIED_FACTOR_TWO_ABSOLUTE_BIAS_CONTRACTION_FOR_EACH_Q',
                  conditional_status='UNDEFINED_OR_INVALID_INPUT',
                  conditional_lower=None, conditional_components=None, observables={})
    for q, row in fine['rows'].items():
        m, a, p, d = (row[k] for k in ('mc', 'asymptotic_ed', 'projection', 'stage_difference'))
        item = dict(projection_passed=None, projection_limit=None, step_sensitivity=None,
                    conditional_step_allowance=None, conditional_agreement=None)
        result['observables'][q] = item
        if m is not None and p is not None:
            item['projection_limit'] = m['se'] + p['uncertainty']
            item['projection_passed'] = abs(p['delta']) <= item['projection_limit']
        if d is not None and 'sensitivity' in d:
            item['step_sensitivity'] = d['sensitivity']
            item['conditional_step_allowance'] = d['sensitivity']
        if m is not None and a is not None and p is not None and item['conditional_step_allowance'] is not None:
            item['conditional_agreement'] = screen(m['value'] - a['value'], m['se'],
                a['uncertainty'] + p['allowance'] + item['conditional_step_allowance'])
    gap = fine['rows']['gap']
    m, a, p = gap['mc'], gap['asymptotic_ed'], gap['projection']
    valid_mc = (all(fine['trials'][k]['passed'] is True for k in TRIALS) and
                not flags(att, ('mc_clean_exit', 'no_warnings')))
    if m is not None:
        result['finite_setting_lower'] = m['value'] - 4 * m['se']
        result['finite_setting_status'] = positivity(result['finite_setting_lower'], valid_mc)
    if a is not None:
        result['ed_lower'] = a['value'] - a['uncertainty']
        result['ed_status'] = positivity(result['ed_lower'],
                                        not flags(att, ('ed_clean_exit', 'no_warnings')))
    proj = [v['projection_passed'] for v in result['observables'].values()]
    if None not in proj:
        result['projection_adequate'] = all(proj)
    for field, source in (('step_compatible', 'stage_difference'),
                          ('finite_compatible', 'finite_comparison')):
        tests = [r[source] for r in fine['rows'].values()]
        if all(t is not None and 'passed' in t for t in tests):
            result[field] = all(t['passed'] for t in tests)
    s = result['observables']['gap']['conditional_step_allowance']
    if m is not None and p is not None and s is not None:
        result['conditional_components'] = dict(gap=m['value'], four_se=4 * m['se'],
                                                projection=p['allowance'], step=s)
        result['conditional_lower'] = m['value'] - 4 * m['se'] - p['allowance'] - s
    agreements = [v['conditional_agreement'] for v in result['observables'].values()]
    if not chain_passed:
        result['conditional_status'] = 'STAGE_FAILED_OR_INCOMPLETE'
    elif result['projection_adequate'] is not True:
        result['conditional_status'] = 'INSUFFICIENT_PROJECTION'
    elif result['ed_status'] != 'POSITIVE':
        result['conditional_status'] = 'ED_POSITIVITY_NOT_ESTABLISHED'
    elif result['conditional_lower'] is None or any(t is None for t in agreements):
        result['conditional_status'] = 'UNDEFINED_OR_INVALID_INPUT'
    elif result['conditional_lower'] <= 0:
        result['conditional_status'] = 'UNRESOLVED_NONZERO_GAP'
    elif not all(t['passed'] for t in agreements):
        result['conditional_status'] = 'CONDITIONAL_AGREEMENT_FAILED'
    else:
        result['conditional_status'] = 'CONDITIONALLY_RESOLVED_POSITIVE_MC_GAP'
    return clean(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--through', required=True, choices=('precheck',) + STAGES)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--precheck', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    warnings.simplefilter('error')
    np.seterr(divide='raise', invalid='raise', over='raise')
    args.out.mkdir(exist_ok=False)
    digest = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    table = dict(through=args.through, mc_pin=MC_PIN, ed_pin=ED_PIN, contract=CONTRACT,
                 ed_schema_sha256=SCHEMA_SHA256, comparator_sha256=digest,
                 precheck_errors=[], stages={}, references={}, final=None,
                 thresholds=dict(acceptance=[0.05, 0.995], min_ess=64,
                     phase_strict_se=5, energy_se_ratio=[0.5, 2], bias_se=0.5,
                     maximum_deletion_se=2, contrast_se=4, projection_fine_se=1,
                     positive_energy_se_all_windows=True, positive_denominators=True,
                     zero_se_requires_exact_zero=True),
                 limitations=['One chain per trial does not establish convergence.',
                    'Four-SE screens have no simultaneous coverage guarantee.',
                    'ED uncertainties are conditional numerical estimates, not statistical SE.',
                    'Step sensitivity does not establish a residual bias bound.'])
    status = dict(through=args.through, precheck_passed=False, stages={},
                  next_permission=None, decision='STOP_AND_DIAGNOSE',
                  final_assessment_available=False, automatic_escalation=False)
    doc = {}
    try:
        require(sys.version_info[:3] == (3, 9, 25), 'Python version')
        require(np.__version__ == '2.0.2' and scipy.__version__ == '1.13.1', 'dependency versions')
        doc = load_json(args.precheck)
        table['precheck_errors'] = precheck(doc, digest)
        status['precheck_passed'] = not table['precheck_errors']
    except ERRORS as exc:
        table['precheck_errors'].append(str(exc))
    limit = -1 if args.through == 'precheck' else STAGES.index(args.through)
    proceed = status['precheck_passed']
    previous = None
    for index, stage in enumerate(STAGES):
        if index > limit:
            record = blank_stage(stage, 'NOT_YET_AUTHORIZED')
        elif not proceed:
            record = blank_stage(stage, 'BLOCKED_PREREQUISITE')
        else:
            try:
                record = compare_stage(stage, args.inputs, doc, previous, table['references'])
            except ERRORS as exc:
                record = blank_stage(stage, 'COMPARISON_ERROR')
                record['errors'].append(str(exc))
                record['passed'] = False
            record['state'] = 'PASS' if record['passed'] else 'FAIL'
            previous = record
            proceed = record['passed']
        table['stages'][stage] = record
        status['stages'][stage] = record['state']
    if limit == len(STAGES) - 1:
        try:
            att = doc.get('stages', {}).get('fine', {}) if isinstance(doc, dict) else {}
            table['final'] = final_assessment(table['stages']['fine'], proceed, att)
            status['final_assessment_available'] = True
        except ERRORS as exc:
            table['final'] = dict(errors=[str(exc)], conditional_status='UNDEFINED_OR_INVALID_INPUT',
                                  unconditional_status='INSUFFICIENT_SYSTEMATIC_CONTROL')
            proceed = False
    if proceed:
        if limit < len(STAGES) - 1:
            status['next_permission'] = STAGES[limit + 1]
            status['decision'] = 'ELIGIBLE_FOR_NEXT_STAGE_APPROVAL'
        else:
            status['decision'] = 'FINAL_REPORT_ONLY'
    write_json(args.out / 'comparison.json', table)
    write_json(args.out / 'status.json', status)
    return 0 if proceed else 1


if __name__ == '__main__':
    sys.exit(main())

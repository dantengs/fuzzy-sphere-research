#!/usr/bin/env python3
"""One-point N=5 comparison. Draft pending source/interface freeze and independent review."""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
import scipy

# Replace only after the final source revisions and interface have been reviewed.
MC_PIN = None
ED_PIN = None
CONTRACT = None
INTERFACE_FROZEN = False
INDEPENDENTLY_REVIEWED = False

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
# No residual step-bias conversion has been authorized.
STEP_FACTOR = None


def require(condition, message):
    if not condition:
        raise ValueError(message)


def number(x):
    require(type(x) in (int, float), 'expected real number')
    x = float(x)
    require(math.isfinite(x), 'nonfinite number')
    return x


def real(s):
    return number(float(s))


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
        require(math.isfinite(value), 'nonfinite output')
    return value


def write_json(path, value):
    data = json.dumps(clean(value), allow_nan=False, indent=2, sort_keys=True)
    with path.open('x', encoding='utf-8') as f:
        f.write(data + '\n')


def external_check(record, fields):
    require(isinstance(record, dict), 'missing status record')
    for key in fields:
        require(record.get(key) is True, 'missing or failed ' + key)


def verify_precheck(doc):
    require(isinstance(doc, dict), 'invalid precheck document')
    require(doc.get('schema') == 'onegap-precheck-v1', 'precheck schema')
    require(doc.get('mc_pin') == MC_PIN, 'MC pin mismatch')
    require(doc.get('ed_pin') == ED_PIN, 'ED pin mismatch')
    require(doc.get('contract') == CONTRACT, 'contract mismatch')
    external_check(doc, ('source_reviews_passed', 'comparator_review_passed',
                         'inputs_locked', 'epyc9755_confirmed'))
    external_check(doc.get('mc_check'), ('clean_exit', 'all_tests_run',
                   'no_skips', 'no_warnings', 'passed'))
    external_check(doc.get('ed_check'), ('clean_exit', 'no_warnings',
                   'assembly_passed', 'trials_passed', 'passed'))
    require(isinstance(doc.get('stages'), dict), 'missing stage attestations')


def read_trial(path, warm, layers):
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
            require(0 <= values[0] <= 1, 'invalid acceptance fraction')
            require(values[0] == round(values[0] * layers) / layers,
                    'acceptance inconsistent with layer count')
            if t >= 0:
                kept.append(values)
    require(len(kept) == KEEP, 'incomplete retained sequence')
    return np.asarray(kept, dtype=np.float64)


def jackknife(z, n, block):
    require(len(z) == len(n) and len(z) % block == 0, 'invalid blocking')
    bz = z.reshape(-1, block).mean(axis=1)
    bn = n.reshape(-1, block).mean(axis=1)
    count = len(bz)
    require(count > 1, 'insufficient blocks')
    mz = float(bz.mean())
    mn = float(bn.mean())
    require(mz > 0, 'nonpositive full denominator')
    dz = (count * mz - bz) / (count - 1)
    dn = (count * mn - bn) / (count - 1)
    require(bool(np.all(dz > 0)), 'nonpositive deleted denominator')
    energy = mn / mz
    deleted = dn / dz
    def se(x):
        return float(np.sqrt((count - 1) / count * np.sum((x - x.mean()) ** 2)))
    result = dict(block=block, blocks=count, phase=mz, phase_se=se(dz),
                  energy=energy, se=se(deleted),
                  bias=float((count - 1) * (deleted.mean() - energy)),
                  max_delete=float(np.max(np.abs(deleted - energy))),
                  min_delete_denominator=float(dz.min()))
    return clean(result)


def ess(series):
    # Direct lag sums independently reproduce the producer's biased FFT ACF.
    x = np.asarray(series, dtype=np.float64)
    x = x - x.mean()
    denom = float(np.dot(x, x))
    if denom == 0:
        return dict(value=0.0, reason='constant_series')
    require(math.isfinite(denom) and denom > 0, 'invalid autocovariance')
    total = 0.0
    for lag in range(0, len(x) // 4, 2):
        pair = 0.0
        for k in (lag, lag + 1):
            pair += float(np.dot(x[:len(x)-k], x[k:])) / denom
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
    means = x.reshape(-1, 32).mean(axis=1)
    return screen(float(means.mean()), float(means.std(ddof=1) / math.sqrt(len(means))))


def trial_statistics(a):
    # Columns after sweep number: acceptance, Re z, Im z, Re n, Im n, log|D|.
    z, n = a[:, 1], a[:, 3]
    out = dict(acceptance=float(a[:, 0].mean()), windows={}, ess={},
               checks={}, errors=[])
    checks = out['checks']
    checks['acceptance'] = 0.05 <= out['acceptance'] <= 0.995
    for name, sl, size in (('main', slice(None), 32), ('short', slice(None), 16),
                           ('first', slice(0, 256), 32), ('last', slice(256, 512), 32)):
        try:
            w = jackknife(z[sl], n[sl], size)
            out['windows'][name] = w
            checks[name + '_positive_energy_se'] = w['se'] > 0
        except (ValueError, ArithmeticError) as exc:
            out['windows'][name] = None
            out['errors'].append(name + ': ' + str(exc))
    main, short, first, last = (out['windows'][k] for k in ('main', 'short', 'first', 'last'))
    for key, x in (('log_modulus', a[:, 5]), ('phase', z),
                   ('linearized_energy', None if main is None else n - main['energy'] * z)):
        try:
            require(x is not None, 'main energy undefined')
            stat = ess(x)
            out['ess'][key] = stat
            checks['ess_' + key] = stat['value'] >= 64
        except (ValueError, ArithmeticError) as exc:
            out['ess'][key] = None
            out['errors'].append(key + ': ' + str(exc))
    if main is not None:
        checks['phase_significance'] = main['phase'] > 5 * main['phase_se']
        checks['bias'] = abs(main['bias']) <= 0.5 * main['se']
        checks['maximum_deletion'] = main['max_delete'] <= 2 * main['se']
    if main is not None and short is not None and short['se'] > 0:
        out['se_ratio'] = main['se'] / short['se']
        checks['se_ratio'] = 0.5 <= out['se_ratio'] <= 2
    else:
        out['se_ratio'] = None
        out['errors'].append('undefined main/short SE ratio')
    out['halves'] = {}
    for key, err in (('energy', 'se'), ('phase', 'phase_se')):
        if first is None or last is None:
            out['halves'][key] = None
            out['errors'].append('undefined half comparison ' + key)
        else:
            test = screen(first[key] - last[key], math.hypot(first[err], last[err]))
            out['halves'][key] = test
            checks['halves_' + key] = test['passed']
    out['imaginary'] = {}
    for key, col in (('phase', 2), ('numerator', 4)):
        test = block_zero(a[:, col])
        out['imaginary'][key] = test
        checks['imaginary_' + key] = test['passed']
    out['errors'].extend(k for k, passed in checks.items() if not passed)
    out['passed'] = not out['errors']
    return clean(out)


def ed_reference(path, beta_key):
    # PROVISIONAL interface. Confirm finite row order and uncertainty semantics at freeze.
    with path.open(encoding='utf-8', newline='') as f:
        rows = list(csv.reader(f, strict=True))
    require(all(rows), 'blank ED record')
    errors = [r for r in rows if r[0] == 'failure']
    require(not errors, 'ED failure ' + repr(errors))
    require([r[0] for r in rows] == ['meta', 'assembly', 'global', 'odd',
            'gap', 'finite', 'complete'], 'missing, extra or unordered ED records')
    meta, assembly, ground, odd, gap, finite, complete = rows
    require(len(meta) == 15 and meta[1] == ED_PIN and meta[2].upper() == CONTRACT.upper(),
            'ED source or contract metadata')
    require(meta[3:6] == ['1.11.7', '2.0.1', beta_key], 'ED version or beta')
    require([real(x) for x in meta[6:11]] == [5, 5, 3.160, 9.5, 2.0], 'ED model')
    require(meta[11:] == ['absolute_total', 'D', 'sum_Di_over_sqrt5', 'half_beta'],
            'ED convention')
    require(len(assembly) == 5 and len(complete) == 1, 'ED assembly/completion schema')
    require(int(assembly[1]) > 0, 'empty ED odd sector')
    for x in assembly[2:]:
        real(x)
    asym = {}
    support = {}
    for name, row in (('even', ground), ('odd', odd)):
        require(len(row) == 13, 'ED eigensystem row')
        energy, dimension, multiplicity, width = real(row[1]), int(row[2]), int(row[3]), real(row[4])
        sep = float(row[5])
        residual, orth, eta, weight, low, high = [real(x) for x in row[6:12]]
        require(dimension >= multiplicity >= 1 and width >= 0 and
                (math.isfinite(sep) or (sep == math.inf and multiplicity == dimension)),
                'ED eigensystem dimensions or separation')
        require(residual >= 0 and orth >= 0 and eta >= 0 and 0 <= low <= high <= 1,
                'ED uncertainty or support interval')
        support[name] = dict(state=row[12], dimension=dimension, multiplicity=multiplicity,
                             width=width, separation=None if math.isinf(sep) else sep,
                             residual=residual, orth=orth, weight=weight, low=low, high=high)
        require(row[12] == 'supported' and multiplicity == 1 and low > 0,
                'ED target ' + name + ' ' + row[12])
        asym[name] = dict(value=energy, uncertainty=eta)
    require(len(gap) == 3, 'ED asymptotic gap row')
    asym['gap'] = dict(value=real(gap[1]), uncertainty=real(gap[2]))
    require(asym['gap']['value'] == asym['odd']['value'] - asym['even']['value'],
            'inconsistent ED asymptotic gap')
    require(asym['gap']['uncertainty'] == asym['odd']['uncertainty'] + asym['even']['uncertainty'],
            'inconsistent ED asymptotic gap uncertainty')
    require(len(finite) == 12, 'provisional finite ED schema')
    beta, theta, zp, ep, rp, zm, em, rm, eg, up, um = [real(x) for x in finite[1:]]
    require(beta == float(beta_key) and theta == beta / 2, 'ED half beta')
    require(zp > 0 and zm > 0 and rp >= 0 and rm >= 0, 'ED projected norm or discrepancy')
    require(up >= 0 and um >= 0 and eg == em - ep, 'ED finite uncertainty or gap')
    projected = {'even': dict(value=ep, uncertainty=up),
                 'odd': dict(value=em, uncertainty=um),
                 'gap': dict(value=eg, uncertainty=up + um)}
    return clean(dict(beta=beta, asymptotic=asym, finite=projected, support=support,
                      norms=[zp, zm], vector_discrepancies=[rp, rm]))


def blank_row(stage, q):
    beta, dt, warm, key = SETTINGS[stage]
    return dict(stage=stage, observable=q, beta=beta, dt=dt, discard=warm,
                keep=KEEP, mc=None, finite_ed=None, asymptotic_ed=None,
                finite_comparison=None, projection=None, asymptotic_comparison=None,
                stage_difference=None, errors=[])


def compare_stage(stage, root, doc, previous, refs):
    beta, dt, warm, key = SETTINGS[stage]
    record = dict(stage=stage, trials={}, rows={q: blank_row(stage, q) for q in OBS},
                  errors=[], passed=False)
    try:
        attest = doc['stages'].get(stage)
        external_check(attest, ('authorized', 'mc_locked', 'ed_locked', 'mc_clean_exit',
                                 'ed_clean_exit', 'no_warnings', 'inputs_verified'))
        require(attest.get('mc_pin') == MC_PIN and attest.get('ed_pin') == ED_PIN,
                'stage pin mismatch')
        require(attest.get('ed_beta') == key, 'stage ED beta mismatch')
    except (ValueError, KeyError, TypeError) as exc:
        record['errors'].append('attestation: ' + str(exc))
        for q in OBS:
            record['rows'][q]['errors'].append('stage inputs not authorized and verified')
        return record
    mc = {}
    for name in TRIALS:
        try:
            a = read_trial(root / 'mc' / stage / (name + '.jsonl'), warm, round(beta / dt))
            stat = trial_statistics(a)
            record['trials'][name] = stat
            if not stat['passed']:
                record['errors'].append(name + ' diagnostics failed')
            main = stat['windows']['main']
            if main is not None:
                mc[name] = dict(value=main['energy'], se=main['se'])
        except (OSError, ValueError, ArithmeticError, UnicodeError) as exc:
            record['trials'][name] = dict(passed=False, errors=[str(exc)])
            record['errors'].append(name + ': ' + str(exc))
    if all(k in mc for k in TRIALS):
        mc['gap'] = dict(value=mc['odd']['value'] - mc['even']['value'],
                         se=math.hypot(mc['odd']['se'], mc['even']['se']))
    ref = None
    try:
        if key not in refs:
            refs[key] = ed_reference(root / 'ed' / key / 'reference.csv', key)
        ref = refs[key]
        for other in refs.values():
            require(other['asymptotic'] == ref['asymptotic'], 'asymptotic ED references disagree across beta')
    except (OSError, ValueError, ArithmeticError, csv.Error, UnicodeError) as exc:
        record['errors'].append('ED: ' + str(exc))
        ref = None
    for q, row in record['rows'].items():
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
            row['projection'] = dict(delta=p, uncertainty=u, allowance=abs(p) + u)
            if q in mc:
                m = mc[q]
                test = screen(m['value'] - finite['value'], m['se'], finite['uncertainty'])
                row['finite_comparison'] = test
                if not test['passed']:
                    row['errors'].append('finite-beta compatibility failed')
                row['asymptotic_comparison'] = dict(delta=m['value'] - asym['value'],
                                                     mc_se=m['se'], ed_uncertainty=asym['uncertainty'])
        if previous is not None:
            old = previous['rows'][q]['mc']
            if old is None or q not in mc:
                row['errors'].append('undefined preceding-stage difference')
            else:
                diff = mc[q]['value'] - old['value']
                se = math.hypot(mc[q]['se'], old['se'])
                row['stage_difference'] = dict(previous=previous['stage'], delta=diff, se=se)
                if stage in ('warm', 'fine'):
                    test = screen(diff, se)
                    row['stage_difference'].update(test)
                    if not test['passed']:
                        row['errors'].append('discard or step compatibility failed')
                if stage == 'fine':
                    row['stage_difference']['sensitivity'] = abs(diff) + 4 * se
        if row['errors']:
            record['errors'].append(q + ': ' + ', '.join(row['errors']))
    record['passed'] = not record['errors']
    return clean(record)


def final_assessment(fine, chain_passed):
    result = dict(finite_setting_positive=None, ed_positive=None,
                  projection_adequate=None, step_compatible=None,
                  systematic_control=False, physical_mc_positive=None,
                  physical_status='UNDEFINED_REQUIRED_INPUT', observables={})
    for q, row in fine['rows'].items():
        m, a, p, d = (row[k] for k in ('mc', 'asymptotic_ed', 'projection', 'stage_difference'))
        item = dict(projection_passed=None, step_sensitivity=None,
                    step_allowance=None, asymptotic_agreement=None)
        result['observables'][q] = item
        if m is not None and p is not None:
            item['projection_passed'] = abs(p['delta']) <= m['se'] + p['uncertainty']
        if d is not None:
            item['step_sensitivity'] = d.get('sensitivity')
        if STEP_FACTOR is not None and item['step_sensitivity'] is not None:
            item['step_allowance'] = STEP_FACTOR[q] * item['step_sensitivity']
        if m is not None and a is not None and p is not None and item['step_allowance'] is not None:
            item['asymptotic_agreement'] = screen(m['value'] - a['value'], m['se'],
                a['uncertainty'] + p['allowance'] + item['step_allowance'])
    gap = fine['rows']['gap']
    m, a = gap['mc'], gap['asymptotic_ed']
    if m is not None and m['se'] > 0:
        result['finite_setting_lower'] = m['value'] - 4 * m['se']
        result['finite_setting_positive'] = result['finite_setting_lower'] > 0
    if a is not None:
        result['ed_lower'] = a['value'] - a['uncertainty']
        result['ed_positive'] = result['ed_lower'] > 0
    projection = [item['projection_passed'] for item in result['observables'].values()]
    if None not in projection:
        result['projection_adequate'] = all(projection)
    differences = [r['stage_difference'] for r in fine['rows'].values()]
    if all(d is not None and 'passed' in d for d in differences):
        result['step_compatible'] = all(d['passed'] for d in differences)
    result['systematic_control'] = all(item['step_allowance'] is not None
                                        for item in result['observables'].values())
    if not chain_passed:
        result['physical_status'] = 'STAGE_FAILED_OR_INCOMPLETE'
    elif result['projection_adequate'] is not True:
        result['physical_status'] = 'INSUFFICIENT_PROJECTION'
    elif not result['systematic_control']:
        result['physical_status'] = 'INSUFFICIENT_SYSTEMATIC_CONTROL'
    else:
        lower = (result['finite_setting_lower'] - gap['projection']['allowance']
                 - result['observables']['gap']['step_allowance'])
        result['physical_lower'] = lower
        agreement = all(item['asymptotic_agreement']['passed'] for item in result['observables'].values())
        result['physical_mc_positive'] = bool(lower > 0 and result['ed_positive'] and agreement)
        result['physical_status'] = ('RESOLVED_POSITIVE_MC_GAP' if result['physical_mc_positive']
                                     else 'UNRESOLVED_NONZERO_GAP')
    return clean(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--through', required=True, choices=('precheck',) + STAGES)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--precheck', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if not (INTERFACE_FROZEN and INDEPENDENTLY_REVIEWED and MC_PIN and ED_PIN and CONTRACT):
        parser.error('DRAFT BLOCKED: source/interface freeze and independent review required')
    require(sys.version_info[:3] == (3, 9, 25), 'Python version')
    require(np.__version__ == '2.0.2' and scipy.__version__ == '1.13.1', 'dependency versions')
    np.seterr(divide='raise', invalid='raise', over='raise')
    args.out.mkdir(exist_ok=False)
    table = dict(through=args.through, mc_pin=MC_PIN, ed_pin=ED_PIN, contract=CONTRACT,
                 precheck_errors=[], stages={}, references={}, final=None)
    status = dict(through=args.through, precheck_passed=False, stages={}, next_permission=None,
                  decision='STOP_AND_DIAGNOSE', physical_status='NOT_ASSESSED',
                  automatic_escalation=False)
    doc = None
    try:
        doc = load_json(args.precheck)
        verify_precheck(doc)
        status['precheck_passed'] = True
    except (OSError, ValueError, TypeError, UnicodeError) as exc:
        table['precheck_errors'].append(str(exc))
    limit = -1 if args.through == 'precheck' else STAGES.index(args.through)
    proceed = status['precheck_passed']
    previous = None
    for index, stage in enumerate(STAGES):
        if index > limit:
            state = 'NOT_YET_AUTHORIZED'
        elif not proceed:
            state = 'BLOCKED_PREREQUISITE'
        else:
            try:
                record = compare_stage(stage, args.inputs, doc, previous, table['references'])
            except (ValueError, ArithmeticError, OSError, TypeError, KeyError, csv.Error) as exc:
                record = dict(stage=stage, trials={}, rows={q: blank_row(stage, q) for q in OBS},
                              errors=['comparison error: ' + str(exc)], passed=False)
                for row in record['rows'].values():
                    row['errors'].append('comparison undefined')
            state = 'PASS' if record['passed'] else 'FAIL'
            record['state'] = state
            table['stages'][stage] = record
            status['stages'][stage] = state
            previous = record
            proceed = record['passed']
            continue
        rows = {q: blank_row(stage, q) for q in OBS}
        for row in rows.values():
            row['errors'].append(state)
        table['stages'][stage] = dict(stage=stage, state=state, passed=None,
                                      rows=rows, trials={}, errors=[state])
        status['stages'][stage] = state
    if limit == len(STAGES) - 1:
        table['final'] = final_assessment(table['stages']['fine'], proceed)
        status['physical_status'] = table['final']['physical_status']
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

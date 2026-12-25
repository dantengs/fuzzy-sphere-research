"""Separate private stages. Registration digests must come from independent custody."""
from hashlib import sha256
import numpy as np
from cell import canonical, cell, config
from summary import axes, stats, ROWS
from transport import encode, decode

DX, DY = .316/9.5, .2/9.5
STENCILS = {
    'x': {7:1/(2*DX),1:-1/(2*DX)},
    'y': {5:1/(2*DY),3:-1/(2*DY)},
    'xx': {7:1/DX**2,4:-2/DX**2,1:1/DX**2},
    'yy': {5:1/DY**2,4:-2/DY**2,3:1/DY**2},
    'xy': {p:s/(4*DX*DY) for p,s in ((0,1),(2,-1),(6,-1),(8,1))}}


def digest(x):
    return sha256(encode(x)).hexdigest()


def require(test):
    if not test:
        raise ValueError('invalid grid evidence')


def inventory(split, points, records, registered):
    expected = {f'{n}/{p}':cell(split,n,p) for n in (2,3) for p in points}
    errors = []
    valid = {}
    manifests = set()
    for k in sorted((set(records)|set(registered))-set(expected)):
        errors.append([k,'unexpected'])
    for k,x in expected.items():
        try:
            r = records[k]
            require(digest(r) == registered[k] and canonical(r['cell']) == canonical(x))
            require(r['config'] == config(x) and r['axes'] == axes(x['n']))
            require(isinstance(r['issues'], list))
            for name in ('manifest','predictions_sha256'):
                require(len(r[name]) == 64 and bytes.fromhex(r[name]).hex() == r[name])
            require(r['manifest'] not in manifests)
            manifests.add(r['manifest'])
            for a in r['primary'].values():
                v = np.asarray(a, float)
                require(v.shape == (ROWS,len(r['axes'])) and np.isfinite(v).all())
            if r['issues']:
                errors.append([k,r['issues']])
            elif set(r['primary']) != {'energy','gap','ratio'}:
                errors.append([k,'missing primary'])
            valid[k] = r
        except (KeyError, ValueError, TypeError, AttributeError, OverflowError):
            errors.append([k,'absent or invalid registration or payload'])
    return valid, errors


def independent(arrays, function):
    """Vary one independent cell at a time, keeping all other operands central."""
    center = {k:v[:1] for k,v in arrays.items()}
    parts = [stats(function({**center, k:v})) for k,v in arrays.items()]
    cov = sum(t['cov'] for t in parts)
    return dict(value=parts[0]['value'], cov=cov, se=np.sqrt(cov.diagonal()),
                bias=sum(t['bias'] for t in parts),
                stream_se=np.sqrt(sum(t['stream_se']**2 for t in parts)))


def contrasts(valid):
    out = {}
    for n in (2,3):
        for name in ('energy','gap','ratio'):
            for axis, weights in STENCILS.items():
                key = f'{n}/{name}/{axis}'
                try:
                    a = {p:np.asarray(valid[f'{n}/{p}']['primary'][name]) for p in weights}
                    out[key] = independent(a, lambda z:sum(weights[p]*z[p] for p in weights))
                except KeyError:
                    out[key] = dict(reason='missing operand')
    return out


def features(valid, points):
    return {(n,p):np.asarray(valid[f'{n}/{p}']['primary']['ratio'])[:,
                        [axes(n).index(s) for s in ('L0+/1','L1-/0')]]
            for n in (2,3) for p in points}


def score(z,p):
    return ((z[2,p]-z[3,p])**2).sum(axis=1,keepdims=True)


def design(z):
    # Sample-major batches. Repeat constants for functions unaffected by a deletion.
    def expand(x):
        return np.broadcast_to(x,(max(len(v) for v in z.values()),x.shape[1]))
    scores = [expand(score(z,p)) for p in range(9)]
    def slope(axis):
        return expand(sum(w*(z[2,p]+z[3,p])/2 for p,w in STENCILS[axis].items()))
    jac = np.stack([slope('x'),slope('y')],axis=2)
    return np.column_stack(scores+[jac.reshape(len(jac),4),np.linalg.svd(jac,compute_uv=False)])


def calibrate(records, registered):
    valid, errors = inventory(0,range(9),records,registered)
    report = dict(registry=registered, cells=valid, errors=errors, contrasts=contrasts(valid),
                  candidate=None, validation=[4], reason='incomplete calibration')
    if not errors:
        t = independent(features(valid,range(9)),design)
        report['design'] = t
        report['design_axes'] = [f'score/{p}' for p in range(9)]+[
            'even/x','even/y','odd/x','odd/y','sigma_max','sigma_min']
        scores = t['value'][:9]
        i = int(scores.argmin())
        d = np.eye(9)-np.eye(9)[i]
        cov = d@t['cov'][:9,:9]@d.T
        se = np.sqrt(np.maximum(0,cov.diagonal()))
        report['improvements'] = dict(value=scores-scores[i],cov=cov,se=se)
        if t['value'][-1] <= 4*t['se'][-1]:
            report['reason'] = 'unresolved local sensitivity'
        elif not np.all(np.delete(scores-scores[i]-4*se,i)>0):
            report['reason'] = 'no resolved unique minimum'
        else:
            report.update(candidate=i, validation=sorted({4,i}),
                          reason='interior replication' if i == 4 else 'boundary trend only')
    return decode(encode(report))


def validation_plan(cal, lock):
    require(digest(cal) == lock)
    return [cell(1,n,p) for n in (2,3) for p in cal['validation']]


def validate(cal, lock, records, registered):
    validation_plan(cal,lock)
    points = cal['validation']
    valid, errors = inventory(1,points,records,registered)
    comparisons = {}
    old = cal['cells']
    if {v['manifest'] for v in old.values()} & {v['manifest'] for v in valid.values()}:
        errors.append(['split','reused manifest'])
    for p in points:
        try:
            data = {(split,n):v for split,r in enumerate((old,valid))
                    for (n,_),v in features(r,[p]).items()}
            def difference(z):
                delta = [z[1,n]-z[0,n] for n in (2,3)]
                drift = [((z[s,2]-z[s,3])**2).sum(axis=1) for s in (0,1)]
                a,b = np.broadcast_arrays(*delta)
                return np.column_stack([a,b,drift[1]-drift[0]])
            t = independent(data,difference)
            t['passed'] = bool(np.all(abs(t['value']) <= 4*t['se']))
            comparisons[str(p)] = t
            if not t['passed']:
                errors.append([p,'replication disagreement'])
        except KeyError:
            errors.append([p,'missing operands'])
    return decode(encode(dict(calibration_lock=lock, cells=valid, registry=registered,
                              errors=errors, comparisons=comparisons)))


def release(cal, validation, validation_lock, audits, registered):
    """After both locks only. No reselection, even on missing evidence."""
    require(digest(validation) == validation_lock and digest(cal) == validation['calibration_lock'])
    errors = cal['errors']+validation['errors']
    expected = {}
    for split,report in enumerate((cal,validation)):
        for n in (2,3):
            for p in (range(9) if split == 0 else cal['validation']):
                expected[f'{split}/{n}/{p}'] = report['cells'].get(f'{n}/{p}')
    for k in sorted((set(audits)|set(registered))-set(expected)):
        errors.append([k,'unexpected audit'])
    for k,r in expected.items():
        try:
            a = audits[k]
            require(digest(a) == registered[k] and r is not None)
            require(canonical(a['cell']) == canonical(r['cell']))
            require(a['attestation']['mc']['manifest'] == r['manifest'])
            require(digest(a['predictions']) == r['predictions_sha256'])
            require(a['status'] == 'passed')
        except (KeyError, TypeError, ValueError):
            errors.append([k,'failed, absent or mismatched audit'])
    return dict(validation_lock=validation_lock, audit_inventory=registered,
                errors=errors, replication_accepted=not errors,
                interior_candidate_verified=not errors and cal['candidate']==4)

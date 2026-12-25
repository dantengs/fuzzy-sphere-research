"""Recompute masked scores from stored central fits, without fitting or I/O."""

import numpy as np


GROUPS = 16
FAILED = {'invalid_covariance', 'insufficient_times', 'not_converged', 'fit_numerical_failure'}


def _check(actual, expected, label, atol=0., rtol=1e-7):
    if expected is None:
        if actual is not None:
            raise ValueError(label + ' must be unavailable')
        return
    a = np.asarray(actual)
    if (a.shape != np.shape(expected) or a.dtype.kind not in 'iuf' or
            not np.isfinite(a).all() or
            not np.allclose(a, expected, rtol=rtol, atol=atol)):
        raise ValueError(label + ' mismatch')


def _metrics(row):
    if all(row[key] is None for key in ('cov', 'diag', 'mse')):
        return None
    return np.array([row['cov'], row['diag'], *row['mse']])


def _sample(x, w):
    mean = x.sum(axis=0) / w.sum()
    influence = (x - w[:, None, None] * mean).reshape(len(w), -1) / w.mean()
    cov = np.einsum('ni,nj->ij', influence, influence) / (len(w) * (len(w)-1))
    return mean, (cov + np.diag(cov.diagonal())) / 2


def _scores(curve, means, cov):
    diff = curve - means
    r = diff.reshape(len(means), -1)
    # Dense covariance solve, scaled to keep the two operator units independent.
    s = np.sqrt(cov.diagonal())
    z = r / s
    solved = np.linalg.solve(cov / np.outer(s, s), z.T).T
    return np.column_stack(((z * solved).mean(1), (z*z).mean(1), (diff*diff).mean(1)))


def _summary(warnings, items, order, label):
    expected = [name + '.' + code for name in order for code in items[name]['warnings']]
    if warnings != expected:
        raise ValueError(label + ' inconsistent warning summary')


def _error(value, available, k, label):
    if not available:
        _check(value, None, label)
        return
    a = np.asarray(value)
    if (a.shape != (k,) or a.dtype.kind not in 'iuf' or not np.isfinite(a).all()
            or np.any(a < 0)):
        raise ValueError(label + ' invalid standard error')
    return a


def _paired_bound(a, b, delta, label):
    # Each SE is a scaled Euclidean norm of the same centered deletion vectors.
    a, b, delta = map(np.asarray, (a, b, delta))
    tol = 2e-12 * (a + b)
    if np.any(delta < abs(a - b) - tol) or np.any(delta > a + b + tol):
        raise ValueError(label + ' impossible paired training error or window drift error')


def _fit_state(fit, base, k, label):
    ok, warnings, deleted = fit['converged'], fit['warnings'], fit['delete_warnings']
    if type(ok) is not bool or not isinstance(warnings, list) or ok == bool(FAILED.intersection(warnings)):
        raise ValueError(label + ' inconsistent convergence')
    trials = fit['solver']
    success = [a['loss'] for a in trials if a['status'] > 0]
    if ok:
        if not success or fit['loss'] != min(success):
            raise ValueError(label + ' wrong solver result')
        if (('high_fit_loss' in warnings) != (fit['loss'] > 2) or
                ('partial_start_failure' in warnings) != (len(success) < len(trials))):
            raise ValueError(label + ' inconsistent fit warnings')
    elif success and 'fit_numerical_failure' not in warnings:
        raise ValueError(label + ' successful solver result discarded')
    if (not isinstance(deleted, dict) or set(deleted) - set(map(str, range(GROUPS)))
            or any(not isinstance(v, list) or not v for v in deleted.values())):
        raise ValueError(label + ' invalid deletion warnings')
    bad = sorted(int(i) for i, codes in deleted.items() if FAILED.intersection(codes))
    expected = ['delete_fit_failure'] if bad else []
    expected += ['delete_' + code for code in sorted({c for v in deleted.values() for c in v})]
    if [code for code in warnings if code.startswith('delete_')] != expected:
        raise ValueError(label + ' inconsistent deletion warnings')
    se = _error(fit['se'], ok and not bad, k, label + '.se')
    paired = base is not None and ok and base['converged']
    drift = np.subtract(fit['energy'], base['energy']) if paired else None
    _check(fit['drift'], drift, label + '.drift', rtol=0.)
    available = paired and not bad and base['se'] is not None
    drift_se = _error(fit['drift_se'], available, k, label + '.drift_se')
    if available:
        _paired_bound(se, base['se'], drift_se, label)
    flagged = 'boundary_mode' in warnings
    boundary = False
    if ok:
        # The worker classified q before storing -log(q). Distinct q can
        # round to the same endpoint energy, so equality alone is ambiguous.
        limit = np.sqrt(np.finfo(float).eps)
        low, high = -np.log(1-limit), -np.log(limit)
        levels = np.asarray(fit['energy'])
        boundary = np.any((levels < low) | (levels > high))
        if flagged and np.any((levels == low) | (levels == high)):
            boundary = True
    unstable = se is not None and np.any((2 * se >= fit['energy']) | (se == 0))
    shifted = available and np.any(abs(drift) > 2 * drift_se)
    if (flagged != boundary or (flagged and 'weak_identification' not in warnings) or
            ('unstable_energy' in warnings) != unstable or
            ('window_drift' in warnings) != shifted):
        raise ValueError(label + ' inconsistent level warnings')
    if (('se_unavailable' in warnings) != (ok and bool(bad)) or
            ('paired_drift_unavailable' in warnings) != (base is not None and not available)):
        raise ValueError(label + ' inconsistent error warnings')
    return bad


def _curve(fit, sample, k, label, base):
    failures = _fit_state(fit, base, k, label)
    if not fit['converged']:
        for key in ('energy', 'overlap_at_lo', 'curve', 'loss'):
            _check(fit[key], None, label + '.' + key)
        return None, failures
    mean, cov = sample
    e, v = np.asarray(fit['energy']), np.asarray(fit['overlap_at_lo'])
    if e.shape != (k,) or v.shape != (k, 2) or not np.all(e > 0) or np.any(np.diff(e) < 0):
        raise ValueError(label + ' invalid levels')
    matrices = np.array([v.T @ np.diag(np.exp(-t * e)) @ v for t in range(len(mean))])
    rebuilt = matrices[:, [0, 0, 1], [0, 1, 1]]
    # Cauchy-Schwarz scale also handles cancellation in the off-diagonal.
    envelope = rebuilt.copy()
    envelope[:, 1] = np.sqrt(rebuilt[:, 0]) * np.sqrt(rebuilt[:, 2])
    _check(fit['curve'], rebuilt, label + '.curve', 2e-12 * envelope, rtol=0.)
    # Use the verified curve to avoid amplifying exp/log roundoff in tiny residuals.
    curve = np.asarray(fit['curve'])
    loss = _scores(curve, mean[None], cov)[0, 0]
    _check(fit['loss'], loss, label + '.loss', atol=2e-12)
    return curve, failures


def _report(row, values, bad, label, counts, scale=0., paired=False):
    if row['delete_failures'] != dict(train=bad, validation=list(range(GROUPS)) if values is None else []):
        raise ValueError(label + ' inconsistent deletion failures')
    center = va = total = None
    tr = _metrics(row['train_se'])
    if values is not None:
        center = values[0]
        va = np.sqrt(GROUPS - 1) * np.std(values[1:], axis=0)
        counts['validation_se_checked'] += 1
        scale = np.maximum(scale, abs(values).max(0))
        if not bad:
            if (tr is None or tr.shape != (5,) or tr.dtype.kind not in 'iuf'
                    or not np.isfinite(tr).all() or np.any(tr < 0)):
                raise ValueError(label + ' invalid train_se')
            total = np.hypot(tr, va)
    if total is None:
        _check(tr, None, label + '.train_se')
    warnings = []
    if center is None:
        warnings.append('score_unavailable')
    elif not paired and max(row['cov'], row['diag']) > 2:
        warnings.append('high_prediction_loss')
    if tr is None:
        warnings.append('train_delete_score_unavailable')
    if va is None:
        warnings.append('validation_delete_score_unavailable')
    if warnings != row['warnings']:
        raise ValueError(label + ' inconsistent prediction warnings')
    # Allow cancellation in paired differences on the scale of the parent scores.
    _check(_metrics(row), center, label, 2e-12 * scale)
    _check(_metrics(row['validation_se']), va, label + '.validation_se', 2e-12 * scale)
    _check(_metrics(row['se']), total, label + '.se', 2e-12 * scale)


def _paired_train_errors(row, label):
    delta = _metrics(row['K3_minus_K2']['train_se'])
    if delta is not None:
        a, b = (_metrics(row[key]['prediction']['train_se']) for key in ('K2', 'K3'))
        _paired_bound(a, b, delta, label)


def check_scores(c, w, train, spectrum):
    """Check one masked.samples case. Training deletion SE enters only the SE sum."""
    n, m = int(train.sum()), int((~train).sum())
    if (spectrum.get('n_train'), spectrum.get('n_validation'), spectrum.get('groups')) != (n, m, GROUPS):
        raise ValueError('split sizes mismatch')
    counts = dict(curves_checked=0, fit_losses_checked=0, predictions_checked=0,
                  paired_differences_checked=0, validation_se_checked=0,
                  train_deletions_recomputed=False)
    end = c.shape[1] - 1
    windows = dict(full=[1, end], drop_first=[2, end], drop_last=[1, end-1])
    try:
        if set(spectrum['windows']) != set(windows):
            raise ValueError('unexpected analysis windows')
        with np.errstate(divide='raise', invalid='raise', over='raise', under='ignore'):
            for name, (lo, hi) in windows.items():
                row = spectrum['windows'][name]
                if set(row) - {'K2', 'K3', 'K3_minus_K2', 't', 'warnings'}:
                    raise ValueError(name + ' unexpected analysis')
                if row['t'] != [lo, hi]:
                    raise ValueError(name + ' time window mismatch')
                x = c[:, lo:hi+1, [0, 0, 1], [0, 1, 1]]
                tr, va = _sample(x[train], w[train]), _sample(x[~train], w[~train])
                held = np.flatnonzero(~train)
                means = [va[0]]
                for group in np.split(held, GROUPS):
                    keep = np.setdiff1d(held, group)
                    means.append(x[keep].sum(0) / w[keep].sum())
                values, bad = {}, {}
                for k in (2, 3):
                    key = 'K' + str(k)
                    label = name + '.' + key
                    base = spectrum['windows']['full'][key] if name != 'full' else {}
                    curve, bad[k] = _curve(row[key]['train'], tr, k, label + '.train', base.get('train'))
                    other, _ = _curve(row[key]['validation'], va, k, label + '.validation',
                                      base.get('validation'))
                    counts['curves_checked'] += int(curve is not None) + int(other is not None)
                    values[k] = None
                    if curve is not None:
                        values[k] = _scores(curve, np.array(means), tr[1] * (1 + n/m))
                        counts['predictions_checked'] += 1
                    _report(row[key]['prediction'], values[k], bad[k], label, counts)
                    _summary(row[key]['warnings'], row[key], ('train', 'validation', 'prediction'), label)
                delta, scale = None, 0.
                if all(v is not None for v in values.values()):
                    delta = values[3] - values[2]
                    scale = np.maximum(abs(values[3]), abs(values[2])).max(0)
                    counts['paired_differences_checked'] += 1
                _report(row['K3_minus_K2'], delta, sorted(set(bad[2] + bad[3])),
                        name + '.K3_minus_K2', counts, scale, paired=True)
                _paired_train_errors(row, name)
                _summary(row['warnings'], row, ('K2', 'K3', 'K3_minus_K2'), name)
            _summary(spectrum['warnings'], spectrum['windows'], windows, 'spectrum')
    except (KeyError, TypeError, AttributeError, ArithmeticError, np.linalg.LinAlgError) as exc:
        raise ValueError('invalid masked scores') from exc
    counts['fit_losses_checked'] = counts['curves_checked']
    return counts

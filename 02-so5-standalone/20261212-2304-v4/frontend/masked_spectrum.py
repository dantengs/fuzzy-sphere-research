"""Fixed blind two-operator analysis. No labels, references, I/O or RNG.

C(t) = sum_j v_j v_j.T exp(-E_j (t-lo)). Positive E per time index.
The real v absorb exp(-E*lo/2). Always evaluate K=2,3 using every t>0
and two checks dropping one endpoint apiece. The independent validation
fit never informs training, prediction weights or model selection.

Independent exchangeable chains are the sampling units. Estimate the
ratio-mean covariance from chain influences and shrink halfway toward
its diagonal. Prediction uses training single-chain covariance times
(1/n_train + 1/n_validation), with original sizes for all deletions.
This fixed scoring convention is not an exact fit variance. Weighted
losses are per scalar entry (time-major 00,01,11). MSE is per component.

Split each sample in input order into 16 equal groups. Independently
delete one entire group from one split at a time, refitting from scratch.
Pair the same deletions across windows and K before computing jackknife
errors. Combine independent split variances by addition. No failed
replicate is discarded to obtain an error bar. Errors describe sampling
variation only. Weak resolution, loss > 2 and drift > 2 paired SE are
diagnostic warnings, without chi-square calibration or significance claims.
"""

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares


GROUPS = 16
EPS = np.finfo(float).eps
NUMERICAL = (ValueError, ArithmeticError, np.linalg.LinAlgError)


def _sample(c, w):
    """Mean, marginal errors and inverse Cholesky factor of correlation."""
    y = None
    try:
        y = c.sum(axis=0) / w.sum()
        if not np.isfinite(y).all():
            return None, None, None
        d = (c.reshape(len(w), -1) - w[:, None] * y.ravel()) / w.sum()
        cov = (d.T @ d) * (len(w) / (len(w) - 1))
        sigma = np.sqrt(cov.diagonal())
        if (sigma <= 32 * EPS * abs(y.ravel())).any():
            return y, None, None
        corr = cov / sigma[:, None] / sigma
        eye = np.eye(len(corr))
        L = np.linalg.cholesky((corr + eye) / 2)
        return y, sigma, solve_triangular(L, eye, lower=True)
    except NUMERICAL:
        return y, None, None


def _folds(c, w):
    groups = np.arange(len(w)) // (len(w) // GROUPS)
    return [_sample(c, w)] + [_sample(c[groups != i], w[groups != i])
                             for i in range(GROUPS)]


def _grid_start(y, k, limits):
    # Project linear least-squares residues onto positive rank-one modes.
    q = np.exp(-np.geomspace(limits[0] / (len(y) - 1), limits[1], k))
    amplitudes = np.linalg.lstsq(q ** np.arange(len(y))[:, None], y, rcond=None)[0]
    s, u = np.linalg.eigh(amplitudes[:, [[0, 1], [1, 2]]])
    v = u[:, :, -1] * np.sqrt(np.maximum(s[:, -1:], EPS ** 0.5))
    return np.r_[q, v.ravel()]


def _starts(y, k):
    yield _grid_start(y, k, (1, 1))
    # Rank-k block Hankel pencil. Use a second deterministic grid if the
    # first k directions do not form a positive decaying pencil.
    a = y[:, [[0, 1], [1, 2]]]
    h0, h1 = (a[:2] if k == 2 else
              [np.block([[a[i], a[i+1]], [a[i+1], a[i+2]]]) for i in (0, 1)])
    s, u = np.linalg.eigh(h0)
    if s[-k] > EPS ** 0.5 * abs(s[-1]):
        root = np.sqrt(s[-k:])
        b = u[:, -k:] / root
        q, r = np.linalg.eigh(b.T @ h1 @ b)
        if np.all((q > EPS) & (q < 1 - EPS)):
            v = (u[:2, -k:] * root) @ r
            yield np.r_[q, v.T.ravel()]
            return
    yield _grid_start(y, k, (0.25, 2))


def _model(x, lag, jac=False):
    """q first, then flattened real overlaps. Output time-major triples."""
    k = len(x) // 3
    q, a, b = x[:k], x[k::2], x[k+1::2]
    powers = q ** lag[:, None]
    residues = np.array([a*a, a*b, b*b])
    if not jac:
        return powers @ residues.T
    d = np.zeros((len(lag), 3, len(x)))
    d[:, :, :k] = (lag[:, None] * powers / q)[:, None, :] * residues
    d[:, 0, k::2] = 2 * a * powers
    d[:, 1, k::2] = b * powers
    d[:, 1, k+1::2] = a * powers
    d[:, 2, k+1::2] = 2 * b * powers
    return d.reshape(-1, len(x))


def _weak(jac, q, energy):
    # Local curvature including overlap nuisance parameters serves only
    # as a resolution diagnostic. Published errors come from deletions.
    norm = np.linalg.norm(jac, axis=0)
    if np.any(norm == 0):
        return True
    _, s, vt = np.linalg.svd(jac / norm, full_matrices=False)
    if s[-1] <= EPS ** 0.5 * s[0]:
        return True
    de = (vt.T[:len(q)] / s) / (norm[:len(q)] * q)[:, None]
    order = np.argsort(energy)
    return (np.any(2 * np.linalg.norm(de, axis=1) >= energy) or
            np.any(2 * np.linalg.norm(np.diff(de[order], axis=0), axis=1)
                   >= np.diff(energy[order])))


def _fit(sample, k):
    y, sigma, inv = sample
    attempts, alerts = [], []
    result = dict(converged=False, energy=None, overlap_at_lo=None, curve=None,
                  loss=None, solver=attempts, warnings=alerts)
    if y is None or len(y) <= k or inv is None:
        alerts.append('insufficient_times' if y is not None and len(y) <= k
                      else 'invalid_covariance')
        return result
    try:
        unit = np.sqrt(np.maximum(abs(y[0, ::2]), sigma[:3:2]))
        scale = np.array([unit[0]**2, unit.prod(), unit[1]**2])
        target = y / scale
        lag = np.arange(len(y))
        whiten = inv * (np.tile(scale, len(y)) / sigma)

        def residual(x):
            return whiten @ (_model(x, lag) - target).ravel()

        def jac(x):
            return whiten @ _model(x, lag, True)

        bounds = (np.r_[np.full(k, EPS), np.full(2*k, -np.inf)],
                  np.r_[np.full(k, 1-EPS), np.full(2*k, np.inf)])
        best = None
        for start in _starts(target, k):
            try:
                fit = least_squares(residual, start, jac=jac, bounds=bounds,
                                    x_scale='jac', max_nfev=180)
                attempts.append(dict(status=int(fit.status), nfev=int(fit.nfev),
                                     loss=float(2 * fit.cost / y.size),
                                     optimality=float(fit.optimality)))
                if fit.success and (best is None or fit.cost < best.cost):
                    best = fit
            except NUMERICAL:
                attempts.append(dict(status=-1, nfev=None, loss=None, optimality=None))
        if best is None:
            alerts.append('not_converged')
            return result
        if any(a['status'] <= 0 for a in attempts):
            alerts.append('partial_start_failure')
        x = best.x
        q = x[:k]
        energy = -np.log(q)
        order = np.argsort(energy)
        loss = float(2 * best.cost / y.size)
        if not np.isfinite(loss):
            raise FloatingPointError
        if loss > 2:
            alerts.append('high_fit_loss')
        boundary = np.any(np.minimum(q, 1 - q) < EPS ** 0.5)
        if boundary:
            alerts.append('boundary_mode')
        if boundary or _weak(best.jac, q, energy):
            alerts.append('weak_identification')
        result.update(converged=True, energy=energy[order],
                      overlap_at_lo=x[k:].reshape(k, 2)[order] * unit,
                      curve=_model(x, lag) * scale, loss=loss)
    except NUMERICAL:
        alerts.append('fit_numerical_failure')
    return result


def _jk(values):
    if any(v is None for v in values):
        return None
    try:
        delta = np.asarray(values) - np.mean(values, axis=0)
        return np.sqrt((GROUPS - 1) / GROUPS * (delta**2).sum(axis=0))
    except NUMERICAL:
        return None


def _subtract(x, y):
    return None if x is None or y is None else x - y


def _summarize(fits, baseline):
    f = dict(fits[0], warnings=list(fits[0]['warnings']))
    alerts = f['warnings']
    energies = [r['energy'] for r in fits]
    se = _jk(energies[1:]) if f['converged'] else None
    f.update(se=se, drift=None, drift_se=None,
             delete_warnings={str(i): r['warnings'] for i, r in enumerate(fits[1:])
                              if r['warnings']})
    if any(not r['converged'] for r in fits[1:]):
        alerts.append('delete_fit_failure')
    for code in sorted({w for codes in f['delete_warnings'].values() for w in codes}):
        alerts.append('delete_' + code)
    if f['converged'] and se is None:
        alerts.append('se_unavailable')
    if se is not None and (np.any(2 * se >= energies[0]) or np.any(se == 0)):
        alerts.append('unstable_energy')
    if baseline is not None:
        drift = [_subtract(e, b['energy']) for e, b in zip(energies, baseline)]
        err = _jk(drift[1:]) if drift[0] is not None else None
        f.update(drift=drift[0], drift_se=err)
        if err is None:
            alerts.append('paired_drift_unavailable')
        elif np.any(abs(drift[0]) > 2 * err):
            alerts.append('window_drift')
    return f


def _score(fit, sample, observed, factor):
    if not fit['converged'] or observed is None:
        return None
    try:
        _, sigma, inv = sample
        difference = fit['curve'] - observed
        z = difference.ravel() / sigma
        return np.r_[np.mean((inv @ z)**2) / factor, np.mean(z**2) / factor,
                     np.mean(difference**2, axis=0)]
    except NUMERICAL:
        return None


def _scores(fits, tr, va, ratio):
    # Central, all training deletions, then validation deletions.
    scores = [_score(fits[0], tr[0], va[0][0], ratio)]
    scores += [_score(f, s, va[0][0], ratio * (GROUPS-1)/GROUPS)
               for f, s in zip(fits[1:], tr[1:])]
    scores += [_score(fits[0], tr[0], s[0], ratio) for s in va[1:]]
    return scores


def _metrics(x):
    if x is None:
        return dict(cov=None, diag=None, mse=None)
    return dict(cov=x[0], diag=x[1], mse=x[2:])


def _report(scores, paired=False):
    alerts = []
    tr = _jk(scores[1:GROUPS+1])
    va = _jk(scores[GROUPS+1:])
    failed = dict(train=[i for i, s in enumerate(scores[1:GROUPS+1]) if s is None],
                  validation=[i for i, s in enumerate(scores[GROUPS+1:]) if s is None])
    if scores[0] is None:
        alerts.append('score_unavailable')
        tr = va = None
    elif not paired and max(scores[0][:2]) > 2:
        alerts.append('high_prediction_loss')
    if tr is None:
        alerts.append('train_delete_score_unavailable')
    if va is None:
        alerts.append('validation_delete_score_unavailable')
    se = None if tr is None or va is None else np.hypot(tr, va)
    return dict(**_metrics(scores[0]), train_se=_metrics(tr), validation_se=_metrics(va),
                se=_metrics(se), delete_failures=failed, warnings=alerts)


def _warnings(items):
    return [name + '.' + code for name, obj in items.items() for code in obj['warnings']]


def _native(x):
    if isinstance(x, dict):
        return {key: _native(value) for key, value in x.items()}
    if isinstance(x, (list, np.ndarray)):
        return [_native(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(x) if np.isfinite(x) else None
    return x


def analyze(c, w, train):
    """c[chain,t,2,2] weighted real symmetric numerators, w[chain]>0.

    train[chain] is a boolean mask. Each split must be divisible by 16.
    Return JSON-compatible dictionaries. Times inclusive. Per fit, energy
    is sorted, drift = this window - full by ordinal level, SE in same
    units. Deletion indices start at zero within each split. K3_minus_K2
    is the paired difference of predictive losses. Always inspect warnings
    before interpreting fitted levels or their jackknife errors.
    """
    c, w, train = map(np.asarray, (c, w, train))
    if (c.ndim != 4 or c.shape[2:] != (2, 2) or c.shape[1] < 2 or
            w.shape != (len(c),) or train.shape != w.shape or train.dtype != bool or
            np.iscomplexobj(c) or np.iscomplexobj(w)):
        raise ValueError('expected real c[chain,t,2,2], w[chain], bool train[chain]')
    c, w = c.astype(float, copy=False), w.astype(float, copy=False)
    if not np.all(np.isfinite(w) & (w > 0)):
        raise ValueError('chain weights must be finite and positive')
    if not np.allclose(c[:, 1:, 0, 1], c[:, 1:, 1, 0], rtol=1e-12, atol=0, equal_nan=True):
        raise ValueError('asymmetric input')
    n, m = int(train.sum()), int((~train).sum())
    if min(n, m) < GROUPS or n % GROUPS or m % GROUPS:
        raise ValueError('both splits require 16 nonempty equal groups')
    nt = c.shape[1]
    windows, base = {}, {}
    with np.errstate(divide='raise', invalid='raise', over='raise', under='ignore'):
        for name, lo, hi in [('full', 1, nt-1), ('drop_first', 2, nt-1),
                             ('drop_last', 1, nt-2)]:
            data = c[:, lo:hi+1][:, :, [0, 0, 1], [0, 1, 1]]
            tr = _folds(data[train], w[train])
            va = _folds(data[~train], w[~train])
            models, scores = {}, {}
            for k in (2, 3):
                fits = [_fit(s, k) for s in tr]
                scores[k] = _scores(fits, tr, va, 1 + n/m)
                replica = [_fit(s, k) for s in va]
                row = dict(train=_summarize(fits, base.get((k, 'train'))),
                           validation=_summarize(replica, base.get((k, 'validation'))),
                           prediction=_report(scores[k]))
                if name == 'full':
                    base[k, 'train'], base[k, 'validation'] = fits, replica
                models['K' + str(k)] = dict(row, warnings=_warnings(row))
            delta = [_subtract(x, y) for x, y in zip(scores[3], scores[2])]
            models['K3_minus_K2'] = _report(delta, paired=True)
            windows[name] = dict(models, t=[lo, hi], warnings=_warnings(models))
    return _native(dict(windows=windows, warnings=_warnings(windows),
                        n_train=n, n_validation=m, groups=GROUPS))

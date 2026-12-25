"""LQ1: real three-operator spectral fit. No RNG, archive or reference spectrum."""
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares

from .masked_spectrum import EPS, NUMERICAL, _weak

STEP = .08
I, J = np.triu_indices(3)
OFF = np.array([0, 3, 5])
WINDOWS = {"all": ((1, 3, 5, 7, 9), 16),
           "early": ((1, 3), 8), "late": ((9, 11), 16)}


def moments(x, w):
    """Chain-level ratio and influence covariance, all times except contact."""
    y = x.sum(0)/w.sum()
    h = (x[:, 1:, I, J] - w[:, None, None]*y[None, 1:, I, J]).reshape(len(x), -1)
    return y, (h.T@h)*(len(w)/(len(w)-1)/w.sum()**2)


def metric(cov, shrink):
    """Inverse lower Cholesky of regularized covariance, including scales."""
    s = np.sqrt(cov.diagonal())
    if np.any(s <= 0) or not np.isfinite(s).all():
        raise ValueError("invalid training variances")
    eye = np.eye(len(s))
    r = cov/s[:, None]/s
    lower = np.linalg.cholesky((1-shrink)*r+shrink*eye)
    return solve_triangular(lower, eye, lower=True)/s


def model(x, lag, jac=False):
    """q first, then one signed real overlap triple per state."""
    k = len(x)//4
    q = x[:k]
    v = x[k:].reshape(k, 3)
    p = q**lag[:, None]
    a = v[:, I]*v[:, J]
    if not jac:
        return p@a
    out = np.zeros((len(lag), 6, 4*k))
    out[:, :, :k] = (lag[:, None]*p/q)[:, None, :]*a.T
    for i in range(3):
        der = (I == i)*v[:, J]+(J == i)*v[:, I]
        out[:, :, k+i::3] = p[:, None, :]*der.T
    return out.reshape(-1, 4*k)


def starts(y, lag, k):
    for lower, upper in ((1., 1.), (.25, 2.)):
        q = np.exp(-np.geomspace(lower/lag[-1], upper, k))
        coeff = np.linalg.lstsq(q**lag[:, None], y, rcond=None)[0]
        mats = np.empty((k, 3, 3))
        mats[:, I, J] = mats[:, J, I] = coeff
        s, u = np.linalg.eigh(mats)
        yield np.r_[q, (u[:, :, -1]*np.sqrt(np.maximum(s[:, -1:], np.sqrt(EPS)))).ravel()]
    first = np.empty((3, 3))
    first[I, J] = first[J, I] = y[0]
    s, u = np.linalg.eigh(first)
    v = u.T[::-1][:k]*np.sqrt(np.maximum(s[::-1][:k, None], np.sqrt(EPS)))
    yield np.r_[np.exp(-np.geomspace(2/lag[-1], 2., k)), v.ravel()]


def failure(reason, attempts=()):
    return dict(energy=None, loss=None, attempts=attempts, warnings=[reason])


def fit(y, white, k):
    """Residuals in original units, scaling only the optimization coordinates."""
    attempts, alerts = [], []
    try:
        unit = np.sqrt(np.maximum(abs(y[0, OFF]), np.max(abs(y), axis=0)[OFF]*np.sqrt(EPS)))
        if not np.all(unit > 0):
            return failure("zero_column")
        scale = unit[I]*unit[J]
        target = y/scale
        lag = np.arange(len(y))
        a = white*np.tile(scale, len(y))

        def residual(x):
            return a@(model(x, lag)-target).ravel()

        def jacobian(x):
            return a@model(x, lag, True)

        bounds = (np.r_[np.full(k, EPS), np.full(3*k, -np.inf)],
                  np.r_[np.full(k, 1-EPS), np.full(3*k, np.inf)])
        best = None
        pending = [(init, 300) for init in starts(target, lag, k)]
        restart = []
        for init, budget in pending:
            try:
                opt = least_squares(residual, init, jac=jacobian, bounds=bounds,
                                    x_scale="jac", max_nfev=budget)
                attempts.append(dict(status=opt.status, budget=budget, steps=opt.nfev, loss=2*opt.cost,
                                     energy=-np.log(max(opt.x[:k]))/STEP))
                if opt.status == 0 and budget == 300:
                    restart.append((opt.x, 2700))
                if opt.success and np.isfinite(opt.cost) and (best is None or opt.cost < best.cost):
                    best = opt
            except NUMERICAL:
                attempts.append(dict(status=-1))
            if len(attempts) == 3 and best is None:
                pending.extend(restart)
        if best is None:
            return failure("no_convergence", attempts)
        if any(r["status"] <= 0 for r in attempts):
            alerts.append("partial_failure")
        q = best.x[:k]
        order = np.argsort(-q)
        if 2*best.cost/y.size > 2:
            alerts.append("high_loss")
        if np.any(np.minimum(q, 1-q) <= np.sqrt(EPS)):
            alerts.append("boundary")
        if _weak(best.jac, q, -np.log(q)) or "boundary" in alerts:
            alerts.append("weak")
        return dict(energy=-np.log(q[order])/STEP,
                    overlap=best.x[k:].reshape(k, 3)[order]*unit,
                    loss=2*best.cost, attempts=attempts, warnings=alerts)
    except NUMERICAL:
        return failure("numeric_failure", attempts)

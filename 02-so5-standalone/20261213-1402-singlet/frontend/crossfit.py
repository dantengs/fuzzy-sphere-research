"""CF1: two-way whole-chain estimation. No I/O, reference energies or channel labels."""
import numpy as np
from scipy.optimize import nnls

from . import masked_projection as v4
from . import masked_spectrum as ms

GROUPS = 16
METHODS = ("raw", "gevp", "constrained", "raw_gls", "constrained_gls")
# Each pair indexes (fold A, fold B). Zero is the full fold.
PAIRS = [(0, 0)] + [(i, 0) for i in range(1, GROUPS+1)] + [(0, i) for i in range(1, GROUPS+1)]


def _native(x):
    if isinstance(x, dict):
        return {k: _native(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [_native(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(x) if np.isfinite(x) else None
    if isinstance(x, np.integer):
        return int(x)
    return x


def _estimate(x):
    """Each input row is already the desired (possibly nonlinear) paired statistic."""
    x = np.asarray(x, float)
    if x.shape != (len(PAIRS),):
        raise ValueError("missing paired replicates")
    se = None
    if np.isfinite(x).all():
        rows = x[1:].reshape(2, GROUPS)
        se = np.sqrt((GROUPS-1)*np.var(rows - rows[:, :1], axis=1).sum())
    return dict(value=x[0], se=se, deletes=x[1:], failed_deletes=np.flatnonzero(~np.isfinite(x[1:])))


def _paired(x, raw):
    # Shape [full + deletions, A->B and B->A]. Do not treat the two scores as independent.
    y = x.mean(axis=1)
    out = _estimate(y)
    out.update(folds=x[0], fold_difference=_estimate(x[:, 0]-x[:, 1]),
               minus_baseline=_estimate(y-raw.mean(axis=1)))
    flags = []
    if out["se"] is None:
        flags.append("incomplete")
    elif out["se"] <= 32*ms.EPS*abs(y[0]):
        flags.append("unresolved_error")
    elif y[0] <= 2*out["se"]:
        flags.append("unresolved_decay")
    diff = out["fold_difference"]
    if diff["se"] is not None and abs(diff["value"]) > 2*diff["se"]:
        flags.append("fold_tension")
    out["warnings"] = flags
    return out


def _deletions(c, w):
    yield c, w
    for idx in np.split(np.arange(len(w)), GROUPS):
        yield np.delete(c, idx, axis=0), np.delete(w, idx)


def _secants(x):
    """Influence of log-ratios on symmetric subwindows, one row per chain.

    The common random denominator cancels, as does any common operator scale.
    """
    m = x.shape[1]//2
    h = np.arange(1, m+1)
    total = x.sum(0)
    if np.any(total <= 0):
        raise ValueError("nonpositive training window")
    z = x/total
    return (z[:, m-h] - z[:, m+h])/(2*h)


def _weights(x):
    d = _secants(x)
    cov = d.T @ d
    if np.any(cov.diagonal() <= 32**2 * ms.EPS**2/len(x)):
        raise ValueError("unresolved secant variance")
    cov /= cov.diagonal().max()
    L = np.linalg.cholesky(.5*(cov+np.diag(cov.diagonal())))
    # NNLS solves min b'Sb - 2 1'b. Normalization imposes the simplex constraint.
    a = nnls(L.T, np.linalg.solve(L, np.ones(len(L))))[0]
    return a/a.sum()


def _project(c, v):
    return np.einsum("i,...ij,j->...", v, c, v)


def _train(c, w, center, width):
    mean = c.sum(0)/w.sum()
    v, error = v4._fit(mean)
    raw, slow = v[0], v[-1]
    part = c[:, center:center+width+1]
    flags = [] if error is None else [error]
    risk = np.full(33, np.nan)
    constrained = np.full(2, np.nan)
    alpha = None
    if error is None:
        grid = np.linspace(0., 1., 33)
        path = raw + grid[:, None]*(slow-raw)
        metric = mean[0]
        path *= np.sqrt(metric[0, 0]/np.sum(path*(path @ metric), axis=1))[:, None]
        for i, u in enumerate(path):
            try:
                d = _secants(_project(part, u))[:, -1]
                risk[i] = d @ d
            except ValueError:
                continue
        if risk[0] > 32**2 * ms.EPS**2/len(w):
            obj = np.where(risk <= risk[0], risk/risk[0]+(1-grid)**2, np.inf)
            best = np.argmin(obj)
            alpha, constrained = grid[best], path[best]
        else:
            flags.append("invalid_raw_variance")
    vectors = np.array([raw, slow, constrained, raw, constrained])
    a = np.zeros((len(METHODS), width//2))
    a[:, -1] = 1.
    for j in (3, 4):
        try:
            a[j] = _weights(_project(part, vectors[j]))
        except (ValueError, RuntimeError, np.linalg.LinAlgError, ArithmeticError):
            flags.append(METHODS[j]+"_failed")
            a[j] = np.nan
    return dict(vectors=vectors, alpha=alpha, central_risk=risk*len(w)/(len(w)-1), warnings=flags,
                weights=a, mean=mean)


def _slopes(training, held, width):
    x = np.einsum("mi,tij,mj->mt", training["vectors"], held, training["vectors"])
    logs = np.log(np.where(x[:, 1:] > 0, x[:, 1:], np.nan))
    y = np.lib.stride_tricks.sliding_window_view(logs, width+1, axis=1)
    m = width//2
    h = np.arange(1, m+1)
    secants = (y[..., m-h] - y[..., m+h])/(2*h)
    slopes = np.einsum("mwh,mh->mw", secants, training["weights"])
    drift = (2*y[..., m]-y[..., 0]-y[..., -1])/m
    bad = ~np.isfinite(y).all(axis=-1)
    slopes[bad] = drift[bad] = np.nan
    return np.stack([slopes, drift])


def _projection(folds, nt, dt):
    width = 2*max(2, int(np.ceil(np.sqrt(nt-2)/2)))
    center = 1+(nt-2-width)//2
    plans = [[_train(c, w, center, width) for c, w in _deletions(*fold)] for fold in folds]
    values = []
    for i, j in PAIRS:
        a, b = plans[0][i], plans[1][j]
        values.append([_slopes(a, b["mean"], width), _slopes(b, a["mean"], width)])
    # [replica, direction, slope/drift, method, window]
    data = np.asarray(values)/dt
    for batch in plans:
        for plan in batch:
            del plan["mean"]

    def summarize(y):
        result = {}
        for k, method in enumerate(METHODS):
            row = _paired(y[:, :, 0, k], y[:, :, 0, 0])
            drift = _estimate(y[:, :, 1, k].mean(axis=1))
            tol = 512*ms.EPS*max(1/dt, abs(row["value"]))
            if drift["se"] is not None and abs(drift["value"]) > 2*drift["se"]+tol:
                row["warnings"].append("curvature")
            result[method] = dict(row, drift=drift)
        return result

    windows = [dict(bounds=[i+1, i+1+width], methods=summarize(data[..., i]))
               for i in range(data.shape[-1])]
    end = data[:, :, 0, :, -1] - data[:, :, 0, :, 0]
    return dict(width=width, training=plans, windows=windows, center_bounds=windows[center-1]["bounds"],
                center=windows[center-1]["methods"], uniform=summarize(data.mean(axis=-1)),
                last_minus_first={key: _estimate(end[:, :, k].mean(axis=1)) for k, key in enumerate(METHODS)})


def analyze(c, w, dt):
    """Two equally sized, preordered folds. Time 0 included. Energies in inverse physical time."""
    from .crossfit_spectrum import spectrum
    c, w = np.asarray(c), np.asarray(w)
    if (c.dtype.kind not in "iuf" or w.dtype.kind not in "iuf" or c.ndim != 4 or
            c.shape[2:] != (2, 2) or c.shape[1] < 8 or w.shape != (len(c),) or
            len(w) < 2*GROUPS or len(w) % (2*GROUPS) or not np.all(w > 0) or
            not np.isfinite(w).all() or not np.isfinite(c).all() or
            not np.array_equal(c, c.swapaxes(-1, -2)) or
            type(dt) not in (int, float) or not np.isfinite(dt) or dt <= 0):
        raise ValueError("expected finite real symmetric matrices, positive weights, equal groups and dt")
    c, w = c.astype(float, copy=False), w.astype(float, copy=False)
    folds = list(zip(np.split(c, 2), np.split(w, 2)))
    mask = np.arange(len(c)) < len(c)//2
    baseline = [v4.analyze(c, w, t) for t in (mask, ~mask)]
    with np.errstate(divide="ignore", invalid="ignore", over="raise", under="ignore"):
        projection = _projection(folds, c.shape[1], dt)
    with np.errstate(divide="raise", invalid="raise", over="raise", under="ignore"):
        fits, detail = spectrum(folds, dt)
    return _native(dict(projection=projection, spectrum=fits, fits=detail,
                        v4_per_step=baseline, dt=dt, chains=len(w), units="V0", groups=GROUPS))

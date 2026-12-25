"""Blind, two-operator, finite-time diagnostics. No reference spectrum or channel input.

Chain numerators already include the weights. In each split the independent
sampling units are 16 equal groups of whole chains in input order. Every mean
is a ratio of sums. The caller must supply independent, equilibrated chains
and a split fixed independently of the measured values.

Train on the first transfer step C(1)v = lambda C(0)v. The largest eigenvalue
defines the slow direction. Align it with e0 in the C(0) inner product and
interpolate with five fixed coefficients, renormalizing to the norm of e0.
No alternate metric, time pair or projection is tried on failure.

Scan every positive-time start. A window spans an even number of steps,
approximately sqrt(number of available steps), with at least two per half.
Measure log(C[left]/C[right])/width, late minus early half slopes, and all
interior log residuals from the endpoint line. The last of the latest three
consecutive passing training windows is locked. All three must also pass
out of sample. No second choice is made. These are screening thresholds,
not significance tests, and 'candidate' does not establish a physical gap.

Each outer training deletion repeats fitting AND locking with its own inner
jackknife. Holdout deletions keep the full training plan. Independent first
order jackknife variances add. This is an empirical SE, with no coverage
guarantee for discrete selection. Missing or widely moving locks veto the
candidate. Fixed-window rows retain all calculable diagnostics, including
those of rejected fits. The summary incorporates moving locks, comparing
to raw in the *same* window in every replicate. SE ratios are method/raw.
"""

import numpy as np
from scipy.linalg import eigh


_N = 16
_NAMES = ("raw", "mix25", "mix50", "mix75", "gevp")
_ALPHA = np.linspace(0., 1., len(_NAMES))
_SNR, _DECAY, _DRIFT, _SHAPE = 5., 2., 2., 3.
_MIN_COS = np.sqrt(.75)  # at most 30 degrees in the full training metric
_EPS = np.finfo(float).eps


def _groups(c, w):
    if len(w) < _N or len(w) % _N:
        raise ValueError("Each split must support 16 equal groups of entire chains")
    return c.reshape(_N, -1, *c.shape[1:]).sum(1), w.reshape(_N, -1).sum(1)


def _means(c, w):
    """Full ratio of sums, followed by one ratio per deletion."""
    mask = np.ones((len(w) + 1, len(w)))
    np.fill_diagonal(mask[1:], 0.)
    return np.einsum("kg,gtij->ktij", mask, c) / (mask @ w)[:, None, None, None]


def _fit(mean):
    vectors = np.full((len(_NAMES), 2), np.nan)
    vectors[0] = (1., 0.)
    scale = np.sqrt(np.diag(mean[0]))
    if not np.all(np.isfinite(scale) & (scale > 0)):
        return vectors, "invalid_metric"
    # Equilibrate before checking rank so that operator units do not affect it.
    metric, step = mean[:2] / scale[:, None] / scale[None, :]
    if not np.all(np.isfinite([metric, step])) or 1 - abs(metric[1, 0]) <= np.sqrt(_EPS):
        return vectors, "singular_metric"
    try:
        lam, basis = eigh(step, metric)
    except np.linalg.LinAlgError:
        return vectors, "failed_gevp"
    if lam[-1] <= 0 or lam[-1] - lam[0] <= np.sqrt(_EPS) * np.max(abs(lam)):
        return vectors, "unresolved_mode"
    v = basis[:, -1]
    overlap = metric[0] @ v
    if overlap < 0 or (overlap == 0 and v[1] < 0):
        v = -v
    path = (1 - _ALPHA[:, None]) * vectors[0] + _ALPHA[:, None] * v
    norms = np.sqrt(np.sum((path @ metric) * path, axis=1))
    vectors[1:] = (path[1:] / norms[1:, None]) * (scale[0] / scale)
    return vectors, None


def _curves(means, vectors):
    return np.einsum("kmi,ktij,kmj->kmt", vectors, means, vectors)


def _jk(x):
    # No dropping of failed replicates. Subtraction keeps constant inputs exact.
    return np.sqrt(len(x) - 1) * np.std(x - x[:1], axis=0)


def _errors(x, n):
    a = _jk(x[1:n + 1])
    b = _jk(x[n + 1:]) if len(x) > n + 1 else np.zeros_like(a)
    return a, b, np.hypot(a, b)


def _estimates(energy, drift, n, locks=None):
    """Axes are replicate, method, time window. Match raw before differencing."""
    raw = np.broadcast_to(energy[:, :1], energy.shape)
    if locks is not None:
        def gather(a):
            out = np.take_along_axis(a, np.maximum(locks, 0)[..., None], axis=2)
            return np.where(locks[..., None] < 0, np.nan, out)

        energy, drift, raw = map(gather, (energy, drift, raw))
    train, hold, se = _errors(energy, n)
    raw_se = _errors(raw, n)[2]
    return dict(energy=energy[0], se=se, se_train=train, se_holdout=hold,
                drift=drift[0], drift_se=_errors(drift, n)[2],
                delta_raw=energy[0] - raw[0], delta_raw_se=_errors(energy - raw, n)[2],
                se_ratio=np.where(raw_se > 0, se / raw_se, np.nan))


def _slope_checks(stats):
    e, d, ds = stats["energy"], stats["drift"], stats["drift_se"]
    tol = 512 * _EPS * np.maximum(1., abs(e))
    return dict(unresolved_decay=e <= _DECAY * stats["se"] + tol,
                drift_detected=abs(d) > _DRIFT * ds + tol,
                drift_imprecise=_DRIFT * ds >= e)


def _screen(curves, width, n):
    """Check all fixed windows, including interior times, in one pass."""
    logs = np.log(np.where(curves > 0, curves, np.nan))
    frames = np.lib.stride_tricks.sliding_window_view(logs[..., 1:], width + 1, axis=-1)
    left, mid, right = frames[..., 0], frames[..., width // 2], frames[..., -1]
    energy = (left - right) / width
    drift = ((mid - right) - (left - mid)) / (width // 2)
    stats = _estimates(energy, drift, n)
    residual = frames[..., 1:-1] - left[..., None] + energy[..., None] * np.arange(1, width)
    tol = 512 * _EPS * np.maximum(1., np.max(abs(frames[0]), axis=-1))
    z = np.where(abs(residual[0]) <= tol[..., None], 0., abs(residual[0]) / _errors(residual, n)[2])
    stats["max_shape_z"] = np.max(z, axis=-1)
    snr = curves[0] / _errors(curves, n)[2]
    stats["min_snr"] = np.min(np.lib.stride_tricks.sliding_window_view(
        snr[..., 1:], width + 1, axis=-1), axis=-1)
    fail = dict(invalid_signal=~np.all(np.isfinite(frames[0]), axis=-1),
                invalid_jackknife=~np.all(np.isfinite(frames[1:]), axis=(0, -1)),
                low_snr=stats["min_snr"] < _SNR,
                curvature=stats["max_shape_z"] > _SHAPE,
                **_slope_checks(stats))
    return stats, fail, energy, drift


def _train(c, w, width):
    means = _means(c, w)
    fits, errors = zip(*(_fit(mean) for mean in means))
    fits = np.array(fits)
    stats, fail, _, _ = _screen(_curves(means, fits), width, len(w))
    ok = ~np.logical_or.reduce(list(fail.values()))
    ends = ok[:, :-2] & ok[:, 1:-1] & ok[:, 2:]
    locks = np.full(len(_NAMES), -1, int)
    diagnostics = []
    for m, v in enumerate(fits[0]):
        reasons = []
        cosine = None
        if m and any(errors):
            reasons.extend(sorted(set(filter(None, errors))))
        elif m:
            metric = means[0, 0]
            u = fits[1:, m]
            norms = np.sqrt((v @ metric @ v) * np.sum((u @ metric) * u, axis=1))
            cosine = np.min(abs(u @ metric @ v) / norms)
            if not np.isfinite(cosine) or cosine < _MIN_COS:
                reasons.append("unstable_direction")
        passing = np.flatnonzero(ends[m])
        if not passing.size:
            reasons.append("no_train_plateau")
        if not reasons:
            locks[m] = passing[-1] + 2
        diagnostics.append(dict(vector=v.tolist() if np.isfinite(v).all() else None,
                                min_cosine=_number(cosine), window=_window(locks[m], width),
                                reasons=reasons))
    return fits, locks, diagnostics, stats, fail


def _number(x):
    return float(x) if x is not None and np.isfinite(x) else None


def _window(index, width):
    return None if index < 0 else [int(index + 1), int(index + 1 + width)]


def _row(data, m, i):
    return {key: _number(value[m, i]) for key, value in data.items()}


def _failures(fail, m, i):
    return [name for name, mask in fail.items() if mask[m, i]]


def _analyze(training, holdout, width):
    c, w = training
    fits, lock, plan, train_stats, train_fail = _train(c, w, width)
    chosen = [lock]
    for entry in plan:
        entry["deletions"] = []
    for k in range(_N):
        keep = np.arange(_N) != k
        _, sublock, subplan, _, _ = _train(c[keep], w[keep], width)
        chosen.append(sublock)
        for entry, subentry in zip(plan, subplan):
            entry["deletions"].append(subentry)
    chosen = np.array(chosen)
    for m, entry in enumerate(plan):
        if np.any(chosen[1:, m] < 0):
            entry["reasons"].append("missing_delete_lock")
        elif lock[m] >= 0 and np.ptp(chosen[:, m]) > width // 2:
            entry["reasons"].append("unstable_window")

    # Only here is holdout used. Retain the lock even when validation fails.
    test = _means(*holdout)
    curves = np.concatenate((_curves(test[:1], fits), _curves(test[1:], fits[:1])))
    stats, fail, energy, drift = _screen(curves, width, _N)
    locks = np.concatenate((chosen, np.tile(lock, (_N, 1))))
    summary = _estimates(energy, drift, _N, locks)
    methods = {}
    for m, name in enumerate(_NAMES):
        rows = []
        for i in range(energy.shape[-1]):
            tf = _failures(train_fail, m, i)
            hf = _failures(fail, m, i)
            rows.append(dict(window=_window(i, width), **_row(stats, m, i),
                             train={k: _number(train_stats[k][m, i]) for k in
                                    ("energy", "se", "drift", "drift_se", "min_snr", "max_shape_z")},
                             train_failures=tf, holdout_failures=hf,
                             status="rejected" if tf or hf else "pass"))
        reasons = plan[m]["reasons"].copy()
        i = lock[m]
        if i >= 0:
            if any(row["holdout_failures"] for row in rows[i - 2:i + 1]):
                reasons.append("holdout_failed")
            if not np.isfinite([summary[k][m, 0] for k in ("se", "drift_se")]).all():
                reasons.append("invalid_adaptive_jackknife")
            reasons.extend(_failures(_slope_checks(summary), m, 0))
        result = _row(summary, m, 0)
        if reasons:
            result["energy"] = None
        methods[name] = dict(alpha=float(_ALPHA[m]), vector=plan[m]["vector"],
                             window=plan[m]["window"], windows=rows, **result,
                             status="rejected" if reasons else "candidate", reasons=reasons)
    return dict(selection=dict(zip(_NAMES, plan)), methods=methods)


def analyze(c, w, train):
    """Return native JSON data for real symmetric c[chain,time,2,2], w>0 and bool split."""
    c, w, train = map(np.asarray, (c, w, train))
    if c.ndim != 4 or c.shape[2:] != (2, 2) or c.shape[1] < 2:
        raise ValueError("Expected chain by time by 2 by 2, including the first transfer step")
    if train.dtype != bool or train.shape != (len(c),) or w.shape != train.shape:
        raise ValueError("Expected one weight and boolean training flag per chain")
    if c.dtype.kind not in "iuf" or w.dtype.kind not in "iuf":
        raise ValueError("Real numerical inputs required")
    c, w = c.astype(float, copy=False), w.astype(float, copy=False)
    if not np.isfinite(c).all() or not np.isfinite(w).all() or not (w > 0).all():
        raise ValueError("Require finite data and positive weights")
    if not np.allclose(c[..., 0, 1], c[..., 1, 0], rtol=1e-12, atol=0.):
        raise ValueError("Expected symmetric numerators")
    width = 2 * max(2, int(np.ceil(np.sqrt(c.shape[1] - 2) / 2)))
    with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
        # For short records a single dummy NaN frame simplifies the empty scan.
        missing = max(0, width + 2 - c.shape[1])
        if missing:
            c = np.pad(c, ((0, 0), (0, missing), (0, 0), (0, 0)), constant_values=np.nan)
        result = _analyze(_groups(c[train], w[train]), _groups(c[~train], w[~train]), width)
    if missing:
        for method in result["methods"].values():
            method["windows"] = []
    result["protocol"] = dict(version=1, units="per_time_step", groups_per_split=_N,
                              train_chains=int(train.sum()), holdout_chains=int((~train).sum()),
                              metric_step=[0, 1], window_width=width, consecutive=3,
                              min_snr=_SNR, min_decay_z=_DECAY, max_drift_z=_DRIFT,
                              max_shape_z=_SHAPE, min_cosine=float(_MIN_COS),
                              max_lock_span=width // 2, zero_se_ratio=None)
    return result

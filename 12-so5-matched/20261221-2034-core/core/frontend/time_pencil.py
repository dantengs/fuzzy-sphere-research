"""CF2 time-shifted variational diagnostic on five positive-time matrices.

The shifted basis uses a stationary positive spectral representation as a
working model. Finite projector boundaries may violate this assumption.
All fits, including the rank projection, use the training fold alone.
"""
import numpy as np

from .crossfit import GROUPS, PAIRS, _deletions, _estimate, _native, _paired


EPS = np.finfo(float).eps


def _matrices(c, w, k):
    x = c.sum(axis=0) / w.sum()
    if k == 2:
        return x[:3]
    # Row and column labels in order (shift, operator), both shifts in {0, s}.
    return np.array([np.block([[a, b], [b, d]]) for a, b, d in zip(x, x[1:], x[2:])])


def _train(p, k):
    flags = []
    fit = dict(vector=None, metric_k=np.nan, mode_separation=np.nan, warnings=flags)
    diag = p[0].diagonal()
    if np.any(diag <= 0):
        flags.append("nonpositive_metric_diagonal")
        return fit
    try:
        with np.errstate(over="raise", divide="raise", invalid="raise"):
            scale = np.sqrt(diag)
            metric = p[0] / scale[:, None] / scale
            eig, basis = np.linalg.eigh((metric + metric.T)/2)
            fit.update(metric_eigenvalues=eig[::-1], metric_k=eig[-k])
            if eig[-k] <= np.sqrt(EPS)*eig[-1]:
                flags.append("insufficient_rank")
                return fit
            if eig[0] < -np.sqrt(EPS)*eig[-1]:
                flags.append("negative_discarded_metric")
            white = basis[:, -k:] / np.sqrt(eig[-k:]) / scale[:, None]
            step = white.T @ p[1] @ white
            lam, modes = np.linalg.eigh((step + step.T)/2)
            gap = lam[-1] - lam[-2]
            fit.update(transfer_eigenvalues=lam[::-1], mode_separation=gap)
            if lam[0] <= 0:
                flags.append("nonpositive_transfer_eigenvalue")
            if lam[-1] >= 1:
                flags.append("lambda_ge_one")
            if lam[-1] <= 0:
                flags.append("nonpositive_mode")
            if gap <= np.sqrt(EPS)*np.max(abs(lam)):
                flags.append("unresolved_mode")
            if lam[-1] > 0 and gap > np.sqrt(EPS)*np.max(abs(lam)):
                v = white @ modes[:, -1]
                fit["vector"] = -v if v[np.argmax(abs(v))] < 0 else v
    except (ArithmeticError, np.linalg.LinAlgError):
        flags.append("numerical_failure")
    return fit


def _held(fit, p, elapsed):
    v = fit["vector"]
    flags = list(fit["warnings"])
    x = np.full(3, np.nan)
    if v is not None:
        x = v @ p @ v
        if not np.isfinite(x).all():
            flags.append("nonfinite_projection")
        if np.any(x <= 0):
            flags.append("nonpositive_projection")
    logs = np.log(np.where((x > 0) & np.isfinite(x), x, np.nan))
    early, late = -np.diff(logs)/elapsed
    if early <= 0:
        flags.append("nonpositive_early")
    if late <= 0:
        flags.append("nonpositive_late")
    return dict(projected=x, early=early, late=late, drift=late-early, warnings=flags)


def _resolution(plans, fold):
    result = {}
    for key in ("metric_k", "mode_separation"):
        # The other fold's deletions leave this training estimate constant.
        row = _estimate([plans[pair[fold]][key] for pair in PAIRS])
        row["warnings"] = []
        if row["se"] is None:
            row["warnings"].append("incomplete_" + key)
        elif row["value"] <= 2*row["se"]:
            row["warnings"].append("weak_" + key)
        result[key] = row
    return result


def _method(folds, elapsed, k, baseline):
    data = [[_matrices(c, w, k) for c, w in _deletions(*fold)] for fold in folds]
    training = [[_train(p, k) for p in side] for side in data]
    resolution = [_resolution(side, i) for i, side in enumerate(training)]
    held = [[_held(training[0][i], data[1][j], elapsed),
             _held(training[1][j], data[0][i], elapsed)] for i, j in PAIRS]
    flags = {f for side in resolution for row in side.values() for f in row["warnings"]}
    for i, pair in enumerate(held):
        flags.update(("delete_" if i else "") + f for row in pair for f in row["warnings"])
    result = dict(training=training, resolution=resolution, held=held, warnings=sorted(flags))
    values = {}
    for key in ("early", "late", "drift"):
        x = np.array([[r[key] for r in pair] for pair in held])
        values[key] = x
        row = _paired(x, x if baseline is None else baseline[key])
        if key == "drift":
            # A signed drift has no positive-decay requirement.
            row["warnings"] = [f for f in row["warnings"] if f != "unresolved_decay"]
            if row["se"] is not None and abs(row["value"]) > 2*row["se"] + 512*EPS/elapsed:
                row["warnings"].append("drift_detected")
        row["warnings"].extend(sorted(flags))
        result[key] = row
    result["warnings"] = sorted({f for key in values for f in result[key]["warnings"]})
    return result, values


def analyze(c, w, dt):
    """Weighted real symmetric c[chain,time,2,2], weights w and time spacing dt.

    A trains B, then B trains A. The 32 deletion rows use CF1 order and
    paired errors. Energies have units of inverse physical time.
    """
    c, w = np.asarray(c), np.asarray(w)
    if (c.dtype.kind not in "iuf" or w.dtype.kind not in "iuf" or c.ndim != 4 or
            c.shape[2:] != (2, 2) or c.shape[1] < 6 or w.shape != (len(c),) or
            len(w) < 2*GROUPS or len(w) % (2*GROUPS) or not np.all(w > 0) or
            not np.isfinite(w).all() or not np.isfinite(c).all() or
            not np.array_equal(c, c.swapaxes(-1, -2)) or
            type(dt) not in (int, float) or not np.isfinite(dt) or dt <= 0):
        raise ValueError("expected finite symmetric matrices, positive weights, equal groups and dt")
    stride = (c.shape[1]-2)//4
    indices = 1 + stride*np.arange(5)
    halves = np.split(c[:, indices].astype(float, copy=False), 2)
    folds = list(zip(halves, np.split(w.astype(float, copy=False), 2)))
    two, baseline = _method(folds, stride*dt, 2, None)
    three, _ = _method(folds, stride*dt, 3, baseline)
    return _native(dict(two=two, three=three, indices=indices, stride=stride, dt=dt, units="V0",
                        chains=len(w), groups=GROUPS))

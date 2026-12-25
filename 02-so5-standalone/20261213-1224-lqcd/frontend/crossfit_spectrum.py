"""CF1 correlated fits. Estimation and full-grid scoring both use the training metric."""
import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import softmax

from . import masked_spectrum as ms
from .crossfit import PAIRS, _deletions, _paired, _estimate

BASE = "half_K2_full"


def _sample(c, w):
    """v4 ratio covariance, with an additional automatic shrinkage estimate."""
    half = ms._sample(c, w)
    y, sigma, inv = half
    if inv is None:
        return half, half, None
    d = (c.reshape(len(w), -1) - w[:, None]*y.ravel())/sigma
    z = d/np.sqrt(np.mean(d*d, axis=0))
    r = z.T @ z/len(w)
    # Influence of the standardized off-diagonal correlation, including both scales.
    sq = z*z
    influence = z[:, :, None]*z[:, None, :] - .5*r*(sq[:, :, None]+sq[:, None, :])
    # The residual c_i - w_i*y also changes when the empirical mean moves.
    # This term vanishes for constant weights, but not in general.
    b = (w @ z)/w.sum()
    u = z*b
    influence -= z[:, :, None]*b[None, None, :] + z[:, None, :]*b[None, :, None]
    influence += r*(u[:, :, None]+u[:, None, :])
    var = np.mean(influence**2, axis=0)/(len(w)-1)
    off = ~np.eye(len(r), dtype=bool)
    norm = np.sum(r[off]**2)
    shrink = float(np.clip(var[off].sum()/norm, 1/len(w), 1)) if norm else 1.
    eye = np.eye(len(r))
    L = np.linalg.cholesky((1-shrink)*r + shrink*eye)
    return half, (y, sigma, solve_triangular(L, eye, lower=True)), shrink


def _curve(fit, nt, lo):
    """Return on the common positive-time grid, extrapolating at most one step."""
    e, v = fit["energy"], fit["overlap_at_lo"]
    decay = np.exp(-np.outer(np.arange(1, nt+1)-lo, e))
    return decay @ (v[:, [0, 0, 1]]*v[:, [0, 1, 1]])


def _loss(curve, target, full):
    _, s, inv = full
    if inv is None or target is None or curve is None:
        return np.nan
    r = inv @ ((curve-target).ravel()/s)
    return r @ r


def _record(fit):
    return {k: v for k, v in fit.items() if k != "curve"}


def _train(c, w):
    # Inputs for this stage are positive-time triples, time-major 00,01,11.
    n, nt = c.shape[:2]
    models, scores, audit = {}, {}, {}
    for window, lo, hi in (("full", 1, nt), ("drop_first", 2, nt), ("drop_last", 1, nt-1)):
        section = slice(lo-1, hi)
        half, auto, shrink = _sample(c[:, section], w)
        if window == "full":
            full = half
        for prefix, sample in (("half", half), ("adaptive", auto)):
            for k in (2, 3):
                name = f"{prefix}_K{k}_{window}"
                fit = ms._fit(sample, k)
                curve = _curve(fit, nt, lo) if fit["converged"] else None
                score = _loss(curve, full[0], full) + 2*3*k
                if prefix == "adaptive":
                    scores[name] = score
                audit[name] = dict(_record(fit), bounds=[lo, hi], penalty_score=score,
                                   shrinkage=.5 if prefix == "half" else shrink)
                models[name] = (section, k, sample, curve)
    weights = {}
    if np.isfinite(list(scores.values())).all():
        weights = dict(zip(scores, softmax(-np.array(list(scores.values()))/2)))
    plan = dict(fits=audit, weights=weights, n=n)
    return plan, models, full


def _validate(trained, held):
    plan, models, full = trained
    other, _, sample = held
    count_ratio = plan["n"]/other["n"]
    values, losses, record, predictions = {}, {}, {}, {}
    for name, (section, k, (_, sigma, inv), curve) in models.items():
        target = sample[0][section] if sample[0] is not None else None
        s = sigma*np.sqrt(count_ratio) if sigma is not None else None
        fit = ms._fit((target, s, inv), k)
        record[name] = _record(fit)
        values[name] = fit["energy"][0] if fit["converged"] else np.nan
        losses[name] = _loss(curve, sample[0], full)/(sample[0].size*(1+count_ratio)) if target is not None else np.nan
        predictions[name] = curve
    weights = plan["weights"]
    values["average"] = losses["average"] = spread = np.nan
    if weights:
        # Even a zero-weight member must be evaluated. Never omit a failed refit.
        avg = sum(a*values[m] for m, a in weights.items())
        values["average"] = avg
        spread = np.sqrt(sum(a*(values[m]-avg)**2 for m, a in weights.items()))
        curve = sum(a*predictions[m] for m, a in weights.items())
        if sample[0] is not None:
            losses["average"] = _loss(curve, sample[0], full)/(sample[0].size*(1+count_ratio))
    return dict(validation=record, values=values, prediction=losses, spread=spread)


def spectrum(folds, dt):
    train = [[_train(c[:, 1:, [0, 0, 1], [0, 1, 1]], w) for c, w in _deletions(*fold)]
             for fold in folds]
    results = []
    for i, j in PAIRS:
        a, b = train[0][i], train[1][j]
        results.append([_validate(a, b), _validate(b, a)])

    def collect(key):
        return {name: np.array([[r[key][name] for r in pair] for pair in results])
                for name in results[0][0][key]}

    energy, loss = collect("values"), collect("prediction")
    summary = {}
    for name, x in energy.items():
        row = _paired(x/dt, energy[BASE]/dt)
        row["prediction"] = _estimate(loss[name].mean(axis=1))
        row["prediction_minus_baseline"] = _estimate((loss[name]-loss[BASE]).mean(axis=1))
        if name == "average":
            row["rms_spread_by_direction"] = [r["spread"]/dt for r in results[0]]
            members = [m for m in energy if m.startswith("adaptive_")]
        else:
            members = [name]
            full = "_".join(name.split("_")[:2])+"_full"
            move = _estimate((x-energy[full]).mean(axis=1)/dt)
            row["minus_full"] = move
            if move["se"] is not None and abs(move["value"]) > 2*move["se"]:
                row["warnings"].append("window_drift")
        alerts = set(row["warnings"])
        flagged, failed = [], []
        for idx, ((i, j), pair) in enumerate(zip(PAIRS, results)):
            flags = set()
            for side, index in enumerate((i, j)):
                fits = (train[side][index][0]["fits"], pair[side]["validation"])
                flags.update(f for batch in fits for m in members for f in batch[m]["warnings"])
                if any(loss[m][idx, side] > 2 for m in members):
                    flags.add("high_prediction_loss")
            if flags:
                flagged.append(idx)
                alerts.update(("delete_" if idx else "")+f for f in flags)
            if not np.isfinite(x[idx]).all() or not np.isfinite(loss[name][idx]).all():
                failed.append(idx)
        if failed:
            alerts.add("incomplete_pipeline")
        row.update(warnings=sorted(alerts), warned_rows=flagged, failed_rows=failed)
        summary[name] = row
    return summary, dict(training=[[p[0] for p in batch] for batch in train],
                         paired=results, pair_indices=PAIRS, units="per_time_step")

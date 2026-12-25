"""Dimension extension of frozen routeE/moments.py (eb23f5844058...).
Only the input shape, metric extreme indices and transfer root pair change.
The first index is V0 and is removed before fitting. n counts orbitals.
The optional deletion API does not launch or retrieve any Monte Carlo data.
"""
import numpy as np
from moments import RULES, SIDES, raw, _drift, _finish_s, _precision, _ratio


def shape(n):
    if type(n) is not int or n < 5:
        raise ValueError("need at least two non-contact pair operators")
    size = len(range(0, n, 2))
    return (12, size, size)


def _anchor(m, k):
    out = dict(reasons=[], direction=None)
    why = out["reasons"]
    if np.any(np.diag(m) <= 0):
        why.append("nonpositive_metric_diagonal")
        return out
    scale = 1 / np.sqrt(np.diag(m))
    g = m * np.outer(scale, scale)
    a = k * np.outer(scale, scale)
    try:
        spectrum = np.linalg.eigvalsh(g)
        if spectrum[0] <= 0:
            why.append("indefinite_metric")
            return out
        out["condition"] = float(spectrum[-1]/spectrum[0])
        if out["condition"] > RULES["metric_condition_max"]:
            why.append("ill_conditioned_metric")
        lower = np.linalg.cholesky(g)
        half = np.linalg.solve(lower, a)
        white = np.linalg.solve(lower, half.T).T
        vals, vecs = np.linalg.eigh((white+white.T)/2)
        out["roots"] = vals.tolist()
        lam = vals[-1]
        if vals[0] <= 0:
            why.append("nonpositive_kernel")
        if not 0 < lam < 1:
            why.append("nondecaying_leading_root")
            return out
        out["relative_separation"] = float((lam-vals[-2])/lam)
        if out["relative_separation"] < RULES["root_separation_min"]:
            why.append("unresolved_roots")
        v = scale * np.linalg.solve(lower.T, vecs[:, -1])
    except np.linalg.LinAlgError:
        why.append("gevp_solve")
        return out
    v /= np.linalg.norm(v)
    if v[np.argmax(np.abs(v))] < 0:
        v = -v
    resid = np.linalg.norm(k@v-lam*(m@v))/(np.linalg.norm(k)+lam*np.linalg.norm(m))
    if resid > RULES["residual_max"]:
        why.append("gevp_residual")
    out.update(direction=v.tolist(), residual=float(resid))
    return out


def _singlet(c):
    b = c[:, 1:, 1:]
    b = (b+b.transpose(0, 2, 1))/2
    # w_k proportional to integral_0^1 q^k dq; no energy scale supplied.
    weights = np.array(RULES["weights"], dtype=float)
    weights /= weights.sum()
    t = RULES["first"] + np.arange(len(weights))
    mats = np.array([np.einsum("i,ijk->jk", weights, b[t+d])
                     for d in range(max(RULES["shifts"].values())+1)])
    anchor = _anchor(b[0], b[1])
    why = ["anchor_"+cause for cause in anchor["reasons"]]
    windows = {key: dict(shift=d, gap=None, reasons=[], direction=anchor["direction"])
               for key, d in RULES["shifts"].items()}
    main = windows["main"]
    out = dict(windows=windows, anchor=anchor, reasons=why, mc=None, relative_drift={},
               moments=mats.tolist(), origin=b[:2].tolist(), shape_residual={}, shape_target={})
    if main["direction"] is not None:
        v = np.array(main["direction"])
        projected = v @ mats @ v
        out["projected_origin"] = (v @ b[:2] @ v).tolist()
        out["projected_main"] = projected.tolist()
        for key, w in windows.items():
            d = w["shift"]
            w["projected"] = projected[[0, d]].tolist()
            if not 0 < projected[d] < projected[0]:
                w["reasons"].append("invalid_moment_decay")
                why.append(key+"_invalid_moment_decay")
                continue
            w["gap"] = float(-np.log(projected[d]/projected[0])/(d*RULES["dt_pair"]))
    out["candidate_gap"] = main["gap"]
    _drift(out, "gap")
    if main["gap"] is not None:
        for side in SIDES:
            d = RULES["shifts"][side]
            target = projected[0]*(projected[main["shift"]]/projected[0])**(d/main["shift"])
            out["shape_target"][side] = float(target)
            out["shape_residual"][side] = float(projected[d]-target)
    return out


def _run(c, j, cs=None, js=None):
    s = _singlet(c)
    current, jr = raw._channel("J", raw._real(j, (12,), "j")[:, None], js)
    sr = None if cs is None else [_singlet(x) for x in cs]
    _finish_s(s, sr)
    if jr is not None:
        m = current["mc"]
        if m["gap_se"] is None or m["gap_se"] <= 0:
            current["reasons"].append("missing_or_zero_gap_se")
        m["relative_se"] = (None if not current["candidate_gap"] or m["gap_se"] is None
                            else m["gap_se"]/current["candidate_gap"])
        m["signal"] = {}
        if current["boxes"] is not None and m["box_se"] is not None:
            for t, x, e in zip(current["box_centers"], current["boxes"], m["box_se"]):
                m["signal"][str(t)] = dict(se=e, snr=x/e if e > 0 else None)
                if e <= 0:
                    current["reasons"].append("zero_box_se")
        else:
            current["reasons"].append("missing_box_se")
        current["accepted"] = not current["reasons"]
        current["gap"] = current["candidate_gap"] if current["accepted"] else None
    ratio = _ratio(s, current)
    rr = None if jr is None else [_ratio(a, b) for a, b in zip(sr, jr)]
    _precision(ratio, rr, "ratio")
    result = dict(S=s, J=current, ratio=ratio, protocol=RULES["version"])
    if jr is not None:
        result["deletions"] = [dict(index=i, source_row=i+1, S=a, J=b, ratio=r)
                               for i, (a, b, r) in enumerate(zip(sr, jr, rr))]
        pairs = [(a["candidate_gap"], b["candidate_gap"]) for a, b in zip(sr, jr)]
        if all(x is not None and y is not None for x, y in pairs):
            f = raw._factors(np.array(pairs)*[2, 1])
            ratio["mc"]["covariance_2S_J"] = (f.T @ f).tolist()
    return result


def extract(n, c, j):
    return _run(raw._real(c, shape(n), "c"), j)


def extract_mc(n, c, j, loo_c, loo_j):
    size = RULES["chains"]
    cs = raw._real(loo_c, (size,)+shape(n), "loo_c")
    js = raw._real(loo_j, (size, 12), "loo_j")
    return _run(raw._real(c, shape(n), "c"), j, cs, js[:, :, None])

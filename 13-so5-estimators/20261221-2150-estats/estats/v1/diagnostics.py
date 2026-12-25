"""Supplementary blind statistics for route E. Never modifies the original gates.

Rows are [full, omit chain 0, ..., omit chain 63]. The fixed-direction
linearization is separate from the nonlinear, independently refit deletions.
Only dimensionless summary values leave the sealed evidence directory.
"""
import numpy as np


CHAINS = 64
THIRDS = ("B1", "B2", "B3")
SHIFTS = {"early": 1, "main": 2, "late": 3}
FIELDS = ("S", "J", "ratio")
MEANS = ("one", "late", "two", "j")
ARRAYS = MEANS + ("conn", "disc")


# Same positive-lag window and classical split R-hat as core/frontend/analysis.py.
# Keep these small functions independent of the full frontend and its imports.
def autocorrelation(influence):
    n = len(influence)
    if n < 12 or np.all(influence == influence[0]):
        return dict(status="SHORT_OR_CONSTANT", tau_int=None, serial_ess=None)
    x = influence / np.max(abs(influence))
    x -= x.mean()
    var = np.dot(x, x) / n
    tau, reason = .5, "half_series_limit"
    for lag in range(1, n // 2):
        rho = np.dot(x[:-lag], x[lag:]) / ((n - lag) * var)
        if rho <= 0:
            reason = "first_nonpositive_lag"
            break
        tau += rho
        if lag >= 5 * tau:
            reason = "five_tau_window"
            break
    resolved = reason != "half_series_limit" and n >= 50 * tau
    return dict(status="EMPIRICAL" if resolved else "SHORT_SERIES",
                tau_int=float(tau), serial_ess=float(n / (2 * tau)), termination=reason)


def split_rhat(series):
    half = len(series[0]) // 2
    if len(series) < 2 or half < 4:
        return dict(status="INSUFFICIENT_DATA", value=None)
    x = np.stack([segment for a in series for segment in (a[:half], a[-half:])])
    if np.all(x == x[:, :1]):
        return dict(status="NO_WITHIN_CHAIN_VARIATION", value=None)
    x = x / np.max(abs(x))
    within = x.var(axis=1, ddof=1).mean()
    if within <= 0:
        return dict(status="UNRESOLVED_VARIANCE", value=None)
    between = x.mean(axis=1).var(ddof=1)
    return dict(status="EMPIRICAL", value=float(np.sqrt((half - 1) / half + between / within)))


def weights(w):
    total = w.sum()
    chains = w.sum(axis=1)
    if total <= 0 or np.any(w < 0):
        return dict(available=False, nonpositive_total=bool(total <= 0), negative=int((w < 0).sum()))
    p, q = w / total, chains / total
    return dict(available=True, measurement_kish=1 / np.sum(p**2), chain_kish=1 / np.sum(q**2),
                max_measurement_share=p.max(), max_chain_share=q.max(),
                min_deleted_denominator_over_total=(total - chains).min() / total)


def share(x):
    if x is None or not np.isfinite(x).all() or np.max(abs(x)) == 0:
        return None
    q = (x / np.max(abs(x)))**2
    return q.max() / q.sum()


def concentration(h):
    """Aggregate signed influences by chain BEFORE squaring."""
    if h is None or not np.isfinite(h).all():
        return dict(available=False), None
    times = [autocorrelation(x) for x in h]
    tau = [x["tau_int"] for x in times]
    missing = tau.count(None)
    rh = split_rhat(h)
    brief = dict(available=True, peak_measurement_h2=share(h),
                 peak_chain_h2=share(h.sum(axis=1)), missing_tau=missing,
                 median_tau=None if missing else np.median(tau),
                 max_tau=None if missing else max(tau),
                 short_chains=sum(t["status"] != "EMPIRICAL" for t in times),
                 split_rhat=rh["value"])
    return brief, dict(chains=times, rhat=rh)


def influences(trace, full, s):
    """Fixed-v derivatives, scaled by sum(w), complex subtraction with no conjugation."""
    w = trace["weight"][..., None]
    hj = w * (trace["j"] - full["j"][0]).real
    out = {f"J{i}": hj[..., i] for i in range(3, 12)}
    for center in range(5, 10):
        out[f"Jbox{center}"] = hj[..., center-2:center+3].sum(axis=-1)

    v = s["anchor"]["direction"]
    names = [f"C{i}" for i in range(12)] + [f"M{i}" for i in range(4)]
    names += ["S_" + name for name in SHIFTS]
    if v is None:
        out.update(dict.fromkeys(names))
        return out
    v = np.asarray(v)
    left, right = (full[k][0, :, 1:] @ v for k in ("late", "one"))
    dl, dr = (trace[k][..., 1:] @ v - mean for k, mean in (("late", left), ("one", right)))
    dt = (trace["two"][..., 1:, 1:] - full["two"][0, :, 1:, 1:]) @ v @ v
    hc = w * (dt - dl * right - left * dr).real
    out.update({f"C{i}": hc[..., i] for i in range(12)})
    kernel = np.array([12., 6., 4., 3.]) / 25.
    hm = [hc[..., d:d+4] @ kernel for d in range(4)]
    out.update({f"M{i}": value for i, value in enumerate(hm)})
    m = s["projected_main"]
    for name, d in SHIFTS.items():
        valid = s["windows"][name]["gap"] is not None and m[0] > 0 and m[d] > 0
        out["S_" + name] = (hm[0] / m[0] - hm[d] / m[d]) / (.08 * d) if valid else None
    return out


def quantities(row):
    """Keep finite diagnostic candidates even when a separate quality gate failed."""
    theta = {}
    for field in FIELDS:
        key = "ratio" if field == "ratio" else "gap"
        for name in SHIFTS:
            theta[field + "_" + name] = row[field]["windows"][name][key]
        for side in ("early", "late"):
            theta[field + "_drift_" + side] = row[field]["relative_drift"][side]
    for i, value in enumerate(row["S"].get("projected_main", [None] * 4)):
        theta[f"M{i}"] = value
    return theta


def jackknife(rows):
    """No replacement, filtering or partial jackknife. SE zero precludes all ratios."""
    x = np.asarray(rows, dtype=float)
    missing = int(np.count_nonzero(~np.isfinite(x)))
    out = dict(missing=missing, available=False, max_d2_share=None,
               max_shift_over_se=None, abs_bias_over_se=None)
    evidence = dict(se=None, deviation=None)
    if len(x) != CHAINS + 1 or missing:
        return out, evidence
    delta = x[1:] - x[0]
    centered = x[1:] - x[1]
    d = centered - centered.mean()
    se = np.linalg.norm(d) * np.sqrt((CHAINS - 1) / CHAINS)
    evidence.update(se=se, deviation=d, signed_bias=(CHAINS - 1) * delta.mean())
    if se > 0 and np.isfinite(se):
        out.update(available=True, max_d2_share=share(d), max_shift_over_se=np.max(abs(delta)) / se,
                   abs_bias_over_se=(CHAINS - 1) * abs(delta.mean()) / se)
    return out, evidence


def angles(vectors):
    """Principal angle of unoriented real lines in the V2,V4 Euclidean metric."""
    def valid(x):
        return x is not None and np.all(np.isfinite(x)) and np.linalg.norm(x) > 0
    v = vectors[0]
    radians = []
    for u in vectors[1:]:
        if not valid(v) or not valid(u):
            radians.append(None)
        else:
            radians.append(np.arctan2(abs(v[0]*u[1] - v[1]*u[0]), abs(np.dot(v, u))))
    ok = len(radians) == CHAINS and None not in radians
    return dict(missing=radians.count(None), max_rad=max(radians) if ok else None,
                median_rad=np.median(radians) if ok else None), radians


def extract_group(route, values, w):
    c, j = values["conn"].real, values["j"].real
    result = route.extract_mc(c[0], j[0], c[1:], j[1:])
    rows = [result] + result["deletions"]
    if [r["source_row"] for r in rows[1:]] != list(range(1, CHAINS + 1)):
        raise ValueError("unaligned_deletions")
    v = [r["S"]["anchor"]["direction"] for r in rows]
    angle, radians = angles(v)
    table = [quantities(row) for row in rows]
    theta = {key: [row[key] for row in table] for key in table[0]}
    quality = {f: dict(full_reason_count=len(result[f]["reasons"]),
                       invalid_deletions=len(result[f]["mc"]["invalid_loo"]),
                       relative_se=result[f]["mc"]["relative_se"]) for f in FIELDS}
    stats, details = {}, {}
    for key, series in theta.items():
        stats[key], details[key] = jackknife(series)
    return (dict(quality=quality, weights=weights(w), angle=angle, deletion=stats),
            dict(extraction=result, theta=theta, jackknife=details, angle_rad=radians))


def paired(first, last):
    """B3 - B1. Paired deletion SE uses all 64 same-chain differences."""
    summary, evidence = {}, {}
    for key, a in first.items():
        delta = [None if x is None or y is None else y - x for x, y in zip(a, last[key])]
        stats, detail = jackknife(delta)
        z = delta[0] / detail["se"] if stats["available"] else None
        summary[key] = dict(stats, z=z)
        evidence[key] = dict(detail, delta=delta)
    return summary, evidence

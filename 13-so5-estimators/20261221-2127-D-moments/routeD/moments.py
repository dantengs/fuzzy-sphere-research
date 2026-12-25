"""Short positive matrix moments for the connected singlet, with fixed raw J fit.

C_i is the real symmetric V2,V4 block at mirror separation 0.08*i.
For any positive spectral C_i=sum_n z_n z_n^T q_n^i, q=exp(-0.08 E),
M_d=sum_k w_k C_{1+k+d} replaces each amplitude by a positive multiple,
q * sum_k w_k q^k.  The Rayleigh quotient M_d/M_0 is a convex combination
of q_n^d.  The largest generalized root gives an upper estimate of the
lowest overlapping gap in this limit, exact for two independent poles.
Finite projection, discretization and statistical noise need separate checks.
No sign clipping, rank truncation, choice of fit, or deletion filtering.
"""
import importlib.util
from pathlib import Path

import numpy as np


# Load only the frozen raw estimator source. Never execute package __init__.
_root = Path(__file__).resolve().parents[1]
_src = _root / "p08/blind2/extract.py"
if not _src.is_file():
    _src = _root / "blind2/extract.py"  # identical local source
_spec = importlib.util.spec_from_file_location("raw_current", _src)
raw = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(raw)

RULES = {
    "version": "positive-moments-v1",
    "input": "conn.real V2,V4 late x early symmetrized, j.real M average",
    "dt_pair": 0.08, "first": 1, "weights": [12, 6, 4, 3],
    "shifts": {"early": 1, "main": 2, "late": 3},
    "metric_condition_max": 1e6, "root_separation_min": 1e-6,
    "residual_max": 1e-10, "moment_shape_tol": 0.03,
    "mc_shape_se_multiplier": 3., "signal_min": 5.,
    "max_relative_se": 0.1, "max_drift": 0.1, "drift_se_multiplier": 1.96,
    "J_protocol": raw.RULES, "chains": 64,
    "ratio": "2*S/J with aligned early/main/late and aligned whole-chain deletions",
    "stopping": "all a,b,c predictions locked before independent p03 gate; MC only on manual pass",
    "failure": "reject any invalid full or deletion solve; no alternate weights or windows",
    "retry": "infrastructure failure only, identical code in a new job directory",
    "MC_scope": "previously used 64 chains, diagnostic only, no expansion",
}
SIDES = ("early", "late")


def _pencil(m, k, d):
    out = dict(shift=d, reasons=[], gap=None, direction=None)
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
        out["condition"] = float(spectrum[1]/spectrum[0])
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
        out["relative_separation"] = float((lam-vals[0])/lam)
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
    out.update(direction=v.tolist(), residual=float(resid),
               gap=float(-np.log(lam)/(d*RULES["dt_pair"])),
               projected=[float(v @ m @ v), float(v @ k @ v)])
    return out


def _drift(out, field):
    base = out["windows"]["main"][field]
    for side in SIDES:
        val = out["windows"][side][field]
        out["relative_drift"][side] = None if val is None or not base or base <= 0 else val/base-1


def _singlet(c):
    b = c[:, 1:, 1:]
    b = (b+b.transpose(0, 2, 1))/2
    # w_k proportional to integral_0^1 q^k dq; no energy scale supplied.
    weights = np.array(RULES["weights"], dtype=float)
    weights /= weights.sum()
    t = RULES["first"] + np.arange(len(weights))
    mats = np.array([np.einsum("i,ijk->jk", weights, b[t+d])
                     for d in range(max(RULES["shifts"].values())+1)])
    windows = {key: _pencil(mats[0], mats[d], d) for key, d in RULES["shifts"].items()}
    why = [key+"_"+cause for key, win in windows.items() for cause in win["reasons"]]
    main = windows["main"]
    out = dict(windows=windows, candidate_gap=main["gap"], reasons=why, mc=None,
               relative_drift={}, moments=mats.tolist(), shape_residual={}, shape_target={})
    _drift(out, "gap")
    if main["direction"] is not None:
        v = np.array(main["direction"])
        projected = v @ mats @ v
        out["projected_main"] = projected.tolist()
        for side in SIDES:
            d = RULES["shifts"][side]
            target = projected[0]*main["roots"][-1]**(d/main["shift"])
            out["shape_target"][side] = float(target)
            out["shape_residual"][side] = float(projected[d]-target)
    return out


def _precision(out, reps, field):
    """Shared S and ratio checks. Quantities need every deletion, including failures."""
    why = out["reasons"]
    base = out["candidate_"+field]
    if base is None or base <= 0:
        why.append("missing_"+field)
    if reps is not None:
        invalid = [i for i, r in enumerate(reps) if r["reasons"]]
        mc = dict(n_chains=len(reps), invalid_loo=invalid,
                  invalid_loo_reasons={str(i): reps[i]["reasons"] for i in invalid},
                  relative_drift_se={}, drift_upper={}, relative_se=None)
        out["mc"] = mc
        if invalid:
            why.append("invalid_loo")
        vals = [r["candidate_"+field] for r in reps]
        err = None if None in vals else float(raw._se(vals))
        mc[field+"_se"] = err
        if err is not None and base is not None and base > 0:
            mc["relative_se"] = err/base
        if err is None or err <= 0 or base is None or err > RULES["max_relative_se"]*base:
            why.append(field+"_relative_se")
    for key, drift in out["relative_drift"].items():
        upper = None if drift is None else abs(drift)
        if reps is not None:
            vals = [r["relative_drift"][key] for r in reps]
            err = None if None in vals else float(raw._se(vals))
            upper = None if upper is None or err is None else upper + RULES["drift_se_multiplier"]*err
            mc["relative_drift_se"][key] = err
            mc["drift_upper"][key] = upper
        if upper is None or upper > RULES["max_drift"]:
            why.append(key+"_paired_drift")
    out["accepted"] = not why
    out[field] = base if not why else None


def _signal(out, reps):
    """Require both measured sums at every shift to clear 5 SE.

    Check using the full direction held fixed and after re-solving at each
    deletion. The latter includes the uncertainty in the fitted operator.
    """
    mc = out["mc"]
    mc.update(signal={}, shape_se={})
    mats = np.array([r["moments"] for r in reps])
    for key, w in out["windows"].items():
        if w["direction"] is None:
            continue
        v = np.array(w["direction"])
        fixed = v @ mats[:, [0, w["shift"]]] @ v
        rows = [r["windows"][key].get("projected") for r in reps]
        modes = {"fixed": fixed}
        if None not in rows:
            modes["recomputed"] = rows
        for mode, data in modes.items():
            for name, val, err in zip(("base", "shifted"), w["projected"], raw._se(data)):
                label = key+"_"+mode+"_"+name
                snr = None if err <= 0 else float(val/err)
                mc["signal"][label] = dict(se=float(err), snr=snr)
                if snr is None or snr < RULES["signal_min"]:
                    out["reasons"].append(label+"_weak_signal")


def _finish_s(out, reps):
    _precision(out, reps, "gap")
    if reps is not None:
        _signal(out, reps)
    for key, delta in out["shape_residual"].items():
        # Direct raw-moment closure. In MC allow fluctuations of the paired
        # residual. Drift, signal and SE acceptance remain independent.
        tol = RULES["moment_shape_tol"] * out["shape_target"][key]
        if reps is not None:
            rows = [r["shape_residual"].get(key) for r in reps]
            if None in rows:
                out["reasons"].append(key+"_missing_closure")
                continue
            err = float(raw._se(rows))
            out["mc"]["shape_se"][key] = err
            tol += RULES["mc_shape_se_multiplier"] * err
        if abs(delta) > tol:
            out["reasons"].append(key+"_moment_closure")
    out["accepted"] = not out["reasons"]
    out["gap"] = out["candidate_gap"] if out["accepted"] else None


def _ratio(s, j):
    windows = {}
    for key in RULES["shifts"]:
        x, y = s["windows"][key]["gap"], j["windows"][key]["gap"]
        value = None if x is None or y is None or x <= 0 or y <= 0 else 2*x/y
        windows[key] = dict(ratio=value)
    why = [name+"_rejected" for name, a in (("S", s), ("J", j)) if a["reasons"]]
    if any(w["ratio"] is None for w in windows.values()):
        why.append("invalid_window_ratio")
    out = dict(windows=windows, candidate_ratio=windows["main"]["ratio"],
               reasons=why, relative_drift={}, mc=None)
    _drift(out, "ratio")
    return out


def _run(c, j, cs=None, js=None):
    s = _singlet(raw._real(c, (12, 3, 3), "c"))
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


def extract(c, j):
    return _run(c, j)


def extract_mc(c, j, loo_c, loo_j):
    n = RULES["chains"]
    cs = raw._real(loo_c, (n, 12, 3, 3), "loo_c")
    js = raw._real(loo_j, (n, 12), "loo_j")
    return _run(c, j, cs, js[:, :, None])


def review(result):
    """Only dimensionless quality diagnostics. No gaps, roots or input values."""
    report = {"scope": RULES["MC_scope"]}
    for name in ("S", "J", "ratio"):
        x = result[name]
        mc = x["mc"]
        report[name] = dict(accepted=x["accepted"], reasons=x["reasons"],
                            n_chains=mc["n_chains"], invalid_loo=mc["invalid_loo"],
                            invalid_loo_reasons=mc["invalid_loo_reasons"],
                            relative_se=mc.get("relative_se"), drift=x["relative_drift"],
                            paired_se=mc["relative_drift_se"], upper=mc["drift_upper"],
                            snr={k: v["snr"] for k, v in mc.get("signal", {}).items()})
    report["S"]["condition"] = {k: w.get("condition") for k, w in result["S"]["windows"].items()}
    return report

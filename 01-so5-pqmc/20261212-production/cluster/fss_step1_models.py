"""Rejectable, data-only finite-size-scaling diagnostics for Step 1.

Inputs are point dictionaries, never paths.  N is particle number, L=sqrt(N),
and x=(g-gc)*(N/24)**(1/(2*nu)).  The four observables are separate diagnostics:
their evidence must not be multiplied, because their measurements are correlated.
All chi-square tests below assume independent point errors within an observable.
Synchronized bootstrap draws propagate training-fit uncertainty in predictions.
"""
from __future__ import annotations

import math
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2


OBSERVABLES = ("R_perp", "R_tilde", "Binder", "lambda_pi2")
MODELS = ("F", "F+c/N", "F+c*N^(-(1-Delta_phi))")
ALPHA = 0.01
MAX_REDUCED_CHI2 = 2.0
PROFILE_CUTOFF = float(chi2.ppf(0.95, 1))
IDENTIFICATION_POLICY = (
    "Conservative full-model gate: gc, invnu and every fitted nuisance parameter "
    "must be identified. At correction amplitude c=0, Delta_phi may be "
    "unidentified even when gc_profile.identified is true; rejection of the "
    "full model is not evidence that gc itself is unidentified."
)


def _arrays(points, observable):
    rows = []
    for p in points:
        try:
            row = [float(p["n"]), float(p["g"]), float(p[observable]),
                   float(p["errors"][observable])]
        except (KeyError, TypeError, ValueError):
            continue
        if np.isfinite(row).all() and row[0] >= 2 and row[3] > 0:
            rows.append(row)
    return np.asarray(rows, dtype=float).reshape((-1, 4))


def _design(n, g, theta, model, degree):
    x = (g-theta[0])*(n/24.0)**(theta[1]/2.0)
    design = np.polynomial.polynomial.polyvander(x, degree)
    if model != "F":
        omega = 1.0 if model == "F+c/N" else 1.0-theta[2]
        design = np.column_stack((design, (n/24.0)**(-omega)))
    return design


def _linear_fit(a, theta, model, degree):
    design = _design(a[:, 0], a[:, 1], theta, model, degree)
    aw = design/a[:, 3, None]
    coef, _, rank, singular = np.linalg.lstsq(aw, a[:, 2]/a[:, 3], rcond=1e-11)
    if rank != aw.shape[1] or singular[-1]/singular[0] < 1e-11:
        return math.inf, coef
    residual = (design@coef-a[:, 2])/a[:, 3]
    return float(residual@residual), coef


def _optimize(a, model, degree, bounds, fixed=None, initial=None):
    """Variable projection; fixed maps nuisance/profile coordinates to values."""
    fixed = fixed or {}
    free = [i for i in range(len(bounds)) if i not in fixed]
    def unpack(z):
        out = np.array([(lo+hi)/2 for lo, hi in bounds])
        out[free] = z
        for i, value in fixed.items():
            out[i] = value
        return out
    def objective(z):
        value = _linear_fit(a, unpack(z), model, degree)[0]
        return value if np.isfinite(value) else 1e100
    if not free:
        t = unpack([])
        value, coef = _linear_fit(a, t, model, degree)
        return value, t, coef
    starts = []
    if initial is not None:
        starts.append(np.asarray(initial)[free])
    # Deterministic multi-start; no held-out values or external exponent enter.
    for fraction in (0.2, 0.5, 0.8):
        starts.append(np.array([bounds[i][0]+fraction*(bounds[i][1]-bounds[i][0])
                                for i in free]))
    candidates = []
    for start in starts:
        fit = minimize(objective, start, method="L-BFGS-B",
                       bounds=[bounds[i] for i in free],
                       options={"maxiter": 180, "ftol": 1e-11})
        if fit.success and np.isfinite(fit.fun):
            candidates.append((float(fit.fun), unpack(fit.x)))
    if not candidates:
        return math.inf, unpack(starts[0]), None
    _, theta = min(candidates, key=lambda v: v[0])
    value, coef = _linear_fit(a, theta, model, degree)
    return value, theta, coef


def _profile(a, model, degree, bounds, theta, minimum, index, grid_count):
    grid = np.unique(np.r_[np.linspace(*bounds[index], grid_count), theta[index]])
    values = []
    for value in grid:
        objective, _, _ = _optimize(a, model, degree, bounds,
                                    fixed={index: value}, initial=theta)
        values.append(objective)
    values = np.asarray(values)
    delta = np.maximum(0.0, values-minimum)
    finite = np.isfinite(delta)
    optimization_consistent = bool(np.all(values >= minimum-1e-5*max(1.0, abs(minimum))))
    support = finite & (delta <= PROFILE_CUTOFF)
    flat = bool(not finite.all() or np.ptp(delta[finite]) < PROFILE_CUTOFF)
    edge = bool(support[0] or support[-1])
    # A grid does not establish confidence-interval coverage. It only provides
    # a conditional likelihood support diagnostic, with explicit resolution.
    indices = np.flatnonzero(support)
    disconnected = bool(len(indices) > 1 and np.any(np.diff(indices) != 1))
    identified = not (flat or edge or disconnected) and len(indices) > 0 and optimization_consistent
    return {"grid": grid.tolist(),
            "delta_chi2": [float(v) if np.isfinite(v) else None for v in delta],
            "cutoff": PROFILE_CUTOFF, "flat": flat, "touches_boundary": edge,
            "disconnected": disconnected, "identified": identified,
            "optimization_consistent": optimization_consistent,
            "support_bracket": [float(grid[max(0, indices[0]-1)]),
                                float(grid[min(len(grid)-1, indices[-1]+1)])]
                               if identified else None,
            "support_bracket_kind": "outer grid bracket of likelihood-threshold crossings",
            "coverage_claim": False, "grid_resolution": float(np.max(np.diff(grid)))}


def _jacobian(n, g, theta, coef, model, degree):
    design = _design(n, g, theta, model, degree)
    columns = [design]
    for index in range(len(theta)):
        step = 1e-5*max(1.0, abs(theta[index]))
        hi, lo = theta.copy(), theta.copy()
        hi[index] += step
        lo[index] -= step
        deriv = ((_design(n, g, hi, model, degree)-
                  _design(n, g, lo, model, degree))@coef)/(2*step)
        columns.append(deriv[:, None])
    return np.column_stack(columns)


def fit_model(points, observable, model="F", degree=3, profile=True,
              invnu_bounds=(0.1, 4.0), delta_bounds=(0.05, 0.95), profile_grid=19):
    """Fit one conditional ansatz. Free Delta_phi is explicitly profiled.

    Delta_phi bounds are a declared model-domain assumption (decaying correction),
    not an imported exponent or an S0 determination. Boundary/flat profiles yield
    'unidentified' and no support bracket; GOF failure yields 'rejected'.
    """
    if model not in MODELS:
        raise ValueError("unknown scaling model")
    a = _arrays(points, observable)
    nlinear = degree+1+(model != "F")
    nnonlinear = 3 if model == MODELS[2] else 2
    dof = len(a)-nlinear-nnonlinear
    result = {"observable": observable, "model": model, "degree": degree,
              "status": "rejected", "n_points": len(a), "dof": dof,
              "n_input": len(points), "n_excluded_invalid": len(points)-len(a),
              "gof_pass": False, "identifiable": False,
              "gof_policy": {"minimum_p": ALPHA, "maximum_reduced_chi2": MAX_REDUCED_CHI2},
              "identification_policy": IDENTIFICATION_POLICY,
              "reasons": [], "coverage_claim": False}
    if len(a) == 0 or dof <= 0 or len(np.unique(a[:, 0])) < 3:
        result["reasons"] = ["underdetermined: positive dof and at least three sizes required"]
        return result
    if len(set(map(tuple, a[:, :2]))) != len(a):
        result["reasons"] = ["duplicate (N,g) points require upstream pooling"]
        return result
    gmin, gmax = float(np.min(a[:, 1])), float(np.max(a[:, 1]))
    if gmin == gmax:
        result["reasons"] = ["zero coupling span"]
        return result
    bounds = [(gmin, gmax), tuple(invnu_bounds)]
    if model == MODELS[2]:
        bounds.append(tuple(delta_bounds))
    value, theta, coef = _optimize(a, model, degree, bounds)
    if coef is None or not np.isfinite(value):
        result["reasons"] = ["optimization failed or rank deficient"]
        return result
    pvalue = float(chi2.sf(value, dof))
    gof_pass = bool(pvalue >= ALPHA and value/dof <= MAX_REDUCED_CHI2)
    result.update(chi2=value, reduced_chi2=value/dof, gof_p=pvalue,
                  gof_pass=gof_pass,
                  gc=float(theta[0]), invnu=float(theta[1]),
                  coefficients=coef.tolist(), parameter_bounds=[list(b) for b in bounds],
                  sizes=sorted(set(map(int, a[:, 0]))),
                  coupling_range=[gmin, gmax], error_model="diagonal point standard errors")
    if model == MODELS[2]:
        result["Delta_phi"] = float(theta[2])
        result["Delta_phi_source"] = "free nuisance profile; declared bounds, no external exponent"
    if not gof_pass:
        result["reasons"].append("training goodness-of-fit failed")
    near_edge = any(min(t-lo, hi-t) <= 0.01*(hi-lo) for t, (lo, hi) in zip(theta, bounds))
    j = _jacobian(a[:, 0], a[:, 1], theta, coef, model, degree)/a[:, 3, None]
    singular = np.linalg.svd(j, compute_uv=False)
    full_rank = len(singular) == nlinear+nnonlinear and singular[-1] > singular[0]*1e-9
    result["local_parameter_rank_full"] = bool(full_rank)
    if not full_rank:
        result["reasons"].append("parameter Jacobian rank deficient")
    identified = bool(full_rank and not near_edge)
    if near_edge:
        result["reasons"].append("nonlinear optimum touches declared parameter boundary")
    if profile:
        result["gc_profile"] = _profile(a, model, degree, bounds, theta, value, 0, profile_grid)
        result["invnu_profile"] = _profile(a, model, degree, bounds, theta,
                                          value, 1, max(9, profile_grid//2))
        identified &= result["gc_profile"]["identified"]
        identified &= result["invnu_profile"]["identified"]
        if model == MODELS[2]:
            result["Delta_phi_profile"] = _profile(a, model, degree, bounds, theta,
                                                   value, 2, max(9, profile_grid//2))
            identified &= result["Delta_phi_profile"]["identified"]
        if not identified:
            result["reasons"].append("profile or boundary does not identify model parameters")
    else:
        result["profile_skipped"] = True
    result["identifiable"] = bool(identified and profile)
    result["status"] = ("rejected" if not gof_pass else
                        "accepted" if identified and profile else "unidentified")
    # Internal objects stripped by public aggregate entry points.
    result["_theta"] = theta
    result["_coef"] = coef
    result["_bounds"] = bounds
    if full_rank:
        _, singular, vt = np.linalg.svd(j, full_matrices=False)
        result["_covariance"] = ((vt.T/singular**2)@vt)*max(1.0, value/dof)
    else:
        result["_covariance"] = None
    return result


def _public(fit):
    return {key: value for key, value in fit.items() if not key.startswith("_")}


def _keys(points):
    return [(int(p["n"]), float(p["g"])) for p in points]


def _bootstrap_maps(points, draws):
    if draws is None:
        return None
    expected = set(_keys(points))
    if len(expected) != len(points):
        raise ValueError("duplicate point keys")
    maps = []
    for draw in draws:
        if len(draw) != len(points) or set(_keys(draw)) != expected:
            raise ValueError("each synchronized draw must contain exactly the central (N,g) keys")
        maps.append(dict(zip(_keys(draw), draw)))
    return maps


def loso_predictions(points, observable, model="F", bootstrap_draws=None,
                     degree=3, profile_grid=19, max_bootstrap=32):
    """Leave an entire size out; fit and profile only training points.

    Held-out observed values never select the training window, initial parameters,
    correction exponent, fit coefficients, or bootstrap fits. Held-out dof equals
    the number of held-out points; training parameters are not subtracted twice.
    """
    if max_bootstrap < 0:
        raise ValueError("max_bootstrap must be nonnegative")
    maps = _bootstrap_maps(points, bootstrap_draws)
    folds = []
    for held in sorted(set(int(p["n"]) for p in points)):
        train = [p for p in points if int(p["n"]) != held]
        test = [p for p in points if int(p["n"]) == held]
        fit = fit_model(train, observable, model, degree, profile_grid=profile_grid)
        fold = {"held_out_N": held, "training_sizes": sorted(set(int(p["n"]) for p in train)),
                "training_fit": _public(fit), "status": "rejected", "reasons": [],
                "held_out_gof_pass": False,
                "gof_policy": {"minimum_p": ALPHA, "maximum_reduced_chi2": MAX_REDUCED_CHI2}}
        folds.append(fold)
        a = _arrays(test, observable)
        if "_theta" not in fit or len(a) == 0:
            fold["reasons"] = ["training fit unavailable or no valid held-out points"]
            continue
        design = _design(a[:, 0], a[:, 1], fit["_theta"], model, degree)
        predicted = design@fit["_coef"]
        pred_cov = None
        uncertainty = "unavailable"
        valid_draws = []
        attempted = 0
        if maps is not None:
            # A documented deterministic cap controls cost; preserve synchronization.
            for mapping in maps[:max_bootstrap]:
                attempted += 1
                draw_train = []
                for p in train:
                    # Ineligible measured slots may be retained as placeholders.
                    # They never enter either the central or bootstrap likelihood.
                    if len(_arrays([p], observable)) == 0:
                        continue
                    q = dict(mapping[(int(p["n"]), float(p["g"]))])
                    q["errors"] = p["errors"]
                    draw_train.append(q)
                da = _arrays(draw_train, observable)
                if len(da) != len(_arrays(train, observable)):
                    continue
                val, t, c = _optimize(da, model, degree, fit["_bounds"], initial=fit["_theta"])
                if c is not None and np.isfinite(val):
                    valid_draws.append(_design(a[:, 0], a[:, 1], t, model, degree)@c)
            if len(valid_draws) >= 16 and len(valid_draws) >= 0.8*attempted:
                pred_cov = np.atleast_2d(np.cov(np.asarray(valid_draws), rowvar=False, ddof=1))
                uncertainty = "synchronized training bootstrap; full refit"
        elif fit["_covariance"] is not None:
            jtest = _jacobian(a[:, 0], a[:, 1], fit["_theta"], fit["_coef"], model, degree)
            pred_cov = jtest@fit["_covariance"]@jtest.T
            uncertainty = "local full-parameter linearization; bootstrap not supplied"
        fold.update(predictions=predicted.tolist(), couplings=a[:, 1].tolist(),
                    observed=a[:, 2].tolist(), prediction_uncertainty=uncertainty,
                    bootstrap_attempted=attempted, bootstrap_successes=len(valid_draws),
                    bootstrap_available=len(maps) if maps is not None else 0,
                    bootstrap_cap=max_bootstrap)
        if pred_cov is None or not np.isfinite(pred_cov).all():
            fold["reasons"].append("prediction uncertainty unavailable or insufficient bootstrap refits")
            continue
        covariance = np.diag(a[:, 3]**2)+pred_cov
        residual = a[:, 2]-predicted
        try:
            stat = float(residual@np.linalg.solve(covariance, residual))
        except np.linalg.LinAlgError:
            fold["reasons"].append("singular predictive covariance")
            continue
        if not np.isfinite(stat) or stat < 0:
            fold["reasons"].append("invalid predictive statistic")
            continue
        pvalue = float(chi2.sf(stat, len(a)))
        held_out_gof_pass = bool(pvalue >= ALPHA and stat/len(a) <= MAX_REDUCED_CHI2)
        fold.update(held_out_chi2=stat, held_out_dof=len(a), held_out_reduced_chi2=stat/len(a),
                    held_out_p=pvalue, held_out_gof_pass=held_out_gof_pass,
                    prediction_se=np.sqrt(np.maximum(0, np.diag(pred_cov))).tolist(),
                    predictive_covariance=covariance.tolist(),
                    predictive_p_is_approximate=True)
        if fit["status"] != "accepted":
            fold["reasons"].append("training GOF or identification gate failed")
        if not held_out_gof_pass:
            fold["reasons"].append("held-out prediction goodness-of-fit failed")
        if not fold["reasons"]:
            fold["status"] = "accepted"
    return {"status": "accepted" if folds and all(f["status"] == "accepted" for f in folds)
            else "rejected", "folds": folds,
            "note": "Predictive p-values are approximate; correlated observables are not combined."}


def analyze_models(points, bootstrap_draws=None, budget_gc=0.03, profile_grid=19,
                   max_bootstrap=32):
    """Compare three ansatze, four observables, Nmin and coupling-window sensitivity.

    The default narrow window is the central 80% of the supplied coupling range.
    Budget checks require every variant/model/observable and every LOSO fold to
    pass. No profile grid is represented as a calibrated confidence interval.
    """
    if not np.isfinite(budget_gc) or budget_gc <= 0:
        raise ValueError("budget_gc must be finite and positive")
    maps = _bootstrap_maps(points, bootstrap_draws)
    sizes = sorted(set(int(p["n"]) for p in points))
    if not points:
        return {"status": "insufficient_data", "comparisons": [], "coverage_claim": False}
    gs = [float(p["g"]) for p in points]
    lo, hi = min(gs), max(gs)
    variants = [("full", list(points))]
    if len(sizes) > 1:
        variants.append(("drop_smallest_N", [p for p in points if int(p["n"]) >= sizes[1]]))
    variants.append(("central_80pct_g", [p for p in points if lo+0.1*(hi-lo) <= float(p["g"]) <= hi-0.1*(hi-lo)]))
    comparisons = []
    for name, selected in variants:
        draws = None if maps is None else [[m[k] for k in _keys(selected)] for m in maps]
        for observable in OBSERVABLES:
            for model in MODELS:
                fit = fit_model(selected, observable, model, profile_grid=profile_grid)
                loso = loso_predictions(selected, observable, model, draws,
                                        profile_grid=profile_grid, max_bootstrap=max_bootstrap)
                comparisons.append({"variant": name, "observable": observable, "model": model,
                                    "fit": _public(fit), "loso": loso,
                                    "gof_pass": fit["gof_pass"],
                                    "identifiable": fit["identifiable"],
                                    "loso_pass": loso["status"] == "accepted",
                                    "status": "accepted" if fit["status"] == "accepted" and
                                    loso["status"] == "accepted" else "rejected"})
    accepted = [r["fit"]["gc"] for r in comparisons if r["status"] == "accepted"]
    spread = float(np.ptp(accepted)) if len(accepted) > 1 else None
    all_pass = bool(comparisons and all(r["status"] == "accepted" for r in comparisons))
    within_budget = bool(all_pass and spread is not None and spread <= budget_gc)
    gates = []
    for observable in OBSERVABLES:
        for model in MODELS:
            rows = [r for r in comparisons if r["observable"] == observable and r["model"] == model]
            good = all(r["status"] == "accepted" for r in rows)
            variant_spread = float(np.ptp([r["fit"]["gc"] for r in rows])) if good else None
            gates.append({"observable": observable, "model": model,
                          "gof_pass": all(r["gof_pass"] for r in rows),
                          "identifiable": all(r["identifiable"] for r in rows),
                          "loso_pass": all(r["loso_pass"] for r in rows),
                          "variant_gc_spread": variant_spread,
                          "variant_sensitivity_within_budget": bool(good and variant_spread <= budget_gc)})
    return {"status": "conditional_models_pass" if within_budget else "not_certified",
            "comparisons": comparisons, "gates": gates, "accepted_gc_spread": spread,
            "gc_systematic_budget": budget_gc, "all_models_and_variants_pass": all_pass,
            "model_spread_within_budget": within_budget, "coverage_claim": False,
            "identification_policy": IDENTIFICATION_POLICY,
            "limits": ["N is particle number; L=sqrt(N); invnu is fitted, never imported.",
                       "Cubic scaling functions; correction exponent is a free nuisance in declared bounds.",
                       "Profiles indicate conditional support only, not demonstrated interval coverage.",
                       "Diagonal point likelihood; cross-observable correlations forbid pooling p-values.",
                       "Model spread is a sensitivity diagnostic, not a bound on omitted corrections.",
                       "Bootstrap refits use at most the first %d synchronized draws." % max_bootstrap]}


def local_sensitivities(points, target_g=None, nearest=5, degree=2, confidence_z=1.96):
    """Fixed nearby-point, within-size weighted polynomial derivatives.

    Selection depends only on N and g. A zero lower slope bound produces no finite
    conservative delta_g, and is a failed sensitivity gate, never an infinity pass.
    """
    if nearest < degree+2 or degree < 1 or confidence_z <= 0:
        raise ValueError("need positive residual dof, degree>=1 and confidence_z>0")
    if not points:
        return {"status": "insufficient_data", "results": []}
    anchor = float(target_g) if target_g is not None else (min(float(p["g"]) for p in points)+max(float(p["g"]) for p in points))/2
    results = []
    for n in sorted(set(int(p["n"]) for p in points)):
        selected = sorted([p for p in points if int(p["n"]) == n],
                          key=lambda p: (abs(float(p["g"])-anchor), float(p["g"])))[:nearest]
        for observable in OBSERVABLES:
            a = _arrays(selected, observable)
            out = {"n": n, "observable": observable, "target_g": anchor,
                   "degree": degree, "status": "rejected", "reasons": [],
                   "gof_pass": False,
                   "gof_policy": {"minimum_p": ALPHA, "maximum_reduced_chi2": MAX_REDUCED_CHI2},
                   "selected_g": [float(p["g"]) for p in selected]}
            results.append(out)
            dof = len(a)-degree-1
            if dof <= 0 or len(set(a[:, 1])) != len(a):
                out["reasons"] = ["insufficient independent nearby coupling points"]
                continue
            if not np.min(a[:, 1]) <= anchor <= np.max(a[:, 1]):
                out["reasons"] = ["target requires extrapolation"]
                continue
            scale = float(np.max(np.abs(a[:, 1]-anchor)))
            design = np.polynomial.polynomial.polyvander((a[:, 1]-anchor)/scale, degree)
            aw = design/a[:, 3, None]
            coef, _, rank, _ = np.linalg.lstsq(aw, a[:, 2]/a[:, 3], rcond=1e-11)
            if rank != degree+1:
                out["reasons"] = ["local polynomial rank deficient"]
                continue
            residual = (design@coef-a[:, 2])/a[:, 3]
            value = float(residual@residual)
            cov = np.linalg.inv(aw.T@aw)*max(1.0, value/dof)
            derivative = float(coef[1]/scale)
            se = float(np.sqrt(cov[1, 1])/scale)
            lower = max(0.0, abs(derivative)-confidence_z*se)
            sigma_o = float(np.median(a[:, 3]))
            pvalue = float(chi2.sf(value, dof))
            gof_pass = bool(pvalue >= ALPHA and value/dof <= MAX_REDUCED_CHI2)
            out.update(derivative=derivative, derivative_se=se, absolute_derivative=abs(derivative),
                       lower_confidence_sensitivity=lower, confidence_z=confidence_z,
                       chi2=value, dof=dof, gof_p=pvalue, reduced_chi2=value/dof,
                       gof_pass=gof_pass, observable_error_reference=sigma_o,
                       delta_g=sigma_o/abs(derivative) if abs(derivative) > 0 else None,
                       delta_g_conservative=sigma_o/lower if lower > 0 else None)
            if not gof_pass:
                out["reasons"].append("local polynomial goodness-of-fit failed")
            if lower <= 0 or not np.isfinite([derivative, se, lower]).all():
                out["reasons"].append("slope not separated from zero at requested confidence")
            if not out["reasons"]:
                out["status"] = "accepted"
    return {"status": "complete", "results": results,
            "limits": "Local propagation uses median observable SE; polynomial truncation is unbounded; sizes are fitted independently."}

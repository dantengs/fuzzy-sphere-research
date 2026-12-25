"""Finite-size diagnostics for six independently tuned ordinary-O5 candidates.

Usage: python extrapolate.py RESULTS_ROOT
Reads n5..n10/fit_summary.json and atomically writes extrapolation.json.
Exit 0: all six usable candidates (including explicitly qualified diagnostics).
Exit 2: incomplete/invalid input; no numerical fits are emitted. Standard library only.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

SIZES = tuple(range(5, 11))
DIMENSIONS = ("phi", "S", "T2", "J", "stress")
OBSERVABLES = ("U1", "h1") + DIMENSIONS
ACCEPTED_STATUSES = {"complete", "bounded_search_complete"}
WINDOWS = (
    ("primary_linear_n6_10", tuple(range(6, 11)), 1),
    ("linear_n5_10", tuple(range(5, 11)), 1),
    ("linear_n7_10", tuple(range(7, 11)), 1),
    ("quadratic_n5_10", tuple(range(5, 11)), 2),
    ("quadratic_n6_10", tuple(range(6, 11)), 2),
)
LIMITATION = (
    "Unweighted deterministic finite-size fits; ranges are sensitivity diagnostics, "
    "not confidence intervals. Six sizes do not establish the correction exponent, "
    "a global coupling optimum, or a critical CFT limit."
)


def _finite(value, name):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite number")
    if not math.isfinite(value):
        raise ValueError(f"{name} must be a finite number")
    return float(value)


def _reject_constant(value):
    raise ValueError(f"nonfinite JSON literal {value}")


def _json_float(value):
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"JSON number exceeds finite float range: {value}")
    return result


def _validate(data, n):
    if not isinstance(data, dict):
        raise ValueError("summary must be an object")
    if data.get("status") not in ACCEPTED_STATUSES:
        raise ValueError(f"unaccepted status: {data.get('status')!r}")
    # If explicit identity is present, it must agree with its size directory.
    for key in ("N", "n", "Norb", "Ne"):
        if key in data and (type(data[key]) is not int or data[key] != n):
            raise ValueError(f"{key} does not match n{n}")
    if "nf" in data and data["nf"] != 6:
        raise ValueError("nf must be 6")
    selected, search = data["selected"], data["search"]
    if not isinstance(selected, dict) or not isinstance(search, dict):
        raise ValueError("selected and search must be objects")
    if not isinstance(selected.get("id"), (str, int)) or isinstance(selected["id"], bool):
        raise ValueError("selected.id must be a string or integer")
    if selected["id"] == "":
        raise ValueError("selected.id must not be empty")
    if type(search.get("converged_local")) is not bool or type(search.get("boundary")) is not bool:
        raise ValueError("search.converged_local and search.boundary must be booleans")
    if not isinstance(search.get("reason"), str) or not search["reason"].strip():
        raise ValueError("search.reason must be a nonempty string")
    obj = selected["objective"]
    q = _finite(obj["Q_protected"], "Q_protected")
    alpha = _finite(obj["alpha_protected"], "alpha_protected")
    if q < 0 or alpha <= 0:
        raise ValueError("Q_protected must be nonnegative and alpha_protected positive")
    values = {k: _finite(selected[k], k) for k in ("U1", "h1")}
    values.update({k: _finite(obj["dimensions"][k], f"dimensions.{k}") for k in DIMENSIONS})
    if any(values[k] <= 0 for k in DIMENSIONS):
        raise ValueError("all scaled dimensions must be positive")
    qualifications = []
    if not search["converged_local"]:
        qualifications.append("local_search_not_converged")
    if search["boundary"]:
        qualifications.append("boundary_candidate")
    if "budget" in search["reason"].lower():
        qualifications.append("search_budget_limited")
    return {
        "N": n, "selected_id": selected["id"], "values": values,
        "Q_protected": q, "alpha_protected": alpha,
        "search": search, "qualifications": qualifications,
    }


def polynomial_fit(sizes, ys, degree):
    """Small least squares in centered/scaled x=1/N using Householder QR.

    Return coefficients in powers of x (not the normalized fitting coordinate).
    Quadratic fits require >=5 sizes; linear fits require >=3. No normal equations.
    """
    if degree not in (1, 2):
        raise ValueError("only linear/quadratic fits are supported")
    if len(sizes) != len(ys) or len(sizes) < (5 if degree == 2 else 3):
        raise ValueError("insufficient data for configured fit")
    if len(set(sizes)) != len(sizes) or any(n <= 0 for n in sizes):
        raise ValueError("sizes must be positive and distinct")
    y = [_finite(v, "fit value") for v in ys]
    x = [1.0 / n for n in sizes]
    center = math.fsum(x) / len(x)
    scale = max(abs(v - center) for v in x)
    z = [(v - center) / scale for v in x]
    a = [[v ** j for j in range(degree + 1)] for v in z]
    b = y.copy()
    for k in range(degree + 1):
        v = [a[i][k] for i in range(k, len(a))]
        length = math.hypot(*v)
        v[0] += math.copysign(length, v[0])
        vlength = math.hypot(*v)
        if vlength <= 1e-14:
            raise ValueError("rank deficient fit")
        v = [t / vlength for t in v]
        for j in range(k, degree + 1):
            projection = 2 * math.fsum(v[i-k] * a[i][j] for i in range(k, len(a)))
            for i in range(k, len(a)):
                a[i][j] -= projection * v[i-k]
        projection = 2 * math.fsum(v[i-k] * b[i] for i in range(k, len(a)))
        for i in range(k, len(a)):
            b[i] -= projection * v[i-k]
    beta = [0.0] * (degree + 1)
    for i in range(degree, -1, -1):
        if abs(a[i][i]) <= 1e-14:
            raise ValueError("rank deficient fit")
        beta[i] = (b[i] - math.fsum(a[i][j] * beta[j] for j in range(i+1, degree+1))) / a[i][i]
    coeff = [math.fsum(beta[j] * math.comb(j, k) * (-center)**(j-k) / scale**j
                       for j in range(k, degree+1)) for k in range(degree+1)]
    fitted = [math.fsum(beta[j] * v**j for j in range(degree+1)) for v in z]
    residuals = [actual - pred for actual, pred in zip(y, fitted)]
    result = {
        "sizes": list(sizes), "degree": degree, "model": "y_inf+a/N" + ("+b/N^2" if degree == 2 else ""),
        "x": x, "values": y, "coefficients_in_powers_of_inverse_N": coeff,
        "intercept": coeff[0], "fitted_values": fitted, "residuals": residuals,
        "residual_rms": math.sqrt(math.fsum(v*v for v in residuals) / len(y)),
        "max_abs_residual": max(map(abs, residuals)),
        "weighting": "unweighted", "algorithm": "Householder_QR_centered_scaled_inverse_N",
    }
    if not all(math.isfinite(v) for v in coeff + fitted + residuals):
        raise ValueError("nonfinite fit output")
    return result


def _span(values):
    return {"min": min(values), "max": max(values), "width": max(values) - min(values)}


def _fit_with_loo(sizes, values, degree):
    fit = polynomial_fit(sizes, values, degree)
    if len(sizes) - 1 < (5 if degree == 2 else 3):
        fit["leave_one_out"] = {"status": "insufficient_sizes_after_omission", "min_required_sizes": 5 if degree == 2 else 3}
        return fit
    rows = []
    for i, n in enumerate(sizes):
        keep = [j for j in range(len(sizes)) if j != i]
        dropped = polynomial_fit([sizes[j] for j in keep], [values[j] for j in keep], degree)
        cs = dropped["coefficients_in_powers_of_inverse_N"]
        predicted = math.fsum(c / n**j for j, c in enumerate(cs))
        rows.append({"omitted_N": n, "fit_sizes": dropped["sizes"], "intercept": dropped["intercept"],
                     "held_out_prediction": predicted, "held_out_residual": values[i] - predicted})
    fit["leave_one_out"] = {
        "status": "complete", "rows": rows,
        "intercept_range": _span([r["intercept"] for r in rows]),
        "max_abs_shift_from_full_fit": max(abs(r["intercept"] - fit["intercept"]) for r in rows),
        "interpretation": "deterministic sensitivity; not a sampling confidence interval",
    }
    return fit


def analyze(results_root):
    root = Path(results_root).resolve()
    result = {
        "schema_version": 1, "status": "incomplete", "required_sizes": list(SIZES),
        "results_root": str(root), "inputs": [], "issues": [], "raw_data": [],
        "optimized_limits_certified": False, "critical_cft_accepted": False,
        "confidence_intervals_reported": False, "limitations": LIMITATION,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    usable = {}
    for n in SIZES:
        path = root / f"n{n}" / "fit_summary.json"
        receipt = {"N": n, "path": str(path)}
        result["inputs"].append(receipt)
        if not path.is_file():
            receipt["status"] = "missing"
            result["issues"].append({"N": n, "reason": "missing_fit_summary"})
            continue
        try:
            payload = path.read_bytes()
            receipt["sha256"] = hashlib.sha256(payload).hexdigest()
            raw = json.loads(payload.decode("utf-8-sig"), parse_constant=_reject_constant, parse_float=_json_float)
            receipt["summary"] = raw
            usable[n] = _validate(raw, n)
            receipt["status"] = "usable"
            result["raw_data"].append(usable[n])
        except (OSError, ValueError, TypeError, KeyError, OverflowError) as exc:
            receipt["status"] = "invalid_or_unaccepted"
            result["issues"].append({"N": n, "reason": str(exc)})
    result["usable_sizes"] = sorted(usable)
    if len(usable) != len(SIZES):
        return result
    qualifications = [{"N": n, "reasons": usable[n]["qualifications"]} for n in SIZES if usable[n]["qualifications"]]
    result["status"] = "candidate_diagnostic_only" if qualifications else "complete"
    result["candidate_qualifications"] = qualifications
    result["all_searches_converged_local_interior"] = not qualifications
    result["fit_path"] = "independently_selected_couplings_per_N"
    result["fits"] = {}
    result["sensitivity"] = {}
    try:
        for observable in OBSERVABLES:
            fits = {name: _fit_with_loo(sizes, [usable[n]["values"][observable] for n in sizes], degree)
                    for name, sizes, degree in WINDOWS}
            result["fits"][observable] = fits
            primary = fits[WINDOWS[0][0]]["intercept"]
            linear = [f["intercept"] for f in fits.values() if f["degree"] == 1]
            all_intercepts = [f["intercept"] for f in fits.values()]
            result["sensitivity"][observable] = {
                "primary_intercept": primary,
                "linear_window_intercept_range": _span(linear),
                "all_window_and_form_intercept_range": _span(all_intercepts),
                "max_abs_linear_window_drift": max(abs(v-primary) for v in linear),
                "max_abs_window_and_form_drift": max(abs(v-primary) for v in all_intercepts),
                "primary_leave_one_out": fits[WINDOWS[0][0]]["leave_one_out"],
                "pointwise_numerical_or_coupling_uncertainty_propagated": False,
                "uncertainty_note": "Selected points only. No numerical error or alternate coupling-candidate envelope is inferred from optimizer convergence flags.",
            }
    except (ValueError, OverflowError, ZeroDivisionError) as exc:
        result["status"] = "incomplete"
        result["issues"].append({"reason": f"fit_failure: {exc}"})
        result.pop("fits", None)
        result.pop("sensitivity", None)
    return result


def write_result(results_root):
    result = analyze(results_root)
    path = Path(results_root) / "extrapolation.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temp.replace(path)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results_root", type=Path)
    args = parser.parse_args(argv)
    result = write_result(args.results_root)
    print(json.dumps({"status": result["status"], "usable_sizes": result["usable_sizes"],
                      "output": str((args.results_root / "extrapolation.json").resolve())}))
    return 2 if result["status"] == "incomplete" else 0


if __name__ == "__main__":
    sys.exit(main())

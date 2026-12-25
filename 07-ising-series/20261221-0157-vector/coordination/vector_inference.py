"""vector_inference.py: prospective, sealed arithmetic under VECTOR_STAT.md.

evaluate(stage, inputs, previous, eligible) returns a JSON-compatible record.
The caller verifies primary inputs, scalar locks, support, diagnostics,
reference consistency, authorization and prefix provenance. Preserve their
individual blockers externally. eligible must be an actual bool.

passed covers stage screens only. final contains separate qualifications.
A scalar assessment here is conditional arithmetic and cannot replace the
original locked scalar verdict. No result grants execution authority.

Malformed primary interfaces raise ValueError. The orchestrator must record
such exceptions as comparison failures. Undefined derived quantities produce
explicit blockers and null fields without discarding independent evidence.
"""

import math
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product


STAGES = ("pilot", "warm", "middle", "long", "fine")
SETTINGS = {
    "pilot": (0.5, 0.025, 64),
    "warm": (0.5, 0.025, 128),
    "middle": (1.0, 0.025, 128),
    "long": (2.0, 0.025, 128),
    "fine": (2.0, 0.0125, 128),
}
OBS = ("G", "S", "V", "A", "B", "R")
SOURCES = ("G", "S", "V")
FIELDS = ("mc", "finite_ed", "asymptotic_ed")
ERRORS = (ArithmeticError, ValueError)
MISSING = "INSUFFICIENT_EVIDENCE"


def _require(condition, reason):
    if not condition:
        raise ValueError(reason)


def _number(x):
    _require(type(x) in (float, int), "EXPECTED_REAL_NUMBER")
    x = float(x)
    _require(math.isfinite(x), "NONFINITE_NUMBER")
    return x


def _float(x):
    y = _number(float(x))
    _require(y != 0 or x == 0, "ARITHMETIC_UNDERFLOW")
    return y


def _clean(x):
    if isinstance(x, dict):
        return {k: _clean(v) for k, v in x.items()}
    if isinstance(x, (tuple, list)):
        return [_clean(v) for v in x]
    if isinstance(x, float):
        return _number(x)
    return x


def _primary(inputs):
    _require(isinstance(inputs, dict) and set(inputs) == set("GSAV"),
             "INVALID_PRIMARY_KEYS")
    result = {}
    for name in ("G", "S", "A", "V"):
        item = inputs[name]
        _require(isinstance(item, dict) and set(item) == set(FIELDS),
                 name + "_INVALID_PRIMARY_FIELDS")
        result[name] = {}
        for field in FIELDS:
            key = "se" if field == "mc" else "uncertainty"
            pair = item[field]
            _require(isinstance(pair, dict) and set(pair) == {"value", key},
                     name + "_INVALID_" + field)
            value, error = _number(pair["value"]), _number(pair[key])
            _require(error > 0 if field == "mc" else error >= 0,
                     name + "_INVALID_" + key)
            result[name][field] = {"value": value, key: error}
    return result


def _screen(delta, se, allowance=0.0):
    delta, se, allowance = map(_number, (delta, se, allowance))
    _require(se >= 0 and allowance >= 0, "NEGATIVE_UNCERTAINTY")
    limit = _number(4 * se + allowance)
    return dict(delta=delta, se=se, allowance=allowance, limit=limit,
                passed=abs(delta) <= limit)


def _vector_gap(data, field):
    v, g = data["V"][field], data["G"][field]
    value = _number(v["value"] - g["value"])
    if field == "mc":
        return dict(value=value, se=_number(math.hypot(v["se"], g["se"])))
    return dict(value=value,
                uncertainty=_number(v["uncertainty"] + g["uncertainty"]))


def _fieller(a, b, sg, ss, sv):
    # Exact coefficients for the supplied binary64 values.
    # Solve c*r^2 - 2*h*r + k <= 0 with cancellation-safe roots.
    a, b, sg, ss, sv = map(Fraction, (a, b, sg, ss, sv))
    c = a*a - 16*(ss*ss + sg*sg)
    h = a*b - 16*sg*sg
    k = b*b - 16*(sv*sv + sg*sg)
    disc = h*h - c*k
    _require(c > 0, "FIELLER_UNBOUNDED")
    _require(disc >= 0, "FIELLER_EMPTY")
    with localcontext() as ctx:
        ctx.prec = 80

        def dec(x):
            return Decimal(x.numerator) / Decimal(x.denominator)

        root = dec(disc).sqrt()
        if not disc:
            lo = hi = _float(h / c)
        else:
            q = dec(h) + (root if h >= 0 else -root)
            _require(q != 0, "FIELLER_INVALID_ROOT")
            lo, hi = sorted((_float(q / dec(c)), _float(dec(k) / q)))
            _require(lo < hi, "FIELLER_ENDPOINT_PRECISION_LOSS")
    _require(lo <= _float(b / a) <= hi, "FIELLER_INVALID_ENDPOINTS")
    return dict(lower=lo, upper=hi, bounded=True, multiplier=4)


def _mc_ratio(data, diag):
    a, b = data["A"]["mc"], data["B"]["mc"]
    x, y = a["value"], b["value"]
    limit = _number(4 * a["se"])
    diag.update(denominator=x, separation_limit=limit,
                separated=abs(x) > limit, fieller=None)
    _require(abs(x) > limit, "MC_DENOMINATOR_NOT_SEPARATED")
    sg, ss, sv = (data[k]["mc"]["se"] for k in SOURCES)
    diag["fieller"] = _fieller(x, y, sg, ss, sv)
    r = _float(Fraction(y) / Fraction(x))
    se = _number(math.hypot(sv, r*ss, (r-1)*sg) / abs(x))
    _require(se > 0, "INVALID_RATIO_SE")
    return dict(value=r, se=se)


def _ed_ratio(data, field, diag):
    a, b = data["A"][field], data["B"][field]
    x, u = a["value"], a["uncertainty"]
    diag.update(denominator=x, separation_limit=u, separated=abs(x) > u,
                lower=None, upper=None)
    _require(abs(x) > u, "ED_DENOMINATOR_NOT_SEPARATED")
    center = Fraction(b["value"]) / Fraction(x)
    bounds = []
    for name in SOURCES:
        item = data[name][field]
        value = Fraction(item["value"])
        error = Fraction(item["uncertainty"])
        bounds.append((value-error, value+error))
    corners = []
    for g, s, v in product(*bounds):
        denominator = s-g
        _require((denominator > 0 and x > 0) or
                 (denominator < 0 and x < 0),
                 "ED_DENOMINATOR_INTERVAL_CROSSES_ZERO")
        corners.append((v-g) / denominator)
    lo, hi = min(corners), max(corners)
    diag.update(lower=_float(lo), upper=_float(hi))
    return dict(value=_float(center),
                uncertainty=_float(max(abs(lo-center), abs(hi-center))))


def _covariance(data, ratio_errors):
    # Jacobian columns follow G,S,V. Use the locked A value and SE in
    # physical screens. Covariances follow the three independent sources.
    gradients = {
        "G": (1, 0, 0), "S": (0, 1, 0), "V": (0, 0, 1),
        "A": (-1, 1, 0), "B": (-1, 0, 1),
    }
    if data["R"]["mc"] is not None:
        a = Fraction(data["A"]["mc"]["value"])
        r = Fraction(data["R"]["mc"]["value"])
        gradients["R"] = ((r-1)/a, -r/a, 1/a)
    variances = [Fraction(data[k]["mc"]["se"])**2 for k in SOURCES]
    result = {}
    for i in OBS:
        result[i] = {}
        for j in OBS:
            value = None
            if i in gradients and j in gradients:
                try:
                    value = _float(sum(
                        x*y*v for x, y, v in
                        zip(gradients[i], gradients[j], variances)))
                except ERRORS as exc:
                    if "R" not in (i, j):
                        raise
                    ratio_errors.append(
                        "INVALID_RATIO_COVARIANCE_" + i + j + ": " + str(exc))
            result[i][j] = value
    return result


def _difference_covariance(current, old, ratio_errors):
    result = {}
    for i in OBS:
        result[i] = {}
        for j in OBS:
            x, y = current[i][j], old[i][j]
            value = None
            if x is not None and y is not None:
                try:
                    value = _number(x+y)
                except ERRORS as exc:
                    if "R" not in (i, j):
                        raise
                    ratio_errors.append(
                        "INVALID_RATIO_DIFFERENCE_COVARIANCE_" +
                        i + j + ": " + str(exc))
            result[i][j] = value
    return result


def _row(stage, name, item, previous, reasons):
    beta, dt, discard = SETTINGS[stage]
    row = dict(stage=stage, observable=name, beta=beta, dt=dt,
               discard=discard, keep=512, finite_comparison=None,
               asymptotic_comparison=None, projection=None,
               stage_difference=None, errors=list(reasons))
    row.update(item)
    m, f, a = (item[k] for k in FIELDS)
    errors = row["errors"]

    if f is not None and a is not None:
        try:
            p = _number(f["value"] - a["value"])
            up = _number(f["uncertainty"] + a["uncertainty"])
            row["projection"] = dict(delta=p, uncertainty=up,
                                     allowance=_number(abs(p)+up))
        except ERRORS as exc:
            errors.append("INVALID_PROJECTION: " + str(exc))

    if m is not None and f is not None:
        try:
            test = _screen(m["value"]-f["value"], m["se"], f["uncertainty"])
            row["finite_comparison"] = test
            if not test["passed"]:
                errors.append("FINITE_COMPATIBILITY_FAILED")
        except ERRORS as exc:
            errors.append("INVALID_FINITE_COMPARISON: " + str(exc))

    if m is not None and a is not None:
        try:
            row["asymptotic_comparison"] = dict(
                delta=_number(m["value"]-a["value"]), mc_se=m["se"],
                ed_uncertainty=a["uncertainty"])
        except ERRORS as exc:
            errors.append("INVALID_ASYMPTOTIC_COMPARISON: " + str(exc))

    if stage != "pilot":
        old = None if previous is None else previous["rows"][name]["mc"]
        if m is None or old is None:
            errors.append("UNDEFINED_PRECEDING_STAGE_DIFFERENCE")
        else:
            try:
                delta = _number(m["value"]-old["value"])
                se = _number(math.hypot(m["se"], old["se"]))
                change = dict(previous=previous["stage"], delta=delta, se=se)
                if stage in ("warm", "fine"):
                    change.update(_screen(delta, se))
                    if not change["passed"]:
                        errors.append("WARM_COMPATIBILITY_FAILED" if stage == "warm"
                                      else "STEP_COMPATIBILITY_FAILED")
                if stage == "fine":
                    change["sensitivity"] = _number(abs(delta)+4*se)
                row["stage_difference"] = change
            except ERRORS as exc:
                errors.append("INVALID_STAGE_DIFFERENCE: " + str(exc))

    row["passed"] = not errors
    return row


def _observable(row):
    m, a, p, d = (row[k] for k in
                  ("mc", "asymptotic_ed", "projection", "stage_difference"))
    item = dict(projection_passed=None, projection_limit=None,
                projected_agreement=None, step_sensitivity=None,
                finite_compatible=None, step_compatible=None, errors=[])
    if row["finite_comparison"] is not None:
        item["finite_compatible"] = row["finite_comparison"]["passed"]
    if d is not None:
        item["step_sensitivity"] = d.get("sensitivity")
        item["step_compatible"] = d.get("passed")
    if m is None or a is None or p is None:
        item["errors"].append(MISSING)
        return item
    try:
        limit = _number(m["se"] + p["uncertainty"])
        item["projection_limit"] = limit
        item["projection_passed"] = abs(p["delta"]) <= limit
        item["projected_agreement"] = _screen(
            m["value"]-a["value"], m["se"],
            a["uncertainty"]+p["allowance"])
    except ERRORS as exc:
        item["errors"].append("INVALID_FINAL_ARITHMETIC: " + str(exc))
    return item


def _qualification(names, rows, obs, eligible):
    blockers = []
    if not eligible:
        blockers.append("INELIGIBLE_OR_INCOMPLETE_PREFIX")
    for name in names:
        row, item = rows[name], obs[name]
        if not row["passed"]:
            blockers.append(name + ": STAGE_FAILED_OR_INCOMPLETE")
        if item["errors"]:
            blockers.extend(name + ": " + e for e in item["errors"])
        if item["projection_passed"] is False:
            blockers.append(name + ": INSUFFICIENT_PROJECTION")
        test = item["projected_agreement"]
        if test is not None and not test["passed"]:
            blockers.append(name + ": PROJECTED_AGREEMENT_FAILED")
    return blockers


def _positive(lower, valid):
    if not valid or lower is None:
        return MISSING
    return "POSITIVE" if lower > 0 else "UNRESOLVED_NONZERO_GAP"


def _gap(name, rows, obs, eligible):
    names = ("G", "S", "A") if name == "A" else ("G", "V", "B")
    row = rows[name]
    m, a, p = (row[k] for k in ("mc", "asymptotic_ed", "projection"))
    blockers = _qualification(names, rows, obs, eligible)
    out = dict(required=list(names), finite_setting_lower=None, ed_lower=None,
               projected_lower=None, projected_components=None,
               projection_adequate=None, blockers=blockers,
               scalar_verdict_external=(name == "A"))
    checks = [obs[k]["projection_passed"] for k in names]
    if None not in checks:
        out["projection_adequate"] = all(checks)

    try:
        if m is not None:
            out["finite_setting_lower"] = _number(m["value"]-4*m["se"])
        if a is not None:
            out["ed_lower"] = _number(a["value"]-a["uncertainty"])
        if m is not None and p is not None:
            out["projected_components"] = dict(
                gap=m["value"], four_se=_number(4*m["se"]),
                projection=p["allowance"], discretization=0.0)
            out["projected_lower"] = _number(
                out["finite_setting_lower"]-p["allowance"])
    except ERRORS as exc:
        blockers.append("INVALID_GAP_ARITHMETIC: " + str(exc))

    out["finite_setting_status"] = _positive(out["finite_setting_lower"], eligible)
    out["ed_status"] = _positive(out["ed_lower"], eligible)
    lower = out["projected_lower"]
    if out["ed_status"] != "POSITIVE":
        blockers.append("ED_POSITIVITY_NOT_ESTABLISHED")
    if lower is None:
        blockers.append(MISSING)
    elif lower <= 0:
        blockers.append("UNRESOLVED_NONZERO_GAP")

    if not eligible or lower is None or out["projection_adequate"] is None:
        status = MISSING
    elif any(not rows[k]["passed"] for k in names):
        status = "STAGE_FAILED_OR_INCOMPLETE"
    elif not out["projection_adequate"]:
        status = "INSUFFICIENT_PROJECTION"
    elif out["ed_status"] != "POSITIVE":
        status = "ED_POSITIVITY_NOT_ESTABLISHED"
    elif lower <= 0:
        status = "UNRESOLVED_NONZERO_GAP"
    elif blockers:
        status = ("PROJECTED_AGREEMENT_FAILED"
                  if any("PROJECTED_AGREEMENT_FAILED" in e for e in blockers)
                  else MISSING)
    else:
        status = "RESOLVED_POSITIVE_MC_GAP"
    out["projected_status"] = status
    return out


def _final(rows, ratio, eligible, passed):
    obs = {k: _observable(rows[k]) for k in OBS}
    gaps = {k: _gap(k, rows, obs, eligible) for k in ("A", "B")}
    for k in SOURCES:
        blockers = _qualification((k,), rows, obs, eligible)
        obs[k]["blockers"] = blockers
        obs[k]["projected_compatible"] = not blockers

    blockers = _qualification(("R",), rows, obs, eligible)
    if not passed:
        blockers.append("STAGE_FAILED_OR_INCOMPLETE")
    if ratio["status"] != "STABLE":
        blockers.append("UNRESOLVED_RATIO")
    for k in ("A", "B"):
        if gaps[k]["projected_status"] != "RESOLVED_POSITIVE_MC_GAP":
            blockers.append(k + ": " + gaps[k]["projected_status"])
    lower = gaps["A"]["projected_lower"]
    if lower is None or lower <= 0:
        blockers.append("PROJECTED_DENOMINATOR_NOT_POSITIVE")

    if not eligible:
        status = MISSING
    elif ratio["status"] != "STABLE":
        status = "UNRESOLVED_RATIO"
    elif not passed:
        status = "STAGE_FAILED_OR_INCOMPLETE"
    elif obs["R"]["projection_passed"] is False:
        status = "INSUFFICIENT_PROJECTION"
    elif blockers:
        status = "UNRESOLVED_RATIO"
    else:
        status = "RESOLVED_POSITIVE_MC_RATIO"

    r = rows["R"]
    return dict(
        stage_passed=passed, eligible=eligible, discretization_allowance=0.0,
        observables=obs, gaps=gaps, scalar_verdict_external=True,
        ratio=dict(projected_status=status, blockers=blockers,
                   projected_denominator_lower=lower,
                   mc=r["mc"], finite_ed=r["finite_ed"],
                   asymptotic_ed=r["asymptotic_ed"],
                   fieller=ratio["mc"].get("fieller"),
                   projection=r["projection"],
                   projection_adequate=obs["R"]["projection_passed"],
                   projected_agreement=obs["R"]["projected_agreement"]))


def evaluate(stage, inputs, previous, eligible):
    """Evaluate one authorized prefix member without mutating its inputs.

    Supply the immediately preceding returned record, or None for pilot.
    A missing, failed or mismatched prefix prevents qualification. The
    caller retains external reasons for ineligibility and the immutable
    scalar verdict. A valid fine assessment remains separate from passed.
    """
    _require(stage in STAGES, "UNKNOWN_STAGE")
    _require(type(eligible) is bool, "INVALID_ELIGIBILITY")
    data = _primary(inputs)
    errors = []
    prefix_ok = True
    index = STAGES.index(stage)
    if index == 0:
        if previous is not None:
            errors.append("UNEXPECTED_PILOT_PREDECESSOR")
            prefix_ok = False
        previous = None
    elif not isinstance(previous, dict) or previous.get("stage") != STAGES[index-1]:
        errors.append("MISSING_OR_MISMATCHED_PREDECESSOR")
        prefix_ok = False
        previous = None
    elif previous.get("passed") is not True:
        errors.append("PRECEDING_STAGE_NOT_PASSED")
        prefix_ok = False

    if not eligible:
        errors.append("INELIGIBLE_INPUTS_DIAGNOSTICS_OR_PREFIX")
    qualified = eligible and prefix_ok
    reasons = {k: [] for k in OBS}
    data["B"] = {}
    data["R"] = {}
    ratio = {}

    for field in FIELDS:
        try:
            data["B"][field] = _vector_gap(data, field)
        except ERRORS as exc:
            data["B"][field] = None
            reasons["B"].append(field + ": INVALID_VECTOR_GAP: " + str(exc))

        diag = dict(valid=False, reason=None)
        ratio[field] = diag
        try:
            _require(data["B"][field] is not None, "MISSING_VECTOR_GAP")
            data["R"][field] = (_mc_ratio(data, diag) if field == "mc"
                                else _ed_ratio(data, field, diag))
            diag["valid"] = True
        except ERRORS as exc:
            data["R"][field] = None
            diag["reason"] = str(exc)
            reasons["R"].append(field + ": UNRESOLVED_RATIO: " + str(exc))

    ratio["status"] = ("STABLE" if all(ratio[k]["valid"] for k in FIELDS)
                       else "UNRESOLVED_RATIO")
    covariance = difference_covariance = None
    ratio_covariance_errors = []
    try:
        covariance = _covariance(data, ratio_covariance_errors)
        if previous is not None:
            old = previous.get("covariance")
            _require(isinstance(old, dict), "MISSING_PRECEDING_COVARIANCE")
            difference_covariance = _difference_covariance(
                covariance, old, ratio_covariance_errors)
    except (ArithmeticError, ValueError, KeyError, TypeError) as exc:
        errors.append("INVALID_COVARIANCE: " + str(exc))
        qualified = False

    ratio["covariance_errors"] = ratio_covariance_errors
    if ratio_covariance_errors:
        ratio["status"] = "UNRESOLVED_RATIO"
        reasons["R"].extend(ratio_covariance_errors)

    rows = {}
    for name in OBS:
        row = _row(stage, name, data[name], previous, reasons[name])
        rows[name] = row
        errors.extend(name + ": " + e for e in row["errors"])

    result = dict(stage=stage, eligible=eligible, prefix_passed=prefix_ok,
                  rows=rows, errors=errors, passed=not errors,
                  ratio=ratio, covariance=covariance,
                  stage_difference_covariance=difference_covariance,
                  covariance_order=list(OBS),
                  covariance_sources=list(SOURCES))
    if stage == "fine":
        result["final"] = _final(rows, ratio, qualified, result["passed"])
    return _clean(result)

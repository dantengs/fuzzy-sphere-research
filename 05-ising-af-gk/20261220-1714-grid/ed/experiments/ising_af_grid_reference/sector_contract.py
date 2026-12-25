"""Grid producer checks on JSON-native objects only."""
from math import comb, isfinite

from binding import checked

TOL = 1e-10
RESIDUALS = ("hermiticity commutators orthonormality projection completeness "
             "eigenpairs imaginary exponential spectral").split()
N3 = {"L0+": 2, "L1+": 1, "L2+": 1, "L0-": 2, "L1-": 1, "L2-": 1}


def number(value):
    return type(value) in (int, float) and isfinite(value)


def validate(payload, identity):
    """Return disqualifying reasons, retaining even unmatched arrays verbatim."""
    errors = []
    identity = checked(identity)
    n = identity["n"]
    widths = N3 if n == 3 else {"L0+": 2, "L0-": 1, "L1-": 1}
    all_labels = widths if n == 3 else {**widths, "L1+": 0}

    def fields(obj, keys, name):
        if type(obj) is not dict:
            errors.append(name + "/object")
            return {}
        if set(obj) != set(keys):
            errors.append(name + "/keys")
        return obj

    def matrix(rows, name):
        if (type(rows) is not list or len(rows) != 2**n or
                any(type(row) is not list or len(row) != 2**n or
                    not all(map(number, row)) for row in rows)):
            errors.append(name + "/matrix")

    def arrays(obj, name, metric=False):
        obj = fields(obj, widths, name)
        for label, width in widths.items():
            key = name + "/" + label
            values = obj.get(label)
            if type(values) is not list or not all(map(number, values)):
                errors.append(key + "/array")
                continue
            gap = width - len(values)
            if gap:
                errors.append(f"{key} unmatched missing={max(gap,0)} extra={max(-gap,0)}")
            if values != sorted(values):
                errors.append(key + "/order")
            if metric:
                if values and min(values) <= max(1e-12, 1e-9*max(values)):
                    errors.append(key + "/rank")
            elif any(b-a <= TOL for a, b in zip(values, values[1:])):
                errors.append(key + "/unresolved")

    root = fields(payload, ("spectra", "matrices", "diagnostics"), "payload")
    arrays(root.get("spectra"), "spectra")
    diag = fields(root.get("diagnostics"), ("cell", "dimension", "multiplicities",
                  "residuals", "failures"), "diagnostics")
    try:
        if checked(diag.get("cell")) != identity:
            errors.append("cell/mismatch")
    except ValueError:
        errors.append("cell/invalid")
    dim = diag.get("dimension")
    if type(dim) is not int or dim != comb(2*n, n):
        errors.append("dimension")
    counts = fields(diag.get("multiplicities"), all_labels, "multiplicities")
    for label, width in all_labels.items():
        count = counts.get(label)
        if type(count) is not int or count != (2*int(label[1])+1)*width:
            errors.append("multiplicities/" + label)
    if any(type(n) is not int for n in counts.values()) or sum(counts.values()) != dim:
        errors.append("multiplicities/total")
    residuals = fields(diag.get("residuals"), RESIDUALS, "residuals")
    for key, value in residuals.items():
        if not number(value) or not 0 <= value <= TOL:
            errors.append("residuals/" + str(key))
    failures = diag.get("failures")
    if type(failures) is not list or failures:
        errors.append("diagnostics/failures")

    data = fields(root.get("matrices"), ("H0", "projected", "finite"), "matrices")
    matrix(data.get("H0"), "H0")
    arrays(data.get("projected"), "projected")
    finite = data.get("finite")
    if type(finite) is not list or len(finite) != 2:
        errors.append("finite/grid")
        return errors
    for i, beta in enumerate((0.02, 0.04)):
        name = f"finite/{i}/"
        row = fields(finite[i], ("beta", "G", "K", "metric", "roots"), name)
        if row.get("beta") != beta:
            errors.append(name + "beta")
        for key in ("G", "K"):
            matrix(row.get(key), name + key)
        arrays(row.get("metric"), name + "metric", metric=True)
        arrays(row.get("roots"), name + "roots")
    return errors

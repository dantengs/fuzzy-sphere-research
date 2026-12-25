"""Locked comparison. CLI: compare.py estimate.json reference.json comparison.json N.

The JSON carries all scientific verdicts. A successful write exits normally on
failure of a physics test, an invalid estimate, or a missing observation.
"""

import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path

from scipy.stats import t


COUPLINGS = dict(h=3.16, V0=9.5, V1=2.0)
BETAS = (0.20, 0.40)
ENERGIES = ("E0", "E1", "gap")
MATRICES = ("G", "K")
UNIQUE = (("DD", 0, 0), ("DP", 0, 1), ("PP", 1, 1))
BLOCKS, PATHS = 64, 32768
TESTS = len(BETAS) * (len(MATRICES) * len(UNIQUE) + len(ENERGIES))
ALPHA, ABS_TOL, GOAL = 0.05, 1e-9, 0.01
TCRIT = float(t.isf(ALPHA / (2 * TESTS), BLOCKS - 1))
ED_LIMITS = dict(angular_residual=1e-9, eigen_residual=1e-9, orthogonality=1e-10,
                 direct_residual=1e-9, commutator=1e-9, k0_residual=1e-10)


def number(value):
    if type(value) not in (int, float):
        return None
    try:
        return float(value) if math.isfinite(value) else None
    except OverflowError:
        return None


def obj(value):
    return value if isinstance(value, dict) else {}


def unique_keys(pairs):
    data = dict(pairs)
    if len(data) != len(pairs):
        raise ValueError("duplicate JSON key")
    return data


def read_input(path, errors):
    try:
        raw = path.read_bytes()
    except FileNotFoundError:
        errors.append("missing_file")
        return {}, None
    digest = hashlib.sha256(raw).hexdigest()
    try:
        data = json.loads(raw, object_pairs_hook=unique_keys)
        if not isinstance(data, dict):
            raise ValueError("invalid JSON root")
    except ValueError:
        errors.append("invalid_json")
        return {}, digest
    return data, digest


def index_rows(data, errors, expected):
    for key, value in expected.items():
        if number(data.get(key)) != value:
            errors.append("metadata." + key)
    rows = data.get("rows")
    index = {}
    for row in rows if isinstance(rows, list) else ():
        beta = number(obj(row).get("beta"))
        if beta not in BETAS:
            errors.append("unknown_beta")
        elif beta in index:
            errors.append(f"duplicate_beta.{beta}")
            index[beta] = {}
        else:
            index[beta] = row
    for beta in BETAS:
        if beta not in index:
            errors.append(f"missing_beta.{beta}")
            index[beta] = {}
    return index


def scalar(value, errors, name, check=lambda x: True):
    x = number(value)
    if x is None or not check(x):
        errors.append(name)
    return x


def observations(row, errors, prefix, uncertainty=False):
    """Null out missing cells only. All comparisons keep the frozen denominator."""
    def checked(value, suffix):
        return scalar(value, errors, prefix + "." + suffix,
                      lambda x: not uncertainty or x >= 0)

    result = {key: checked(row.get(key), key) for key in ENERGIES}
    for key in MATRICES:
        matrix = row.get(key)
        values = [[None, None], [None, None]]
        if not isinstance(matrix, list) or len(matrix) != 2:
            errors.append(prefix + "." + key + ".shape")
        else:
            for i, line in enumerate(matrix):
                if not isinstance(line, list) or len(line) != 2:
                    errors.append(f"{prefix}.{key}.{i}.shape")
                    continue
                for j, cell in enumerate(line):
                    values[i][j] = checked(cell, f"{key}.{i}{j}")
            a, b = values[0][1], values[1][0]
            if a is not None and b is not None and abs(a - b) > ABS_TOL:
                errors.append(prefix + "." + key + ".asymmetry")
        result[key] = values
    return result


def relative(size, target):
    if size is None or not target:
        return None
    return number(size / abs(target))


def difference(x, y):
    signed = number(x - y) if None not in (x, y) else None
    absolute = abs(signed) if signed is not None else None
    rel = relative(absolute, y)
    return dict(signed=signed, absolute=absolute, relative=rel, relative_defined=rel is not None)


def finite_test(mc, ed, se):
    diff = difference(mc, ed)
    half = number(TCRIT * se) if se is not None and se >= 0 else None
    ok = half is not None and diff["absolute"] is not None and diff["absolute"] <= half + ABS_TOL
    return dict(mc=mc, finite=ed, se=se, halfwidth=half, mc_minus_finite=diff, finite_pass=ok)


def matrix_test(mc, ed, se):
    entries = {key: finite_test(mc[i][j], ed[i][j], se[i][j]) for key, i, j in UNIQUE}
    a, b = sum(mc, []), sum(ed, [])
    absolute = number(math.dist(a, b)) if None not in a + b else None
    norm = number(math.hypot(*b)) if None not in b else None
    rel = relative(absolute, norm)
    return dict(mc=mc, finite=ed, se=se, entries=entries, frobenius_absolute=absolute,
                frobenius_relative=rel, relative_defined=rel is not None)


def energy_test(mc, ed, se, truth):
    test = finite_test(mc, ed, se)
    bias = difference(ed, truth)
    terms = (test["mc_minus_finite"]["absolute"], bias["absolute"], test["halfwidth"])
    total = number(sum(terms)) if None not in terms else None
    rel = relative(total, truth)
    noise = relative(test["halfwidth"], truth)
    point = difference(mc, truth)
    test.update(true=truth, finite_minus_true=bias, mc_minus_true=point,
                halfwidth_relative_to_true=noise, uncertainty_pass=noise is not None and noise <= GOAL,
                point_pass=point["relative"] is not None and point["relative"] <= GOAL,
                budget_absolute=total, budget_relative=rel, budget_pass=rel is not None and rel <= GOAL)
    return test


def compare_row(beta, mc, ed, truth, mc_errors, ed_errors):
    tag = f"beta.{beta}"
    central = observations(mc, mc_errors, tag)
    target = observations(ed, ed_errors, tag)
    se = observations(obj(mc.get("se")), mc_errors, tag + ".se", True)
    row = dict(beta=beta, role="primary" if beta == BETAS[-1] else "diagnostic")
    for name in ("fine", "coarse", "shift_se"):
        row[name] = observations(obj(mc.get(name)), mc_errors, tag + "." + name, name == "shift_se")
    for side, src, errors, floor, limit in (("mc", mc, mc_errors, 1e-8, 1e-8),
                                            ("ed", ed, ed_errors, 0.0, 1e-9)):
        row[side + "_gram_min"] = scalar(src.get("gram_min"), errors, tag + ".gram_min",
                                         lambda x: x > floor)
        row[side + "_gevp_residual"] = scalar(src.get("gevp_residual"), errors,
                                              tag + ".gevp_residual", lambda x: 0 <= x <= limit)
    failed = []
    for key in MATRICES:
        row[key] = matrix_test(central[key], target[key], se[key])
        for name, entry in row[key]["entries"].items():
            if not entry["finite_pass"]:
                failed.append(key + "." + name)
    for key in ENERGIES:
        row[key] = energy_test(central[key], target[key], se[key], truth[key])
        if not row[key]["finite_pass"]:
            failed.append(key)
    row.update(failed_finite_tests=failed, finite_tests_pass=not failed)
    return row


def compare(mc_path, ed_path, n):
    if n not in (5, 6):
        raise ValueError("outside the registered sizes")
    point = dict(COUPLINGS, N=n, Ne=n)
    mc_errors, ed_errors = [], []
    mc, mc_hash = read_input(mc_path, mc_errors)
    ed, ed_hash = read_input(ed_path, ed_errors)
    estimate = index_rows(mc, mc_errors, dict(point, paths=PATHS, blocks=BLOCKS, matchings=4))
    if mc.get("schema") != "afdet-v1":
        mc_errors.append("schema")
    reference = index_rows(ed, ed_errors, point)
    if mc.get("valid") is not True:
        mc_errors.append("valid")
    diagnostics = obj(ed.get("diagnostics"))
    checks = {name: scalar(diagnostics.get(name), ed_errors, "diagnostics." + name,
                           lambda x: 0 <= x <= limit) for name, limit in ED_LIMITS.items()}
    truth = {key: scalar(ed.get(key), ed_errors, "truth." + key) for key in ENERGIES}
    rows = [compare_row(beta, estimate[beta], reference[beta], truth, mc_errors, ed_errors)
            for beta in BETAS]
    primary = rows[-1]
    failures = Counter(name for row in rows for name in row["failed_finite_tests"])
    finite_gate = not (failures or mc_errors or ed_errors)
    gap_pass = finite_gate and primary["gap"]["budget_pass"]
    energies_pass = finite_gate and all(primary[name]["budget_pass"] for name in ("E0", "E1"))
    return dict(
        point=point, blocks=BLOCKS, paths=PATHS, primary_beta=BETAS[-1], rows=rows,
        estimate_sha256=mc_hash, reference_sha256=ed_hash, ed_diagnostics=checks,
        rules=dict(alpha=ALPHA, tests=TESTS, df=BLOCKS - 1, tcrit=TCRIT,
                   absolute_tolerance=ABS_TOL, relative_goal=GOAL,
                   interval="Two-sided Bonferroni Student t with block SE, nominal coverage",
                   budget="(|MC - finite| + |finite - true| + tcrit * SE) / |true|"),
        valid_mc=not mc_errors, valid_ed=not ed_errors, mc_errors=mc_errors, ed_errors=ed_errors,
        n_invalid_mc=len(mc_errors), n_invalid_ed=len(ed_errors),
        finite_failure_counts=failures, n_finite_failed=sum(failures.values()),
        finite_gate_pass=finite_gate, primary_pass=gap_pass, energies_pass=energies_pass,
        primary_failed_budgets=[key for key in ENERGIES if not primary[key]["budget_pass"]],
    )


def selftest(n):
    # Manufactured 2x2 pair G=T^t T, K=T^t diag(1,3) T, T=[[1,0],[1,1]].
    # No disk data, physical sectors, reference payloads or physical seeds.
    class Fixture:
        def __init__(self, obj):
            self.payload = obj

        def read_bytes(self):
            return json.dumps(self.payload, allow_nan=False).encode()

    common = dict(COUPLINGS, N=n, Ne=n)
    roots = dict(E0=1., E1=3., gap=2.)
    values = dict(roots, G=[[2., 1.], [1., 1.]], K=[[4., 3.], [3., 3.]])
    se = dict(E0=.0001, E1=.0001, gap=.0001,
              G=[[.0001]*2 for _ in range(2)], K=[[.0001]*2 for _ in range(2)])
    rows = [dict(values, beta=b, gram_min=(3.-math.sqrt(5.))/2, gevp_residual=0.)
            for b in BETAS]
    mc = Fixture(dict(common, valid=True, schema="afdet-v1", paths=PATHS, blocks=BLOCKS,
                      matchings=4, rows=[dict(r, se=se, shift_se=se, fine=values, coarse=values)
                                         for r in rows]))
    ed = Fixture(dict(common, **roots, rows=rows, diagnostics=dict.fromkeys(ED_LIMITS, 0.)))
    report = compare(mc, ed, n)
    if not report["primary_pass"] or not report["energies_pass"] or report["rules"]["tests"] != 18:
        raise ValueError("positive control")
    mc.payload["rows"][0]["K"] = [[4., 3.1], [3.1, 3.]]
    report = compare(mc, ed, n)
    if report["finite_gate_pass"] or report["n_finite_failed"] != 1:
        raise ValueError("matrix negative control")
    mc.payload["rows"][0]["K"] = values["K"]
    ed.payload.update(E1=3.1, gap=2.1)
    report = compare(mc, ed, n)
    if not report["finite_gate_pass"] or report["primary_pass"] or report["energies_pass"]:
        raise ValueError("budget negative control")
    del ed.payload["diagnostics"]["direct_residual"]
    if compare(mc, ed, n)["valid_ed"]:
        raise ValueError("missing diagnostic control")


if __name__ == "__main__":
    if sys.argv[1:-1] == ["--check"]:
        selftest(int(sys.argv[-1]))
        sys.exit(0)
    estimate_path, reference_path, output_path = map(Path, sys.argv[1:-1])
    report = compare(estimate_path, reference_path, int(sys.argv[-1]))
    output_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")

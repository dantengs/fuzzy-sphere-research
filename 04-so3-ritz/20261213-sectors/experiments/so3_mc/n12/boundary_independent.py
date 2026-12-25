"""boundary_independent.py

Blind confirmation
    No MC or ED physical results, trends, prior outcomes, or numerical
    hints were present in my initial context. I read only authorized
    instructions, plans and source. Git identity commands were blocked,
    so I rely on the dispatcher's branch and revision verification.
    I did not inspect archives, import project code, execute this module,
    perform simulations, or run tests. Actual raw-data verification is
    pending execution by the independent sealed dispatcher.

Static review
    The original verdict iterates over the comparisons supplied by its
    producer. It cannot establish inventory completeness, expected shapes,
    operand provenance, or correctness of common-mode errors by itself.
    The boundary reduction and Gaussian factors have consistent algebraic
    conventions on source inspection. This is not an outcome verdict.

Independent methods
    Full spin-major Slater mixed derivatives, interpolatory S4 integration,
    analytic identity and shear responses, coherent-state recurrence,
    factorial contact coefficients, and left application of analytic
    rank-one Pauli exponentials in reverse written order.

    Original tolerances and strict guards remain unchanged. Additional
    short algebraic, quadrature and fixture checks use 2e-12. Long products,
    determinants and independently reconstructed responses use 1e-10.
    These are numerical rounding allowances, not certified error bounds.
    Discrete evidence, deterministic field draws, and direct copies are
    checked exactly. Reported comparison errors are checked exactly under
    the frozen numerical environment.

Limits
    Archived operands cannot establish which machine instructions, backend
    or RNG calls actually ran. They do not contain internal factor histories,
    condition estimates, or the production orientation quadrature samples.
    Those quantities are independently reconstructed where possible.
    Source and archive authentication, environment pinning, single-thread
    execution, stream isolation, and sealing belong to the dispatcher.
    No inference about statistical signal, spectra, convergence order,
    population errors, or projection errors follows from this audit.
"""

from pathlib import Path
from io import BytesIO
from math import comb, fsum, sqrt
import hashlib
import json
import sys
import zipfile

import numpy as np
import scipy
from scipy.linalg import block_diag, det
from scipy.special import roots_jacobi


JOBS = {"cb3": 3, "cb4": 4, "cb5": 5, "cb12": 12, "cl12": 12}
T = 1.e-10
SHORT = 2.e-12
SHEAR = 1.e-5
DTYPES = {
    "i": np.dtype("int64"),
    "b": np.dtype("uint8"),
    "r": np.dtype("float64"),
    "c": np.dtype("complex128"),
}
P = np.array([
    [[1, 0], [0, 1]],
    [[0, 1], [1, 0]],
    [[0, -1j], [1j, 0]],
    [[1, 0], [0, -1]],
], dtype=complex)


def require(condition):
    if not condition:
        raise ValueError("invalid independent audit evidence")


def inventory(label):
    n = JOBS[label]
    arrays = {}
    tests = {}

    def raw(name, shape, kind):
        require(name not in arrays)
        arrays[name] = (shape, DTYPES[kind])

    def pair(name, shape, kinds="cc", tol=T):
        require(name not in tests)
        tests[name] = tol
        raw(name + "_lhs", shape, kinds[0])
        raw(name + "_rhs", shape, kinds[1])

    raw("n", (), "i")
    raw("seed", (), "i")

    if label.startswith("cb"):
        k = (n + 5) // 2
        d = 2*n
        raw("fixtures", (4, d, d), "c")
        raw("insertions", (10, 2*d, 2*d), "c")
        raw("nodes", (k,), "r")
        raw("measure", (k,), "r")
        raw("determinant_terms", (k, 2, 4, 11), "c")
        raw("shear_difference", (), "r")
        raw("integral", (4, 3), "c")
        raw("fixture_determinants", (4,), "c")
        pair("boundary_order", (9,), "bb", 0.)
        pair("measure_mass", (), "rr")
        pair("signed_response", (k, 2, 4, 2))
        pair("meridian_signed", (k, 2, 4, 2))
        pair("shear_nonzero", (), "ii", 0.)
        pair("identity_profiles", (k, 2, 2), "cr")
        pair("identity_integral", (3,), "cr")
        pair("boundary_weights", (4, 3))
        pair("identity_weights", (3,), "cr")
        for name in ("orbital_reversal", "meridian", "scalar"):
            pair(name, (4, 3))
        pair("fixture_metric", (d, d), "cr")
        pair("north_blocks", ())
        pair("north_centered", (), "cr")
        require(len(tests) == 15 and len(arrays) == 40)
    else:
        q = 276
        raw("grid_projectors", (q, 12, 12), "c")
        raw("grid_density", (q,), "r")
        pair("projector_trace", (q,), "cr")
        pair("grid_completeness", (12, 12), "cr")
        pair("contact", (12, 12, 12, 12), "cr")
        for j in range(2):
            s = "step%d_" % j
            raw(s + "dt", (), "r")
            raw(s + "fields", (3, 2208), "r")
            raw(s + "dense", (3, 24, 24), "c")
            raw(s + "phase", (3,), "c")
            pair(s + "dense_determinant", (3,))
            for backend in ("numpy", "numba"):
                p = s + backend + "_"
                pair(p + "layout", (8,), "ii", 0.)
                pair(p + "couplings", (4,), "rr")
                pair(p + "rho", (q,), "rr")
                pair(p + "projectors", (q, 12, 12))
                pair(p + "matrix", (3, 24, 24))
                pair(p + "determinant", (3,))
                pair(p + "metric", (3, 24, 24), "cr")
                pair(p + "north", (3,), "cr")
        require(len(tests) == 37 and len(arrays) == 86)
    return arrays, tests


def unique_object(items):
    result = {}
    for key, value in items:
        require(key not in result)
        result[key] = value
    return result


def invalid_constant(value):
    raise ValueError("nonfinite JSON constant")


def read_input(path, limit, report):
    require(path.is_file() and not path.is_symlink())
    require(0 < path.stat().st_size <= limit)
    with path.open("rb") as f:
        data = f.read(limit + 1)
    require(0 < len(data) <= limit)
    report["sha256"][path.name] = hashlib.sha256(data).hexdigest()
    return data


def load_arrays(data, spec):
    result = {}
    with zipfile.ZipFile(BytesIO(data)) as archive:
        entries = archive.infolist()
        require(len(entries) == len(spec))
        require({entry.filename for entry in entries}
                == {name + ".npy" for name in spec})
        for entry in entries:
            name = entry.filename[:-4]
            shape, dtype = spec[name]
            size = dtype.itemsize
            for extent in shape:
                size *= extent
            require(size < entry.file_size <= size + 16384)
            require(not entry.flag_bits & 1)
            with archive.open(entry) as f:
                buf = f.read(size + 16385)
            require(len(buf) == entry.file_size)
            stream = BytesIO(buf)
            version = np.lib.format.read_magic(stream)
            require(version in ((1, 0), (2, 0)))
            reader = (np.lib.format.read_array_header_1_0
                      if version == (1, 0)
                      else np.lib.format.read_array_header_2_0)
            actual, fortran, dt = reader(stream)
            require(actual == shape and dt == dtype)
            require(not fortran and not dt.hasobject)
            require(len(buf) - stream.tell() == size)
            a = np.frombuffer(buf, dtype=dt, offset=stream.tell())
            a = a.reshape(shape).copy()
            require(a.size > 0 and np.isfinite(a).all())
            a.flags.writeable = False
            result[name] = a
    return result


def discrepancy(a, b):
    a = np.asarray(a)
    b = np.asarray(b)
    require(a.shape == b.shape and a.size > 0)
    with np.errstate(all="ignore"):
        e = np.max(np.abs(a.astype(complex) - b)
                   / (1 + np.abs(b.astype(complex))))
    return float(e) if np.isfinite(e) else None


class Verification:
    def __init__(self, raw, report):
        self.r = raw
        self.report = report
        self.covered = set()

    def flag(self, name, passed):
        checks = self.report["integrity"]
        require(name not in checks)
        checks[name] = bool(passed)
        if not passed:
            self.report["failures"].append(name)

    def compare(self, name, a, b, tol=T):
        checks = self.report["reconstruction"]
        require(name not in checks)
        a = np.asarray(a)
        b = np.asarray(b)
        err = discrepancy(a, b)
        passed = (err is not None and err <= tol
                  and np.isfinite(a).all() and np.isfinite(b).all())
        if tol == 0:
            passed = passed and np.array_equal(a, b)
        checks[name] = {
            "error": err, "tol": float(tol), "passed": bool(passed),
        }
        if not passed:
            self.report["failures"].append("reconstruction/" + name)

    def target(self, name, value, tol=T):
        require(name not in self.covered)
        self.covered.add(name)
        self.compare(name, self.r[name], value, tol)

    def both(self, name, value, tol=T):
        for side in ("_lhs", "_rhs"):
            self.target(name + side, value, tol)

    def link(self, name, value, tol=0.):
        self.compare("link/" + name, self.r[name], value, tol)


def original(v, label, old, tests):
    require(type(old) is dict)
    require(set(old) == {"schema", "job", "complete", "passed", "checks"})
    require(old["schema"] == "control/1" and old["job"] == label)
    require(type(old["complete"]) is bool and type(old["passed"]) is bool)
    require(type(old["checks"]) is dict)
    require(set(old["checks"]) == set(tests))
    all_passed = old["complete"]
    v.flag("producer_complete", old["complete"])
    for name, tol in tests.items():
        record = old["checks"][name]
        require(type(record) is dict)
        require(set(record) == {"error", "tol", "passed"})
        require(type(record["passed"]) is bool)
        require(type(record["tol"]) is float)
        require(record["error"] is None or type(record["error"]) is float)
        lhs = v.r[name + "_lhs"]
        rhs = v.r[name + "_rhs"]
        error = discrepancy(lhs, rhs)
        passed = error is not None and error <= tol
        if tol == 0:
            passed = passed and np.array_equal(lhs, rhs)
        matches = (record["tol"] == tol and record["error"] == error
                   and record["passed"] is passed)
        v.report["original"][name] = {
            "error": error, "tol": tol, "passed": bool(passed),
            "reported_error": (record["error"] if record["error"] is None
                               or np.isfinite(record["error"]) else None),
            "reported_passed": record["passed"],
            "report_matches": bool(matches),
        }
        v.flag("report/" + name, matches)
        v.flag("acceptance/" + name, passed)
        all_passed = all_passed and passed
    v.flag("overall_report_matches", old["passed"] is bool(all_passed))
    v.flag("producer_passed", old["passed"])


def legendre_rule(n):
    # Newton iteration using the three-term recurrence, with weights
    # from the derivative identity. Weights integrate dx, not dx/2.
    x = -np.cos(np.pi*(np.arange(n) + .75)/(n + .5))

    def evaluate(z):
        a = np.ones_like(z)
        b = z.copy()
        for k in range(2, n + 1):
            a, b = b, ((2*k - 1)*z*b - (k - 1)*a)/k
        return b, n*(a - z*b)/(1 - z*z)

    for _ in range(10):
        y, derivative = evaluate(x)
        x -= y/derivative
    x = (x - x[::-1])/2
    _, derivative = evaluate(x)
    w = 2/((1 - x*x)*derivative**2)
    require(np.all(np.diff(x) > 0) and np.all(w > 0))
    return x, w


def moments(v, name, x, w, degree, sphere):
    p = np.arange(degree + 1)
    target = np.where(p % 2, 0., 1./(p + 1))
    if sphere:
        target *= 3./(p + 3)
    v.compare(name, w @ (x[:, None]**p), target, SHORT)


def make_fixtures(n, rng):
    d = 2*n
    eye = np.eye(d, dtype=complex)
    shear = eye.copy()
    shear[0, 1] = .1
    a, b, c, e = rng.standard_normal((4, d, d))
    perturbation = a + 1j*b
    general = eye + .09*perturbation/sqrt(np.vdot(
        perturbation, perturbation).real)
    z = c + 1j*e
    h = (z - z.conj().T)*np.tile([1., -1.], n)[:, None]
    h *= .12/sqrt(np.vdot(h, h).real)
    # ||h||_2 <= .12. The omitted exponential tail after degree 18
    # is bounded by exp(.12)*.12**19/19!.
    pseudo = eye.copy()
    for k in range(18, 0, -1):
        pseudo = eye + h @ pseudo/k
    return np.array([eye, shear, general, pseudo])


def operators(v, n):
    # Select the symplectic Lie algebra inside the Pauli product basis.
    omega = np.kron(1j*P[2], P[1])
    generators = []
    for a in P:
        for b in P:
            g = np.kron(a, b)
            if np.array_equal(g.T @ omega + omega @ g, np.zeros((4, 4))):
                generators.append(g)
    g = np.array(generators)
    require(g.shape == (10, 4, 4))
    v.compare("generator_hermiticity", g, g.conj().transpose(0, 2, 1), 0.)
    flat = g.reshape(10, 16)
    v.compare("generator_trace_square", flat.conj() @ flat.T,
              4*np.eye(10), 0.)
    t = g/sqrt(8.)
    v.compare("fundamental_casimir", (t @ t).sum(0),
              1.25*np.eye(4), SHORT)
    adjoint = np.zeros_like(g)
    for h in t:
        comm = h @ g - g @ h
        adjoint += h @ comm - comm @ h
    v.compare("adjoint_casimir", adjoint, 3*g, SHORT)

    m = (2*np.arange(n) + 1 - n)/2
    op = np.zeros((10, 4*n, 4*n), complex)
    for j, mj in enumerate(m):
        op[:, 4*j:4*j+4, 4*j:4*j+4] = mj*g
    v.target("insertions", op, 0.)
    perm = np.arange(4*n).reshape(n, 2, 2).transpose(1, 0, 2).ravel()
    return op[:, perm][:, :, perm], np.dot(m, m)


def mixed(u, x, sign, op, condition=None):
    # det(B + aL + bR + abH), coefficient of ab by Jacobi's identity.
    # The mixed H term includes the intersection of replaced row and column.
    d = len(u)
    n = d//2
    occ = np.r_[np.arange(0, d, 2), d + np.arange(1, d, 2)]
    ket = np.zeros((2*d, d), complex)
    columns = np.arange(d)
    ket[occ, columns] = sqrt((1 + x)/2)
    ket[occ ^ 1, columns] = sign*sqrt((1 - x)/2)
    f = block_diag(u, u)
    left = op[:, occ, :] @ f
    right = op @ ket
    b = f[occ] @ ket
    if condition is not None:
        for z in (b[:n, :n], b[n:, n:]):
            inv = np.linalg.solve(z, np.eye(n))
            condition.append(float(np.linalg.norm(z)*np.linalg.norm(inv)))
    delta = np.stack((left @ ket, f[occ] @ right, left @ right))
    dl, dr, cross = np.linalg.solve(b, delta)

    def trace(a):
        return np.trace(a, axis1=-2, axis2=-1)

    vacuum = det(b)
    currents = vacuum*(trace(dl)*trace(dr) + trace(cross - dl @ dr))
    return np.r_[vacuum, currents]


def table(u, nodes, op, condition=None):
    return np.array([
        [[mixed(a, x, sign, op, condition) for a in u]
         for sign in (-1, 1)]
        for x in nodes
    ])


def responses(terms):
    return np.stack((terms[..., 0], terms[..., 1:].sum(-1)/10), -1)


def integrate(terms, x, weights):
    r = responses(terms)
    mean = (r[:, 0] + r[:, 1])/2
    return np.column_stack((
        weights @ mean[:, :, 0],
        weights @ mean[:, :, 1],
        (weights*x) @ mean[:, :, 0],
    ))


def boundary(v, n, rng):
    r = v.r
    u = make_fixtures(n, rng)
    v.target("fixtures", u, SHORT)
    v.compare("identity_and_shear", r["fixtures"][:2], u[:2], 0.)
    v.both("boundary_order", np.frombuffer(b"vac|J|phi", np.uint8), 0.)
    op, s2 = operators(v, n)
    k = (n + 5)//2
    x, w = legendre_rule(k)
    w *= .75*(1 - x*x)
    v.target("nodes", x, SHORT)
    v.target("measure", w, SHORT)
    v.flag("positive_ordered_rule",
           np.all(np.diff(r["nodes"]) > 0)
           and np.all(np.abs(r["nodes"]) < 1)
           and np.all(r["measure"] > 0))
    moments(v, "s4_moments", r["nodes"], r["measure"], n + 1, True)
    v.both("measure_mass", 1., SHORT)
    v.link("measure_mass_lhs", r["measure"].sum(), SHORT)

    condition = []
    terms = table(r["fixtures"], r["nodes"], op, condition)
    v.target("determinant_terms", terms)
    direct = responses(terms)
    v.both("signed_response", direct)
    archived = responses(r["determinant_terms"])
    v.link("signed_response_rhs", archived, SHORT)
    v.link("meridian_signed_rhs", archived[:, ::-1], SHORT)
    metric = np.diag(np.tile([1., -1.], n))
    flip = metric @ u @ metric
    flipped = responses(table(flip, x, op, condition))
    v.target("meridian_signed_lhs", flipped)
    v.target("meridian_signed_rhs", direct[:, ::-1])
    v.compare("meridian_law", flipped, direct[:, ::-1])

    t = (1 + x)/2
    ident = np.zeros((k, 2, 11), complex)
    ident[:, :, 0] = t[:, None]**n
    scale = 2*s2*t**(n - 1)
    # XI, YI and ZX each contribute x. ZY contributes unity.
    for component in (2, 5, 9):
        ident[:, :, component] = (scale*x)[:, None]
    ident[:, :, 10] = scale[:, None]
    v.compare("identity_individual", r["determinant_terms"][:, :, 0],
              ident)
    v.both("identity_profiles", responses(ident))
    v.link("identity_profiles_lhs", archived[:, :, 0], SHORT)

    c = np.sqrt(t)
    s = np.sqrt(1 - t)
    shear = c[:, None]**(2*n - 1)*(c[:, None] +
                                      .1*s[:, None]*np.array([-1, 1]))
    v.compare("directed_shear", archived[:, :, 1, 0], shear)
    delta = np.max(np.abs(shear[:, 1] - shear[:, 0]))
    observed = np.max(np.abs(archived[:, 1, 1, 0] -
                             archived[:, 0, 1, 0]))
    v.target("shear_difference", delta, SHORT)
    v.link("shear_difference", observed, SHORT)
    v.both("shear_nonzero", 1, 0.)
    v.flag("strict_signed_shear_guard",
           delta > SHEAR and observed > SHEAR
           and float(r["shear_difference"]) > SHEAR)

    # Signed averaging makes the integrand polynomial through degree n+1.
    # Integrate on a distinct cosine mesh. The only nonzero Legendre
    # moments of 3(1-x^2)/4 are 1 and -1/5.
    count = n + 2
    z = np.cos(np.pi*(np.arange(count) + .5)/count)
    moment = np.zeros(count)
    moment[0], moment[2] = 1., -.2
    matrix = np.polynomial.legendre.legvander(z, count - 1)
    weight = np.linalg.solve(matrix.T, moment)
    moments(v, "alternative_rule", z, weight, n + 1, True)
    integral = integrate(table(u, z, op), z, weight)
    v.target("integral", integral)
    v.link("integral", integrate(r["determinant_terms"],
                                  r["nodes"], r["measure"]), SHORT)

    def beta(k):
        return 6./((k + 2)*(k + 3))

    normal = np.array([
        beta(n),
        s2*(6*beta(n) - 2*beta(n - 1))/5,
        2*beta(n + 1) - beta(n),
    ])
    v.flag("positive_normalizations", np.all(normal > 0))
    v.both("identity_integral", normal)
    v.link("identity_integral_lhs", r["integral"][0])
    determinants = np.array([det(a) for a in u])
    v.target("fixture_determinants", determinants)
    v.flag("nonzero_determinants", np.all(np.abs(determinants) > 0))
    base = integral/normal/determinants[:, None]
    v.both("boundary_weights", base)
    v.link("boundary_weights_rhs",
           r["integral"]/r["integral"][0] /
           r["fixture_determinants"][:, None], SHORT)
    v.both("identity_weights", np.ones(3))
    v.link("identity_weights_lhs", r["boundary_weights_lhs"][0])

    # Check production quadrature locations and overlap guards separately.
    jx, jw = roots_jacobi((n + 3)//2, 1, 1)
    jw /= jw.sum()
    moments(v, "jacobi_moments", jx, jw, n + 1, True)
    order = np.arange(2*n).reshape(n, 2)[::-1].ravel()
    transformations = {
        "boundary_weights": u,
        "orbital_reversal": u[:, order][:, :, order],
        "meridian": flip,
        "scalar": (.83 + .31j)*u,
    }
    for name, sample in transformations.items():
        values = table(sample, jx, op, condition)
        denominator = np.array([det(a) for a in sample])
        estimate = integrate(values, jx, jw)/normal/denominator[:, None]
        v.compare("symmetry/" + name, estimate, base)
        if name != "boundary_weights":
            v.target(name + "_lhs", estimate)
            v.target(name + "_rhs", base)
            v.link(name + "_rhs", r["boundary_weights_rhs"])

    pseudo = u[3]
    v.both("fixture_metric", metric)
    v.link("fixture_metric_lhs",
           r["fixtures"][3].conj().T @ metric @ r["fixtures"][3], SHORT)
    a = det(pseudo[::2, ::2])
    d = det(pseudo[1::2, 1::2])
    north = mixed(pseudo, 1., 1, op, condition)[0]
    v.both("north_blocks", a*d)
    v.compare("north_slater", north, a*d)
    v.compare("complementary_minor", d, determinants[3]*a.conjugate())
    v.both("north_centered", abs(a)**2)
    v.link("north_centered_lhs",
           r["north_blocks_lhs"]/r["fixture_determinants"][3], SHORT)
    v.flag("overlap_condition_guard",
           len(condition) > 0 and np.isfinite(condition).all()
           and max(condition) <= 1.e9)


def coherent_grid(v):
    n = 12
    z, w = legendre_rule(n)
    moments(v, "polar_moments", z, w/2, 23, False)
    orbital = np.empty((276, n), complex)
    orbital[:, 0] = 1.
    ratio = np.repeat(np.sqrt((1 - z)/(1 + z)), 23)
    angle = 2*np.pi*np.tile(np.arange(23), n)/23
    ratio = ratio*np.exp(1j*angle)
    for a in range(1, n):
        orbital[:, a] = orbital[:, a - 1]*ratio*sqrt((n - a)/a)
    orbital /= np.sqrt(np.sum(abs(orbital)**2, axis=1))[:, None]
    projectors = np.einsum("qi,qj->qij", orbital, orbital.conj())
    rho = np.repeat(np.sqrt(w/2), 23)
    return projectors, rho


def contact_formula():
    # Integral of two coherent projectors. Azimuthal conservation
    # imposes a+b=c+d and the polar beta integral supplies the denominator.
    n = 12
    a = np.arange(n)
    sums = a[:, None] + a
    choose = np.array([comb(n - 1, i) for i in range(n)], float)
    factors = np.sqrt(np.outer(choose, choose))
    denom = np.array([comb(2*n - 2, i) for i in range(2*n - 1)], float)
    allowed = sums[:, :, None, None] == sums[None, None, :, :]
    return (allowed*factors[:, :, None, None]*factors[None, None, :, :]
            / denom[sums][:, :, None, None])


def grid_contraction(projectors, rho):
    density = (rho[:, None, None]*projectors).reshape(276, 144)
    return (density.T @ density).reshape(12, 12, 12, 12).transpose(0, 2, 1, 3)


def field_rows(rng):
    x = np.zeros((3, 2208))
    x[0] = rng.standard_normal(2208)
    x[1].reshape(2, 276, 4)[0, 93, 2] = .875
    forward, reverse = x[2].reshape(2, 276, 4)
    reverse = reverse[::-1, ::-1]
    for q, channel, value in (
        (0, 0, .31), (1, 1, -.57), (2, 2, .91),
        (3, 3, -.72), (275, 2, .63),
    ):
        forward[q, channel] = value
    for q, channel, value in (
        (275, 3, -.28), (274, 0, .49), (271, 1, -.86),
        (0, 2, .34), (0, 0, -.41),
    ):
        reverse[q, channel] = value
    return x


def independent_layer(row, dt, projectors, rho):
    # exp(z Q x sigma) = I + Q x [
    # expm1(z)(I+sigma)/2 + expm1(-z)(I-sigma)/2 ].
    # Apply each factor on the left in reverse product order.
    forward, backward = row.reshape(2, 276, 4)
    backward = backward[::-1, ::-1]
    identity = np.eye(24, dtype=complex)
    product = identity.copy()
    rates = np.array([1j*sqrt(3*dt/4), sqrt(dt/4),
                      sqrt(dt/4), 1j*sqrt(dt/4)])
    for values, points, channels in (
        (backward, range(276), range(4)),
        (forward, range(275, -1, -1), range(3, -1, -1)),
    ):
        for q in points:
            for c in channels:
                xi = values[q, c]
                if xi == 0.:
                    continue
                z = rates[c]*rho[q]*xi
                change = (np.expm1(z)*(P[0] + P[c])
                          + np.expm1(-z)*(P[0] - P[c]))/2
                product = (identity + np.kron(projectors[q], change)) @ product
    phase_angle = 2*sqrt(3*dt/4)*fsum(
        rho[q]*(forward[q, 0] + backward[q, 0]) for q in range(276)
    )
    return product, np.exp(1j*phase_angle)


def determinants(batch):
    return np.asarray([det(matrix) for matrix in batch])


def layer(v, rng):
    r = v.r
    projectors, rho = coherent_grid(v)
    v.target("grid_projectors", projectors, SHORT)
    v.target("grid_density", rho, SHORT)
    actual = r["grid_projectors"]
    density = r["grid_density"]
    v.flag("positive_density", np.all(density > 0))
    v.compare("density_square_mass", density @ density, 23., SHORT)
    v.compare("projector_hermiticity",
              actual, actual.conj().transpose(0, 2, 1), SHORT)
    v.compare("projector_idempotence", actual @ actual, actual, SHORT)
    v.both("projector_trace", np.ones(276), SHORT)
    v.link("projector_trace_lhs", actual.trace(axis1=1, axis2=2), SHORT)
    v.both("grid_completeness", (23./12)*np.eye(12), SHORT)
    v.link("grid_completeness_lhs",
           np.tensordot(density**2, actual, axes=1), SHORT)

    contact = contact_formula()
    v.both("contact", contact, SHORT)
    v.link("contact_lhs", grid_contraction(actual, density), SHORT)
    kernel = contact.reshape(144, 144)
    v.compare("contact_idempotence", kernel @ kernel, kernel, SHORT)
    v.compare("contact_trace", np.trace(kernel), 23., SHORT)

    metric = np.diag(np.tile([1., -1.], 12))
    metrics = np.broadcast_to(metric, (3, 24, 24))
    couplings = np.array([3., -1., -1., 1.])/4
    for j, dt in enumerate((.02, .04)):
        tag = "step%d_" % j
        x = field_rows(rng)
        v.target(tag + "dt", dt, 0.)
        v.target(tag + "fields", x, 0.)
        products = [
            independent_layer(row, dt, projectors, rho)
            for row in r[tag + "fields"]
        ]
        matrices = np.stack([item[0] for item in products])
        phases = np.array([item[1] for item in products])
        v.target(tag + "dense", matrices)
        v.target(tag + "phase", phases, SHORT)
        v.both(tag + "dense_determinant", phases)
        v.link(tag + "dense_determinant_rhs", r[tag + "phase"])
        v.link(tag + "dense_determinant_lhs",
               determinants(r[tag + "dense"]), SHORT)
        v.compare(tag + "phase_modulus", abs(phases), np.ones(3), SHORT)
        v.compare(tag + "dense_metric",
                  r[tag + "dense"].conj().transpose(0, 2, 1)
                  @ metric @ r[tag + "dense"], metrics)

        alpha = .875*sqrt(dt/4)*rho[93]
        isolated = np.eye(24, dtype=complex)
        isolated[::2, ::2] += (np.cosh(alpha) - 1)*projectors[93]
        isolated[1::2, 1::2] += (np.cosh(alpha) - 1)*projectors[93]
        isolated[::2, 1::2] = -1j*np.sinh(alpha)*projectors[93]
        isolated[1::2, ::2] = 1j*np.sinh(alpha)*projectors[93]
        v.compare(tag + "isolated_y", r[tag + "dense"][1], isolated, SHORT)
        north = abs(determinants(matrices[:, ::2, ::2]))**2

        for backend in ("numpy", "numba"):
            key = tag + backend + "_"
            layout = np.array([276, 2208, 0, 1, 2, 3, 1,
                               int(backend == "numba")], dtype=np.int64)
            v.both(key + "layout", layout, 0.)
            v.both(key + "couplings", couplings, SHORT)
            v.both(key + "rho", rho, SHORT)
            v.both(key + "projectors", projectors, SHORT)
            v.link(key + "rho_rhs", density)
            v.link(key + "projectors_rhs", actual)
            v.compare(key + "contact_reconstruction",
                      grid_contraction(r[key + "projectors_lhs"],
                                       r[key + "rho_lhs"]), contact, SHORT)
            v.both(key + "matrix", matrices)
            v.link(key + "matrix_rhs", r[tag + "dense"])
            u = r[key + "matrix_lhs"]
            v.compare(key + "isolated_y", u[1], isolated, SHORT)
            v.both(key + "determinant", phases)
            v.link(key + "determinant_rhs", r[tag + "phase"])
            v.link(key + "determinant_lhs", determinants(u), SHORT)
            v.both(key + "metric", metrics)
            v.link(key + "metric_lhs",
                   u.conj().transpose(0, 2, 1) @ metric @ u, SHORT)
            a = determinants(u[:, ::2, ::2])
            d = determinants(u[:, 1::2, 1::2])
            v.both(key + "north", north)
            v.link(key + "north_lhs", a*d/r[tag + "phase"], SHORT)
            v.link(key + "north_rhs", abs(a)**2, SHORT)
            v.compare(key + "minor_identity", d, phases*a.conj())
            v.flag(key + "positive_guide", np.all(abs(a)**2 > 0))


def run(label, source, out):
    """Audit one sealed label. Never modify the supplied evidence."""
    source = Path(source)
    out = Path(out)
    require(out.is_dir() and not any(out.iterdir()))
    report = {
        "schema": "boundary-independent/1",
        "job": label if label in JOBS else "invalid",
        "complete": False,
        "passed": False,
        "stage": "request",
        "sha256": {},
        "original": {},
        "integrity": {},
        "reconstruction": {},
        "failures": [],
        "runtime": {
            "python": list(sys.version_info[:3]),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "additional_tolerances": {
            "short": SHORT,
            "matrix": T,
            "discrete": 0.,
            "strict_shear_lower_bound": SHEAR,
        },
        "scope": [
            "independent deterministic operand reconstruction",
            "original verdict and evidence consistency",
            "no physical simulation or spectral inference",
            "execution provenance requires external authentication",
            "internal production intermediates were not archived",
        ],
    }
    try:
        require(label in JOBS and source.is_dir())
        require(source.resolve() != out.resolve())
        spec, tests = inventory(label)
        report["expected_arrays"] = len(spec)
        report["expected_comparisons"] = len(tests)
        report["stage"] = "input"
        raw_data = read_input(source / "raw.npz", 32*1024**2, report)
        json_data = read_input(source / "audit.json", 1024**2, report)
        report["stage"] = "array_inventory"
        raw = load_arrays(raw_data, spec)
        report["stage"] = "report_inventory"
        old = json.loads(json_data.decode("utf-8"),
                         object_pairs_hook=unique_object,
                         parse_constant=invalid_constant)
        v = Verification(raw, report)
        report["stage"] = "original_verdict"
        original(v, label, old, tests)
        report["stage"] = "primitive_inputs"
        n = JOBS[label]
        seed = 4132120000 + (300 if label == "cl12" else 200) + n
        v.target("seed", seed, 0.)
        v.target("n", n, 0.)
        rng = np.random.Generator(np.random.PCG64DXSM(seed))
        with np.errstate(over="raise", invalid="raise",
                         divide="raise", under="ignore"):
            if label == "cl12":
                report["stage"] = "layer_reconstruction"
                layer(v, rng)
            else:
                report["stage"] = "boundary_reconstruction"
                boundary(v, n, rng)
        report["stage"] = "coverage"
        v.flag("all_raw_operands_reconstructed", v.covered == set(spec))
        report["reconstructed_arrays"] = len(v.covered)
        report["complete"] = True
        report["passed"] = not report["failures"]
        report["stage"] = "finished"
    except Exception as exc:
        report["exception_type"] = type(exc).__name__
        report["failures"].append("incomplete/" + report["stage"])
    finally:
        with (out / "audit.json").open("x", encoding="utf-8") as f:
            json.dump(report, f, sort_keys=True, allow_nan=False, indent=2)
    if not report["passed"]:
        raise ArithmeticError("independent sealed audit failed") from None

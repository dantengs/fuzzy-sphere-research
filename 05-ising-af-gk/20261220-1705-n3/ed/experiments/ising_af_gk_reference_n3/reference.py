"""Independent spin-one shell ED. Only invoked by the private worker."""
from hashlib import sha256
from pathlib import Path
from itertools import combinations, product
from math import sqrt

import numpy as np

from sector_contract import RESIDUALS, TOL, validate


CONTRACT = "a8f0799fbd39c81659a2264d6815a16e54c1811c8d173f6370d375d562d1c305"
if sha256(Path(__file__).with_name("CONTRACT_N3.md").read_bytes()).hexdigest() != CONTRACT:
    raise RuntimeError("contract digest")

BLOCKS = {"L0+": [0, 1], "L1+": [2], "L2+": [3],
          "L0-": [4, 5], "L1-": [6], "L2-": [7]}
STATES = tuple(combinations(range(6), 3))


def _pair_kernel(check):
    unit = np.eye(3)
    lower = sqrt(2) * np.diag(np.ones(2), 1)
    ladder = np.kron(lower, unit) + np.kron(unit, lower)
    pair = np.eye(9)
    kernel = np.zeros_like(pair)
    columns = []
    for j, weight, top in ((2, 9.5, pair[8]),
                           (1, 2., (pair[7] - pair[5])/sqrt(2))):
        v = top
        check("projection", f"highest/{j}", ladder.T @ v)
        for magnetic in range(j, -j-1, -1):
            columns.append(v)
            kernel += weight * np.outer(v, v)
            if magnetic > -j:
                v = ladder @ v / sqrt((j + magnetic)*(j - magnetic + 1))
    coupled = np.column_stack(columns)
    check("orthonormality", "CG", coupled.T @ coupled - np.eye(8))
    # Independent contract identity on each fixed sum of orbital indices.
    i, k = np.indices((3, 3)).reshape(2, 9)
    y = np.sqrt((1 + (i == 1)) * (1 + (k == 1)))
    direct = np.zeros_like(pair)
    for total in range(5):
        for strength, column in ((9.5, y), (2., (i-k)*y)):
            v = column * (i+k == total)
            if v.any():
                direct += strength * np.outer(v, v) / (v @ v)
    check("projection", "ordered_pair", kernel - direct)
    return kernel


def _annihilators(states, smaller):
    matrices = np.zeros((6, len(smaller), len(states)))
    for col, occupied in enumerate(states):
        for place, mode in enumerate(occupied):
            row = smaller.index(occupied[:place] + occupied[place+1:])
            matrices[mode, row, col] = (-1)**place
    return matrices


def _operators(check):
    pairs = list(combinations(range(6), 2))
    c = _annihilators(STATES, pairs)
    d = _annihilators(pairs, list(combinations(range(6), 1)))
    # D_ij removes up i first, then down j. Its transpose restores in reverse.
    remove = np.array([d[2*j+1] @ c[2*i] for i, j in product(range(3), repeat=2)])
    u = _pair_kernel(check)
    h = np.einsum("ari,ab,brj->ij", remove, u, remove)
    h -= 3.16 * sum(c[k ^ 1].T @ c[k] for k in range(6))
    plus = sqrt(2)*sum(c[k+2].T @ c[k] for k in range(4))
    m = np.diag([sum(k//2 - 1 for k in state) for state in STATES])
    l2 = plus.T @ plus + m @ m + m
    x = np.zeros_like(h)
    for col, state in enumerate(STATES):
        flipped = tuple(k ^ 1 for k in state)
        inversions = sum(a > b for a, b in combinations(flipped, 2))
        x[STATES.index(tuple(sorted(flipped))), col] = (-1)**inversions
    check("commutators", "ladder", plus @ plus.T - plus.T @ plus - 2*m)
    check("commutators", "H_ladder", h @ plus - plus @ h)
    check("commutators", "X_ladder", x @ plus - plus @ x)
    return h, m, l2, x


def _columns():
    def product_state(signs):
        column = np.zeros(len(STATES))
        for bits in product(range(2), repeat=3):
            row = STATES.index(tuple(2*i + bit for i, bit in enumerate(bits)))
            column[row] = np.prod([s**b for s, b in zip(signs, bits)]) / sqrt(8)
        return column

    result = []
    for p in (1, -1):
        a = product_state([p]*3)
        b, c, d = [product_state([p if i == j else -p for i in range(3)])
                   for j in range(3)]
        result.extend([a, (b+c+d)/sqrt(3), (b-d)/sqrt(2), (b-2*c+d)/sqrt(6)])
    return np.column_stack(result)


def _project(op, value, allowed):
    unit = np.eye(len(op))
    result = unit
    for other in allowed:
        if other != value:
            result = result @ (op - other*unit) / (value - other)
    return result


class Checks:
    def __init__(self):
        self.maxima = dict.fromkeys(RESIDUALS, 0.)
        self.failures = []

    def __call__(self, category, name, delta):
        error = float(np.linalg.norm(delta) if category != "spectral"
                      else np.max(np.abs(delta), initial=0.))
        if not np.isfinite(error):
            raise ArithmeticError(name)
        self.maxima[category] = max(self.maxima[category], error)
        if error > TOL:
            self.failures.append(category + "/" + name)

    def real(self, name, a):
        self("imaginary", name, a.imag)
        return a.real

    def symmetric(self, name, a):
        self("hermiticity", name, a - a.conj().T)
        return self.real(name, a)

    def solve(self, name, a):
        a = self.symmetric(name, a)
        e, v = np.linalg.eigh((a + a.T)/2)
        self("eigenpairs", name, a @ v - v*e)
        self("orthonormality", name, v.T @ v - np.eye(len(e)))
        return e, v

    def compare(self, name, target, found, rank_loss=False):
        # No identity assignment within adjacent unresolved groups.
        gap = len(target) - len(found)
        if gap or rank_loss:
            self.failures.append(
                f"{name} unmatched missing={max(gap,0)} extra={max(-gap,0)} "
                f"rank_loss={rank_loss}")
            return
        start = 0
        for end in range(1, len(target)+1):
            if end < len(target) and target[end] - target[end-1] <= TOL:
                continue
            self("spectral", name, np.subtract(target[start:end], found[start:end]))
            start = end


def _resolve(check, h, m, l2, x, partial):
    unit = np.eye(len(STATES))
    ops = {"H": h, "M": m, "L2": l2, "X": x}
    for name, op in ops.items():
        check.symmetric(name, op)
    for a, b in combinations(ops, 2):
        check("commutators", a+b, ops[a] @ ops[b] - ops[b] @ ops[a])
    check("projection", "X", x @ x - unit)
    check("projection", "L2", l2 @ (l2 - 2*unit) @ (l2 - 6*unit))
    check("projection", "M", m @ (m @ m - unit) @ (m @ m - 4*unit))

    total = np.zeros_like(h)
    vectors, energies = [], []
    spectra, projectors, multiplicities = {}, {}, {}
    blocks = {}
    for parity, ell in product((1, -1), (0, 1, 2)):
        label = "L" + str(ell) + ("+" if parity == 1 else "-")
        angular = _project(l2, ell*(ell+1), (0, 2, 6))
        multiplicities[label] = 0
        for magnetic in (0, -1, 1, -2, 2):
            key = label + "/M" + str(magnetic)
            pm = _project(m, magnetic, range(-2, 3))
            p = pm @ angular @ ((unit + parity*x)/2)
            total += p
            check("projection", key, p @ p - p)
            check("commutators", key, h @ p - p @ h)
            d, basis = check.solve(key + "/P", p)
            q = basis[:, d > .5]
            rank = q.shape[1]
            multiplicities[label] += rank
            check("projection", key + "/rank", np.array([np.trace(p) - rank]))
            check("projection", key + "/span", p - q @ q.T)
            values = np.empty(0)
            if rank:
                values, rotation = check.solve(key, q.T @ h @ q)
                v = q @ rotation
                check("projection", key + "/M", m @ v - magnetic*v)
                check("projection", key + "/L2", l2 @ v - ell*(ell+1)*v)
                check("projection", key + "/X", x @ v - parity*v)
                check("eigenpairs", key, h @ v - v*values)
                vectors.append(v)
                energies.extend(values.tolist())
            blocks[key] = values.tolist()
            partial("spectra", dict(blocks=blocks, multiplicities=multiplicities))
            if magnetic == 0:
                projectors[label] = p
                if rank or label in BLOCKS:
                    spectra[label] = values.tolist()
                gap = len(BLOCKS.get(label, [])) - rank
                if gap:
                    check.failures.append(
                        f"{key} unmatched missing={max(gap,0)} extra={max(-gap,0)}")
            else:
                expected = spectra.get(label, []) if abs(magnetic) <= ell else []
                check.compare(key, expected, values)

    check("completeness", "resolution", total - unit)
    v = np.column_stack(vectors) if vectors else np.empty((len(h), 0))
    e = np.asarray(energies)
    check("orthonormality", "full", v.T @ v - np.eye(len(e)))
    check("completeness", "full", v @ v.T - unit)
    check("eigenpairs", "full", h @ v - v*e)
    return spectra, projectors, multiplicities, e, v


def _pencil(check, key, g, k, save_metric):
    metric, u = check.solve(key + "/metric", g)
    save_metric(metric.tolist())
    keep = metric > max(1e-12, 1e-9*metric[-1])
    z = u[:, keep] / np.sqrt(metric[keep])
    if not z.shape[1]:
        return metric.tolist(), []
    roots, rotation = check.solve(key + "/white", z.T @ k @ z)
    c = z @ rotation
    check("orthonormality", key, c.T @ g @ c - np.eye(len(roots)))
    check("eigenpairs", key, k @ c - (g @ c)*roots)
    return metric.tolist(), roots.tolist()


def _calculate(checkpoint):
    check = Checks()

    def done(name, section):
        checkpoint(name, section, check)

    def partial(name, section):
        checkpoint(name, section, check, partial=True)

    h, m, l2, x = _operators(check)
    spectra, projectors, counts, e, basis = _resolve(check, h, m, l2, x, partial)
    done("spectra", dict(spectra=spectra, dimension=len(h), multiplicities=counts))
    raw_e, raw_v = check.solve("unsplit", h)
    check.compare("unsplit", raw_e, np.sort(e))
    done("unsplit", dict(residuals=check.maxima, failures=check.failures))
    v = _columns()
    check("orthonormality", "V", v.T @ v - np.eye(8))
    check("completeness", "M0", v @ v.T - _project(m, 0, range(-2, 3)))
    h0 = check.symmetric("H0", v.T @ h @ v)
    done("H0", h0.tolist())
    projected = {}
    for label, cols in BLOCKS.items():
        b = v[:, cols]
        p = projectors[label]
        check("projection", label, p @ b - b)
        check("completeness", label, b @ b.T - p)
        vals, rot = check.solve("H0/" + label, h0[np.ix_(cols, cols)])
        lifted = b @ rot
        check("eigenpairs", "H0/" + label, h @ lifted - lifted*vals)
        projected[label] = vals.tolist()
        partial("projected", projected)
        check.compare("H0/" + label, spectra[label], vals)

    done("projected", projected)
    finite = []
    for beta in (.02, .04):
        prefix = str(beta) + "/"
        # Sector eigensystem for half-time propagation, independent unsplit
        # diagonalization for the direct full-time operator identities.
        half = (basis * np.exp(-beta*e/2)) @ basis.T
        direct = (raw_v * np.exp(-beta*raw_e)) @ raw_v.T
        check.symmetric(prefix + "half", half)
        check.symmetric(prefix + "direct", direct)
        check("exponential", prefix + "square", half @ half - direct)
        w = np.empty_like(v)
        for label, cols in BLOCKS.items():
            w[:, cols] = projectors[label] @ half @ v[:, cols]
        g = check.symmetric(prefix + "G", w.T @ w)
        k = check.symmetric(prefix + "K", w.T @ h @ w)
        check("exponential", prefix + "G", g - v.T @ direct @ v)
        check("exponential", prefix + "K", k - v.T @ h @ direct @ v)
        stage = "finite_" + str(len(finite))
        done(stage + "_matrices", dict(beta=beta, G=g.tolist(), K=k.tolist()))
        metric, roots = {}, {}
        for label, cols in BLOCKS.items():
            ix = np.ix_(cols, cols)
            key = prefix + label

            def save_metric(values):
                metric[label] = values
                partial(stage, dict(metric=metric, roots=roots))

            metric[label], roots[label] = _pencil(check, key, g[ix], k[ix], save_metric)
            partial(stage, dict(metric=metric, roots=roots))
            lost = len(roots[label]) != len(cols)
            check.compare(key + "/full", spectra[label], roots[label], lost)
            check.compare(key + "/H0", projected[label], roots[label], lost)
        finite.append(dict(beta=beta, G=g.tolist(), K=k.tolist(),
                           metric=metric, roots=roots))
        done(stage, finite[-1])
    matrices = dict(H0=h0.tolist(), projected=projected, finite=finite)
    diagnostics = dict(dimension=len(h), multiplicities=counts,
                       residuals=check.maxima, failures=check.failures)
    payload = dict(spectra=spectra, matrices=matrices, diagnostics=diagnostics)
    check.failures.extend(validate(payload))
    done("diagnostics", diagnostics)
    return payload

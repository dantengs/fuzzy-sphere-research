"""Independent ED for one validated grid cell."""
from itertools import combinations, product
from math import comb, sqrt

import numpy as np

from binding import checked
from sector_contract import RESIDUALS, TOL, validate


def _pair_kernel(check, n, v0, v1):
    unit = np.eye(n)
    lower = sqrt(n-1) * np.diag(np.ones(n-1), 1)
    ladder = np.kron(lower, unit) + np.kron(unit, lower)
    pair = np.eye(n*n)
    kernel = np.zeros_like(pair)
    columns = []
    antisymmetric = (pair[-2] - pair[-1-n])/sqrt(2)
    for j, weight, top in ((n-1, v0, pair[-1]), (n-2, v1, antisymmetric)):
        v = top
        check("projection", f"highest/{j}", ladder.T @ v)
        for magnetic in range(j, -j-1, -1):
            columns.append(v)
            kernel += weight * np.outer(v, v)
            if magnetic > -j:
                v = ladder @ v / sqrt((j + magnetic)*(j - magnetic + 1))
    coupled = np.column_stack(columns)
    check("orthonormality", "CG", coupled.T @ coupled - np.eye(4*n-4))
    # Independent contract identity on each fixed sum of orbital indices.
    i, k = np.indices((n, n)).reshape(2, n*n)
    choose = np.array([comb(n-1, j) for j in range(n)])
    y = np.sqrt(choose[i] * choose[k])
    direct = np.zeros_like(pair)
    for total in range(2*n-1):
        for strength, column in ((v0, y), (v1, (i-k)*y)):
            v = column * (i+k == total)
            if v.any():
                direct += strength * np.outer(v, v) / (v @ v)
    check("projection", "ordered_pair", kernel - direct)
    return kernel


def _annihilators(n, states, smaller):
    matrices = np.zeros((2*n, len(smaller), len(states)))
    for col, occupied in enumerate(states):
        for place, mode in enumerate(occupied):
            row = smaller.index(occupied[:place] + occupied[place+1:])
            matrices[mode, row, col] = (-1)**place
    return matrices


def _operators(check, cell, states):
    n = cell["n"]
    modes = range(2*n)
    pairs = list(combinations(modes, n-1))
    c = _annihilators(n, states, pairs)
    d = _annihilators(n, pairs, list(combinations(modes, n-2)))
    # The transpose restores up after down in the ordered creation string.
    remove = np.array([d[2*j+1] @ c[2*i] for i, j in product(range(n), repeat=2)])
    u = _pair_kernel(check, n, cell["V0_milli"]/1000, cell["V1_milli"]/1000)
    h = np.einsum("ari,ab,brj->ij", remove, u, remove)
    h -= (cell["h_milli"]/1000) * sum(c[k ^ 1].T @ c[k] for k in modes)
    plus = sqrt(n-1)*sum(c[k+2].T @ c[k] for k in range(2*n-2))
    m = np.diag([sum(k//2 - (n-1)/2 for k in state) for state in states])
    l2 = plus.T @ plus + m @ m + m
    x = np.zeros_like(h)
    for col, state in enumerate(states):
        flipped = tuple(k ^ 1 for k in state)
        inversions = sum(a > b for a, b in combinations(flipped, 2))
        x[states.index(tuple(sorted(flipped))), col] = (-1)**inversions
    check("commutators", "ladder", plus @ plus.T - plus.T @ plus - 2*m)
    check("commutators", "H_ladder", h @ plus - plus @ h)
    check("commutators", "X_ladder", x @ plus - plus @ x)
    return h, m, l2, x


def _columns(n, states):
    def product_state(signs):
        column = np.zeros(len(states))
        for bits in product(range(2), repeat=n):
            row = states.index(tuple(2*i + bit for i, bit in enumerate(bits)))
            column[row] = np.prod([s**b for s, b in zip(signs, bits)]) / sqrt(2**n)
        return column

    if n == 2:
        a, b = product_state((1, -1)), product_state((-1, 1))
        return np.column_stack([product_state((1, 1)), product_state((-1, -1)),
                                (a+b)/sqrt(2), (a-b)/sqrt(2)])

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


def _resolve(check, h, m, l2, x, partial, n, blocks_by_label):
    unit = np.eye(len(h))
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
    for parity, ell in product((1, -1), range(n)):
        label = "L" + str(ell) + ("+" if parity == 1 else "-")
        angular = _project(l2, ell*(ell+1), (0, 2, 6)[:n])
        multiplicities[label] = 0
        for magnetic in (0, -1, 1, -2, 2)[:2*n-1]:
            key = label + "/M" + str(magnetic)
            pm = _project(m, magnetic, range(1-n, n))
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
                if rank or label in blocks_by_label:
                    spectra[label] = values.tolist()
                gap = len(blocks_by_label.get(label, [])) - rank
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


def _calculate(checkpoint, identity):
    cell = checked(identity)
    n = cell["n"]
    states = tuple(combinations(range(2*n), n))
    if n == 2:
        blocks_by_label = {"L0+": [0, 1], "L0-": [2], "L1-": [3]}
    else:
        blocks_by_label = {"L0+": [0, 1], "L1+": [2], "L2+": [3],
                           "L0-": [4, 5], "L1-": [6], "L2-": [7]}
    check = Checks()

    def done(name, section):
        checkpoint(name, section, check)

    def partial(name, section):
        checkpoint(name, section, check, partial=True)

    h, m, l2, x = _operators(check, cell, states)
    spectra, projectors, counts, e, basis = _resolve(check, h, m, l2, x, partial, n, blocks_by_label)
    done("spectra", dict(spectra=spectra, dimension=len(h), multiplicities=counts))
    raw_e, raw_v = check.solve("unsplit", h)
    check.compare("unsplit", raw_e, np.sort(e))
    done("unsplit", dict(residuals=check.maxima, failures=check.failures))
    v = _columns(n, states)
    check("orthonormality", "V", v.T @ v - np.eye(2**n))
    check("completeness", "M0", v @ v.T - _project(m, 0, range(1-n, n)))
    h0 = check.symmetric("H0", v.T @ h @ v)
    done("H0", h0.tolist())
    projected = {}
    for label, cols in blocks_by_label.items():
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
        for label, cols in blocks_by_label.items():
            w[:, cols] = projectors[label] @ half @ v[:, cols]
        g = check.symmetric(prefix + "G", w.T @ w)
        k = check.symmetric(prefix + "K", w.T @ h @ w)
        check("exponential", prefix + "G", g - v.T @ direct @ v)
        check("exponential", prefix + "K", k - v.T @ h @ direct @ v)
        stage = "finite_" + str(len(finite))
        done(stage + "_matrices", dict(beta=beta, G=g.tolist(), K=k.tolist()))
        metric, roots = {}, {}
        for label, cols in blocks_by_label.items():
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
    diagnostics = dict(cell=cell, dimension=len(h), multiplicities=counts,
                       residuals=check.maxima, failures=check.failures)
    payload = dict(spectra=spectra, matrices=matrices, diagnostics=diagnostics)
    check.failures.extend(validate(payload, identity))
    done("diagnostics", diagnostics)
    return payload

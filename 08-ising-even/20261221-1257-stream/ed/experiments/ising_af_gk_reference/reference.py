"""Independent ED kernel for the private worker."""
from itertools import combinations, product
from math import comb


import numpy as np

from sector_contract import sector_failures


CONTRACT = "f3170a2d5ff0aeec819df86b865817c2c8a5d35839f458f0e801d815ba818d99"
TOL = 1e-10


def _pair_space(check):
    # Ordered distinguishable particles, then restrict to the exterior square.
    eye = np.eye(4)
    flip = eye[[1, 0, 3, 2]]
    raise_m = np.diag([1., 1.], -2)
    z = np.diag([-.5, -.5, .5, .5])
    pairs = list(combinations(range(4), 2))
    wedge = np.column_stack([
        (np.kron(eye[i], eye[j]) - np.kron(eye[j], eye[i])) / np.sqrt(2.)
        for i, j in pairs
    ])
    check("orthonormality", "wedge", wedge.T @ wedge - np.eye(len(pairs)))

    def restrict(op):
        return wedge.T @ op @ wedge

    def lift(op):
        return restrict(np.kron(op, eye) + np.kron(eye, op))

    # Orbital triplet/singlet are the symmetric/antisymmetric pair.
    # Exchange orbital indices while keeping each particle's flavor fixed.
    swap = np.zeros((16, 16))
    unlike = np.zeros(16)
    for p, q in product(range(4), repeat=2):
        i, f = divmod(p, 2)
        j, g = divmod(q, 2)
        swap[4*(2*j+f) + 2*i+g, 4*p+q] = 1.
        unlike[4*p+q] = float(f != g)
    interaction = (9.5*(np.eye(16)+swap) + 2.*(np.eye(16)-swap)) / 2.
    h = -3.16*lift(flip) + restrict(interaction @ np.diag(unlike))
    plus = lift(raise_m)
    m = lift(z)
    l2 = plus.T @ plus + m @ m + m
    x = restrict(np.kron(flip, flip))
    check("commutators", "ladder", plus @ plus.T - plus.T @ plus - 2*m)
    check("commutators", "H_ladder", h @ plus - plus @ h)
    check("commutators", "X_ladder", x @ plus - plus @ x)
    check("projection", "CAR", h - _occupation_hamiltonian(pairs))
    return h, m, l2, x


def _occupation_hamiltonian(pairs):
    """Cross-check using canonical creation strings and coupled orbitals."""
    h = np.zeros((len(pairs), len(pairs)))

    def add(value, destroy, create):
        # Both lists are in action order, rightmost operator first.
        for col, occupied in enumerate(pairs):
            state = list(occupied)
            amp = value
            for mode in destroy:
                if mode not in state:
                    break
                amp *= (-1)**state.index(mode)
                state.remove(mode)
            else:
                for mode in create:
                    if mode in state:
                        break
                    pos = sum(k < mode for k in state)
                    amp *= (-1)**pos
                    state.insert(pos, mode)
                else:
                    h[pairs.index(tuple(state)), col] += amp

    for mode in range(4):
        add(-3.16, [mode], [mode ^ 1])
    s = 1 / np.sqrt(2.)
    coupled = np.array([[1, 0, 0, 0], [0, s, s, 0],
                        [0, 0, 0, 1], [0, s, -s, 0]])
    u = coupled.T @ np.diag([9.5, 9.5, 9.5, 2.]) @ coupled
    for a, b, i, j in product(range(2), repeat=4):
        add(u[2*a+b, 2*i+j], [2*i, 2*j+1], [2*b+1, 2*a])
    return h


BLOCKS = {"L0+": [0, 1], "L0-": [2], "L1-": [3]}


class Checks:
    def __init__(self):
        names = ("hermiticity commutators orthonormality projection completeness "
                 "eigenpairs imaginary exponential spectral")
        self.maxima = dict.fromkeys(names.split(), 0.)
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


def _resolve(check, h, m, l2, x):
    unit = np.eye(comb(4, 2))
    ops = {"H": h, "M": m, "L2": l2, "X": x}
    for name, op in ops.items():
        check.symmetric(name, op)
    for a, b in combinations(ops, 2):
        check("commutators", a+b, ops[a] @ ops[b] - ops[b] @ ops[a])
    check("projection", "X", x @ x - unit)
    check("projection", "L2", l2 @ (l2 - 2*unit))
    check("projection", "M", m @ (m @ m - unit))

    total = np.zeros_like(h)
    vectors, energies = [], []
    spectra, projectors, multiplicities = {}, {}, {}
    for ell, parity in product((0, 1), (1, -1)):
        label = "L" + str(ell) + ("+" if parity == 1 else "-")
        angular = l2/2 if ell else unit - l2/2
        multiplicities[label] = 0
        for magnetic in (0, -1, 1):
            key = label + "/M" + str(magnetic)
            pm = ((m @ m + magnetic*m)/2 if magnetic else unit - m @ m)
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


def _columns():
    # Spinors supported on distinct orbitals in increasing creator order.
    def determinant(s, t):
        a = np.array([1., s, 0., 0.])/np.sqrt(2.)
        b = np.array([0., 0., 1., t])/np.sqrt(2.)
        return np.array([a[i]*b[j] - a[j]*b[i]
                         for i, j in combinations(range(4), 2)])

    a, b = determinant(1, -1), determinant(-1, 1)
    return np.column_stack([determinant(1, 1), determinant(-1, -1),
                            (a+b)/np.sqrt(2.), (a-b)/np.sqrt(2.)])


def _pencil(check, key, g, k):
    metric, u = check.solve(key + "/metric", g)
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

    h, m, l2, x = _pair_space(check)
    spectra, projectors, counts, e, basis = _resolve(check, h, m, l2, x)
    done("spectra", dict(spectra=spectra, dimension=len(h), multiplicities=counts))
    raw_e, raw_v = check.solve("unsplit", h)
    check.compare("unsplit", raw_e, np.sort(e))
    done("unsplit", dict(residuals=check.maxima, failures=check.failures))
    v = _columns()
    check("orthonormality", "V", v.T @ v - np.eye(4))
    check("completeness", "M0", v @ v.T - (np.eye(len(h)) - m @ m))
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
            metric[label], roots[label] = _pencil(check, key, g[ix], k[ix])
            check.compare(key, spectra[label], roots[label],
                          len(roots[label]) != len(cols))
        finite.append(dict(beta=beta, G=g.tolist(), K=k.tolist(),
                           metric=metric, roots=roots))
        done(stage, finite[-1])
    matrices = dict(H0=h0.tolist(), projected=projected, finite=finite)
    check.failures.extend(sector_failures(len(h), counts, spectra, projected, finite))
    diagnostics = dict(dimension=len(h), multiplicities=counts,
                       residuals=check.maxima, failures=check.failures)
    done("diagnostics", diagnostics)
    return dict(spectra=spectra, matrices=matrices, diagnostics=diagnostics)

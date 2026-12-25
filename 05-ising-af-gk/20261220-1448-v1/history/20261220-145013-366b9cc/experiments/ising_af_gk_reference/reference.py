"""Independent ED library. Only a sealed reference worker may call evaluate."""
from hashlib import sha256
from itertools import combinations, product
from math import comb
import json

import numpy as np


CONTRACT = "6802af9e1466c646254c099f5c85bbb1a4aa49867ac7bf73a68eae0dcd8efc17"
TOL = 1e-10
REQUIRED = ("L0+", "L0-", "L1-")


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
    check("wedge", wedge.T @ wedge - np.eye(len(pairs)))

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
    check("ladder", plus @ plus.T - plus.T @ plus - 2*m)
    check("H_ladder", h @ plus - plus @ h)
    check("X_ladder", x @ plus - plus @ x)
    check("CAR", h - _occupation_hamiltonian(pairs))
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


def _resolve(report, roots):
    failures = report["failures"]

    def check(name, delta):
        norm = float(np.linalg.norm(delta))
        report["norms"][name] = norm if np.isfinite(norm) else None
        if not np.isfinite(norm) or norm > TOL:
            failures.append(name)

    h, m, l2, x = _pair_space(check)
    n = comb(4, 2)
    report["dimension"] = len(h)
    unit = np.eye(n)
    ops = {"H": h, "M": m, "L2": l2, "X": x}
    for name, op in ops.items():
        check(name + "_Hermitian", op - op.T)
    for a, b in combinations(ops, 2):
        check(a + "_" + b, ops[a] @ ops[b] - ops[b] @ ops[a])
    check("X_squared", x @ x - unit)
    check("Casimir", l2 @ (l2 - 2*unit))
    check("M_polynomial", m @ (m @ m - unit))

    total = np.zeros_like(h)
    vectors, energies = [], []
    for ell, parity in product((0, 1), (1, -1)):
        label = "L" + str(ell) + ("+" if parity == 1 else "-")
        sector = report["sectors"][label] = {}
        angular = l2/2 if ell else unit - l2/2
        for magnetic in (0, -1, 1):
            key = label + "/M" + str(magnetic)
            pm = ((m @ m + magnetic*m)/2 if magnetic else unit - m @ m)
            p = pm @ angular @ ((unit + parity*x)/2)
            total += p
            check(key + "/symmetric", p - p.T)
            check(key + "/projector", p @ p - p)
            check(key + "/invariant", h @ p - p @ h)
            d, basis = np.linalg.eigh(p)
            q = basis[:, d > .5]
            rank = q.shape[1]
            entry = sector[str(magnetic)] = {"rank": rank}
            check(key + "/rank", np.array([np.trace(p) - rank]))
            check(key + "/span", p - q @ q.T)
            if abs(magnetic) > ell and rank:
                failures.append(key + "/forbidden")
            if not rank:
                entry["energies"] = []
                continue
            values, rotation = np.linalg.eigh(q.T @ h @ q)
            v = q @ rotation
            check(key + "/M", m @ v - magnetic*v)
            check(key + "/L2", l2 @ v - ell*(ell+1)*v)
            check(key + "/X", x @ v - parity*v)
            residual = h @ v - v*values
            check(key + "/eigenpairs", residual)
            errors = np.linalg.norm(residual, axis=0)
            if not (np.isfinite(errors).all() and np.isfinite(values).all()):
                failures.append(key + "/nonfinite")
                raise FloatingPointError
            entry["root_residuals"] = errors.tolist()
            entry["energies"] = values.tolist()
            if magnetic == 0:
                roots[label] = values.tolist()
            vectors.append(v)
            energies.extend(values.tolist())

        central = sector["0"]["energies"]
        for partner in range(-ell, ell+1):
            other = sector[str(partner)]["energies"]
            key = label + "/partner" + str(partner)
            if len(other) != len(central):
                failures.append(key + "/multiplicity")
            else:
                check(key, np.subtract(other, central))

    check("resolution", total - unit)
    report["missing_sectors"] = sorted(set(REQUIRED) - set(roots))
    failures.extend("missing/" + k for k in report["missing_sectors"])
    report["represented_dimension"] = sum(
        (2*int(k[1])+1)*len(vals) for k, vals in roots.items())
    if len(energies) != n or report["represented_dimension"] != n:
        failures.append("dimension")
    v = np.column_stack(vectors)
    check("orthonormal", v.T @ v - np.eye(len(energies)))
    check("complete", v @ v.T - unit)
    check("eigenpairs", h @ v - v*np.asarray(energies))
    if len(energies) == n:
        check("unsplit", np.linalg.eigvalsh(h) - np.sort(energies))


def evaluate(contract_bytes):
    """Return (spectrum JSON bytes or None, diagnostic JSON bytes) privately."""
    roots = {}
    report = {"contract_sha256": sha256(contract_bytes).hexdigest(),
              "tolerance": TOL, "norms": {}, "sectors": {}, "failures": []}
    payload = None
    try:
        if report["contract_sha256"] != CONTRACT:
            report["failures"].append("contract_digest")
        else:
            with np.errstate(all="raise"):
                _resolve(report, roots)
            if not report["failures"]:
                payload = json.dumps(roots, allow_nan=False).encode("utf-8")
    except Exception as exc:
        report["failures"].append(type(exc).__name__)
    report["complete"] = payload is not None
    if payload is None:
        report["unavailable_required"] = sorted(set(REQUIRED) - set(roots))
    return payload, json.dumps(report, allow_nan=False).encode("utf-8")

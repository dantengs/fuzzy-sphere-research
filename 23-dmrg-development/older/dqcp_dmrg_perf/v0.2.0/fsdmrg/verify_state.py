"""Full Fock-space checks of real SU(2)_A x SU(2)_B states, N=4..8.

No eigenvalue search or reference spectrum. Expand the highest-weight component
of each input MPS, then form the requested Ritz vectors in a common Fock basis.
"""
from functools import lru_cache

import numpy as np

from . import ab, ed, model


def _label(q):
    # Particle number, 2s_A, 2s_B, 2Lz. Unfused bonds carry definite spins.
    return tuple(int(q.values[i]) for i in (0, 2, 4, ab.LZ_SLOT))


def _expand(d, ket, tag, states, target):
    ket = d.copy_mps(ket, tag=tag)
    ket, _ = d.adjust_mps(ket, dot=1)
    d.align_mps_center(ket, int(ket.n_sites) - 1)
    if _label(ket.info.target) != target or ket.canonical_form[:-1] != "L" * (ket.n_sites - 1):
        raise ValueError("Fock check requires the requested AB sector and a rightmost center")

    # At the right edge all Clebsch-Gordan couplings are left bond x site -> right bond.
    unfused = d.bw.bs.UnfusedMPS(ket)
    cut = ket.n_sites // 2
    shifts = [4 * (i // 2) + i % 2 for i in range(ket.n_sites)]
    mask = sum(5 << pos for pos in shifts[:cut])
    steps = []
    for i, tensor in enumerate(unfused.tensors):
        step = {}
        for j, blocks in enumerate(tensor.data):
            n = int(ket.info.basis[i].quanta[j].values[0])
            for (left, right), block in blocks:
                mat = np.asarray(block)[:, 0, :]
                a, b = _label(left), _label(right)
                if i >= cut:
                    a, b, mat = b, a, mat.T
                step.setdefault((n, a), []).append((b, mat))
        steps.append(step)

    # Each distinct prefix and suffix contracts only once. The highest
    # magnetic weights at the right edge are fixed by the target sector.
    @lru_cache(maxsize=None)
    def half(bits, reverse):
        edge = target if reverse else (0, 0, 0, 0)
        env = {edge: np.ones(1)}
        mag = list(edge[1:3])
        for i in (range(ket.n_sites-1, cut-1, -1) if reverse else range(cut)):
            seg = i % 2
            occ = bits >> shifts[i]
            up, dn = occ & 1, (occ >> 2) & 1
            n, dm = up + dn, up - dn
            m = mag[seg] - dm if reverse else mag[seg]
            mag[seg] = m if reverse else m + dm
            nxt = {}
            for a, row in env.items():
                for b, mat in steps[i].get((n, a), ()):
                    left, right = (b, a) if reverse else (a, b)
                    # Empty and paired sites have spin zero. A single fermion
                    # carries spin 1/2 in precisely one of the two segments.
                    cg = ab.cg2(left[1 + seg], m, 1, dm, right[1 + seg], m + dm) if dm else 1.
                    if cg:
                        v = row @ mat
                        if cg != 1:
                            v *= cg
                        if b in nxt:
                            nxt[b] += v
                        else:
                            nxt[b] = v
            env = nxt
            if not env:
                break
        return env

    def amplitude(bits):
        left, right = half(bits & mask, False), half(bits & ~mask, True)
        return sum(row @ right[q] for q, row in left.items() if q in right)

    # Site order (1,3,2,4) -> Fock order (1,2,3,4) in every orbital.
    swaps = sum(((states >> (4*m + 1)) & (states >> (4*m + 2)) & 1)
                for m in range(ket.n_sites // 2))
    values = np.fromiter(map(amplitude, map(int, states)), float, len(states))
    half.cache_clear()
    return (1 - 2 * (swaps & 1)) * values


def _particle_hole(states, nm, vectors):
    """v0.0.2/src/oracle.jl ph_image, before any vacuum phase convention."""
    image = np.full_like(states, (1 << (4 * nm)) - 1)
    sign = np.ones(len(states))
    for o in reversed(range(4 * nm)):
        take = (states >> o) & 1 != 0
        p = o ^ 2  # (1,2,3,4) -> (3,4,1,2)
        image[take], sign[take], _ = ed._annihilate(image[take], sign[take], p)
        if o % 4 < 2:
            sign[take] *= -1
    idx = np.searchsorted(states, image)
    if not np.array_equal(states[idx], image) or not np.all(sign[idx] * sign == 1):
        raise ValueError("particle-hole map failed in the half-filled Lz=0 basis")
    out = np.empty_like(vectors)
    out[idx] = sign[:, None] * vectors.conj()
    return out


def _lower_current(states, nm, vectors):
    # P reverses Lz. Compare the Lz=0 component with the scalar parity convention.
    zero = ed.sector_states(nm, (2 * nm, 0, 2, 0))
    both = np.union1d(states, zero)
    lower = model.Op()
    for m in range(1, nm):
        for f in range(4):
            lower.add_one(model.orb(m - 1, f), model.orb(m, f), np.sqrt(m * (nm - m)))
    source = np.zeros((len(both), vectors.shape[1]))
    source[np.searchsorted(both, states)] = vectors
    return zero, ed.apply_columns(lower, both, source)[np.searchsorted(both, zero)]


def verify(d, kets, coeff, nm, g, current):
    """Return per-column norms, normalized expectations and full residual norms."""
    if nm not in (4, 5, 6, 7, 8) or not len(kets) or np.shape(coeff) != (len(kets), len(kets)):
        raise ValueError("expected N=4..8 and one square real Ritz matrix")
    if np.iscomplexobj(coeff):
        raise ValueError("Fock verifier requires real Ritz coefficients")
    j = 2 if current else 0
    states = ed.sector_states(nm, (2 * nm, j, j, 0))  # Ne, 2Lz, 2m_A, 2m_B
    target = (2 * nm, j, 0, j)  # SAny bond label
    basis = [_expand(d, ket, f"FOCK{i}", states, target) for i, ket in enumerate(kets)]
    v = np.column_stack(basis) @ coeff
    norms = np.linalg.norm(v, axis=0)
    if not np.all(np.isfinite(norms) & (norms > 0)):
        raise ValueError("invalid Fock vector norm")
    result = [dict(norm=float(x)) for x in norms]
    v /= norms

    def measure(key, x, y):
        means = np.sum(x * y, axis=0)
        residuals = np.linalg.norm(y - x * means, axis=0)
        for row, mean, residual in zip(result, means, residuals):
            row["energy" if key == "H" else key] = float(mean)
            row[key + "_residual"] = float(residual)

    for key, op in (("H", model.hamiltonian(nm, g)), ("L2", model.l_squared(nm)),
                    ("C2", model.casimir_sp4(nm))):
        measure(key, v, ed.apply_columns(op, states, v))
    if current:
        states, v = _lower_current(states, nm, v)
        norm2 = np.sum(v * v, axis=0)
        if not np.allclose(norm2, [row["L2"] for row in result], atol=1e-10, rtol=1e-10):
            raise ValueError("Lz=1 lowering norm disagrees with L²")
        v /= np.sqrt(norm2)
    measure("parity", v, _particle_hole(states, nm, v))
    return result

"""Spectral diagnostics only. Input moment matrices are in energy bases."""
import numpy as np

WIDTH = 23
FAMILIES = ((3, 1, 0), (4, 0, 1))  # vector, scalar, parent rank (zero-based)


def project(q, index, high):
    values, u = np.linalg.eigh(q)
    if values[0] < -1e-9 * max(1., values[-1]):
        raise ArithmeticError("indefinite Q")
    keep = values > .25 if high else values <= .25
    return np.sum(u[index, keep]**2)


def observables(n, energies, moments):
    a, b, t, u, v = energies
    e = np.array([a[0], b[0], a[1], t[0], u[0], v[0]])
    g = e[1:] - e[0]
    gap = e[4:] - e[1:3]
    h = gap[0]
    if h == 0:
        raise ArithmeticError("zero calibration spacing")
    family, descendant, primary = [], [], []
    for (i, j, p), raw in zip(FAMILIES, moments):
        # M10 = <1,0|Lambda_z|0,0>. The CG factor on M01 cancels
        # (2*0+1)/(2*1+1) for the vector -> scalar term in Q.
        z = 4 * raw / ((n+1)*h)
        ei, ej = energies[i][:, None], energies[j][None, :]
        r = np.where(ei > ej+1e-8, z, 0.)
        d = np.where(ei < ej-1e-8, z, 0.)
        norm = r[:, p] @ r[:, p]
        family.append(r[0, p]**2 / norm if norm > 1e-20 else 0.)
        descendant.append(project(r @ r.T, 0, True))
        primary.append(project(3 * (d.T @ d), p, False))
    return np.r_[e, g, gap, g[:3]/h, gap[1]/h, family, descendant, primary]

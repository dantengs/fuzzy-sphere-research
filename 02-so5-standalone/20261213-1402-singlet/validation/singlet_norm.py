"""Analytic bridge-mixture reweighting mean for g=1, dt=.04, rotating angle .9.

Only the up-spin exterior power and its complex conjugate enter this doubled
space. Artificial rotations need not preserve the physical particle-hole map.
"""
from functools import lru_cache
from math import isfinite

import numpy as np

from . import fock
from .path import bridges, exterior


def _factor(n, c, k, a):
    """Exact Gaussian mean of one factor, with k = rho^2 lambda_c."""
    h = fock.bilinear(n, (n, 0), a, 0, 0).toarray()
    eye = np.eye(len(h))
    if c == 0:
        # The shift cancels in h x I - I x conj(h) for the charge channel.
        h -= eye
    h2 = h @ h
    if np.max(abs(h2 @ h - h)) > 1e-12:
        raise ArithmeticError("invalid one-leg occupation spectrum")
    # The doubled generator h x I - sign(k) I x conj(h) has square 0,1,4.
    # The square is 4 for opposite signs when k>0, equal signs when k<0.
    p1 = np.kron(h2, (eye-h2).conj()) + np.kron(eye-h2, h2.conj())
    p4 = .5*(np.kron(h2, h2.conj()) - np.sign(k)*np.kron(h, h.conj()))
    exponent = -.04*k/2
    return np.eye(len(p1)) + np.expm1(exponent)*p1 + np.expm1(4*exponent)*p4


@lru_cache(maxsize=2)
def _step(n):
    """Independent Gaussian draws on the forward and backward passes."""
    d = len(fock.occ(2*n, n))
    product = np.eye(d*d)
    for c, k, a in fock.generators(n, 1.):
        product = product @ _factor(n, c, k, a)
    return product @ product.conj().T


@lru_cache(maxsize=16)
def _ratios(n, slices):
    states = fock.occ(2*n, n)
    d = len(states)
    t = np.zeros(d)
    t[states.index(tuple(range(0, 2*n, 2)))] = 1.
    s, v = np.linalg.eigh(_step(n))
    if not np.isfinite(s).all() or s[0] <= 0:
        raise ArithmeticError("nonpositive doubled transfer")
    a = v.conj().T @ np.kron(t, t.conj())

    def propagate(steps):
        # A common positive scalar per slice cancels from all three ratios.
        return (v @ ((s/s[-1])**steps*a)).reshape(d, d)

    mid = slices//2
    right, left = propagate(mid), propagate(slices-mid)
    z = []
    for rotation in bridges(n, .9):
        u = exterior(rotation, n)
        # Row-major vec(u R u^dagger) = (u x conj(u)) vec(R).
        z.append(np.vdot(left, u @ right @ u.conj().T))
    z = np.asarray(z)
    if (not np.isfinite(z).all() or np.any(z.real <= 0)
            or np.max(abs(z.imag)) > 1e-11*z[0].real):
        raise ArithmeticError("invalid bridge normalization")
    return tuple(float(x) for x in z.real/z[0].real)


def expected_weight(n, slices, alpha):
    """Return E_mix[r] = Z0/(Z0 + alpha*(Z1 + Z2)/2), without any sampling."""
    if (type(n) is not int or n not in (2, 3) or type(slices) is not int or slices < 2
            or type(alpha) not in (float, int) or not isfinite(alpha) or alpha < 0):
        raise ValueError("expected N=2 or 3, slices >= 2 and finite nonnegative alpha")
    _, first, second = _ratios(n, slices)
    return 1/(1+alpha*((first+second)/2))

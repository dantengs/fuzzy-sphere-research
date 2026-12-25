"""Independent finite-projection singlet references at g=1, with no fit or data inputs."""
from functools import lru_cache
from math import isfinite

import numpy as np

from . import fock


def _half_step(n, channel, coefficient, matrix, dt):
    """Average one Gaussian exactly in the two-spin Fock space.

    On a *single* spin, the coherent orbital holds two valley modes. Its
    occupation minus one (charge), or their difference (Pauli channels), has
    eigenvalues -1, 0, 1. Thus the two-spin centered square has spectrum 0,1,4.
    """
    b = fock.bilinear(n, (n, 0), matrix, 0, 0).toarray()
    eye = np.eye(len(b))
    if channel == 0:
        b -= eye
    b2 = b @ b
    if np.max(abs(b2 @ b - b)) > 1e-12:
        raise ArithmeticError("invalid one-spin density spectrum")
    plus, minus, zero = (b2+b)/2, (b2-b)/2, eye-b2
    p4 = np.kron(plus, plus) + np.kron(minus, minus)
    p1 = np.kron(zero, b2) + np.kron(b2, zero)
    a = -dt*coefficient/2
    return (np.eye(len(p1)) + np.expm1(a)*p1 + np.expm1(4*a)*p4,
            coefficient*(p1+4*p4))


@lru_cache(maxsize=4)
def _transfers(n, dt):
    """Diagonalize the exact H and the positive symmetric one-slice transfer."""
    h, ops = fock.contact(n, (n, n), 1.)
    dense = h.toarray()
    eye = np.eye(len(dense))
    total = 2*(2*n-1)*eye.astype(complex)
    product = eye
    for args in fock.generators(n, 1.):
        factor, term = _half_step(n, *args, dt)
        product = product @ factor
        total += term
    # The charge centering offset cancels from every normalized expectation.
    identity = float(np.max(abs(total-dense)))
    if identity > 1e-11:
        raise ArithmeticError("centered density identity failed")
    step = product @ product.conj().T
    e, u = np.linalg.eigh(dense)
    s, v = np.linalg.eigh(step)
    residual = float(max(np.max(abs(dense @ u-u*e)), np.max(abs(step @ v-v*s))))
    if not np.isfinite(residual) or residual > 1e-11 or s[0] <= 0:
        raise ArithmeticError("unresolved transfer eigensystem")
    # Remove a common scalar per slice, leaving all finite-time ratios unchanged.
    transfers = dict(continuous=(np.exp(-dt*(e-e[0])), u), discrete=(s/s[-1], v))
    return h, ops, transfers, dict(centered_identity=identity, eigen_residual=residual)


def _measure(n, slices, h, ops, q, basis):
    """Ordered [late,early] insertions, including the unsplit equal-time product."""
    mid = slices//2
    amplitudes = basis.conj().T @ fock.trial(n)
    cuts = mid + np.arange(-16, 17)
    states = basis @ (amplitudes[:, None] * q[:, None]**cuts)
    z = states[:, 16]
    den = np.vdot(z, z).real
    if not np.isfinite(den) or den <= 0:
        raise ArithmeticError("invalid midpoint norm")
    energy = np.vdot(z, h @ z)/den
    inserted = np.stack([op @ states for op in ops])
    one = np.einsum("at,iat->ti", states[:, ::-1].conj(), inserted)/den
    # At separation 2j, propagate each inserted ket by j to the common midpoint.
    # Reordering coordinates here changes no signs or magnetic factors.
    left = basis.conj().T @ inserted[:, :, 16::-1]
    left *= q[:, None]**np.arange(17)
    two = np.einsum("iaj,kaj->jik", left.conj(), left)/den
    center = amplitudes*q**mid
    # Project off the identity before the Gram product to avoid subtracting
    # two extensive raw estimates when the connected term is tiny.
    residual = left - center[:, None]*one[16::-1].T[:, None, :]
    connected = np.einsum("iaj,kaj->jik", residual.conj(), residual)/den
    direct = two - one[16:, :, None]*one[16::-1, None, :]
    error = float(np.max(abs(direct-connected)))
    imag = float(max(np.max(abs(a.imag)) for a in (energy, one, two, connected)))
    if not np.isfinite([error, imag]).all() or max(error, imag) > 1e-10:
        raise ArithmeticError("unresolved singlet reference")
    return (dict(one=one.real, two=two.real, connected=connected.real, energy=float(energy.real)),
            dict(subtraction_error=error, max_imag=imag))


def reference(n, slices, dt=.04):
    """Return continuous and discrete g=1 results at mid±j, j=0,...,16.

    one[t,k] uses cut slices//2-16+t. Both two[j,i,k] and connected[j,i,k]
    use late i, early k, in increasing even relative momentum. The energy is
    the physical normal-ordered H at the midpoint for both transfers.
    """
    if (type(n) is not int or n not in (2, 3) or type(slices) is not int
            or slices < 32 or slices % 2 or type(dt) not in (float, int)
            or not isfinite(dt) or dt <= 0):
        raise ValueError("need N=2 or 3, even slices >= 32 and finite positive dt")
    h, ops, transfers, checks = _transfers(n, float(dt))
    out = {"diagnostics": dict(checks)}
    for name, (q, basis) in transfers.items():
        out[name], out["diagnostics"][name] = _measure(n, slices, h, ops, q, basis)
    return out

"""Deterministic N=3 singlet bridge counterexample. No trajectory or fit.

Run python -B -m validation.singlet_frames. See docs/singlet_frames.md.
"""
import json

import numpy as np
from scipy.linalg import block_diag

from .fock import contact, occ
from .path import bridges


N = 3
ALPHA = .25
THETA0 = .9
EPSILONS = (.1, .01, .001, .0001)


def parameters(epsilon, rotations):
    """At zero only the limiting normalized frames are defined."""
    if not 0 <= epsilon <= .1:
        raise ValueError("outside the example interval")
    r = -.9*np.exp(1j*np.pi/3)
    x, y = rotations[2][:2, :2] @ [1, r]
    left = np.array([-(1-epsilon)*np.conj(x/y), 1-epsilon, 0.])
    right = np.array([r, epsilon-1, 0.])
    return left, right


def frame(z, *, boost=False):
    """Even/odd columns are the up/down orbitals of the half-filled state."""
    if boost and np.any(abs(z) >= 1):
        raise ValueError("a boundary frame has no finite boost")
    sign = -1 if boost else 1
    return block_diag(*(np.array([[1., u.conjugate()], [u, 1.]])
                        / np.sqrt(1+sign*abs(u)**2) for u in z))


def state(q):
    """Slater coefficients from minors, in the spin order of validation.fock."""
    indices = np.array(occ(2*N, N))
    return np.kron(*(np.linalg.det(q[:, s::2][indices]) for s in (0, 1)))


def check():
    rotations = bridges(N, THETA0)  # Independent matrix exponentials.
    op = contact(N, (N, N), 1.)[1][1]  # O_2, with no extra pair normalization.
    rows = []
    for eps in (*EPSILONS, 0.):
        left, right = parameters(eps, rotations)
        l, r = frame(left), frame(right)
        d = abs(np.linalg.det(l[:, ::2].conj().T @ rotations @ r[:, ::2]))**2
        mix = d[0]+ALPHA/2*(d[1]+d[2])
        bra, ket = state(l).conj(), state(r)
        numerator = np.array([bra @ (op @ ket), (bra @ op) @ (op @ ket)])
        np.testing.assert_allclose(bra @ ket, d[0], atol=1.e-14, rtol=0)
        np.testing.assert_allclose(numerator.imag, 0., atol=1.e-14)
        one, two = map(float, numerator.real)
        if eps == 0:
            # Singular endpoint is not an admissible field. Never divide here.
            np.testing.assert_allclose(d, 0., atol=1.e-27)
            limit = dict(one=one, two=two)
            continue
        bl, br = frame(left, boost=True), frame(right, boost=True)
        a = (bl.conj().T @ br)[::2, ::2]
        w0 = abs(np.linalg.det(a))**2
        volume = np.prod([(1+abs(z)**2)/(1-abs(z)**2) for z in (left, right)])
        np.testing.assert_allclose(w0, volume*d[0], rtol=1.e-10)
        rows.append(dict(epsilon=eps, d=d.tolist(), mix=float(mix), bare=float(w0),
                         reweight=float(d[0]/mix), one=one, two=two,
                         weighted_one=float(one/mix), weighted_two=float(two/mix)))
    return dict(scope="constructed_frames_only", n=N, theta0=THETA0, alpha=ALPHA,
                rows=rows, normalized_numerator_limit=limit)


if __name__ == "__main__":
    print(json.dumps(check(), indent=2, allow_nan=False))
